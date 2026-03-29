function result = alg_ags_cb_sbl_doa(Y, cfg)
%ALG_AGS_CB_SBL_DOA
% 论文当前版本对应算法：
% 1) 条件先验 W|gamma 为复高斯；
% 2) gamma 和 beta 采用 Gamma 超先验；
% 3) 内层使用 CB 方式更新 gamma 与 beta；
% 4) 外层执行 Growth / Merge / Prune 的网格演化。

[M, ~] = size(Y);

% 初始化网格
grid_deg = cfg.grid.init_min_deg : cfg.grid.init_step_deg : cfg.grid.init_max_deg;
grid_deg = unique(sort(grid_deg(:).'));
A = normalize_columns(steering_ula(grid_deg, M, cfg.array.d_lambda));

N = numel(grid_deg);
gamma = cfg.init.gamma0 * ones(N, 1);

% 用观测能量初始化 beta 更稳妥
y_pow = mean(abs(Y(:)).^2);
beta = max(cfg.init.beta0, 1 / max(y_pow * 0.1, 1e-8));

history.outer = struct([]);
prev_grid_deg = grid_deg;
prev_gamma_interp = gamma;

for t = 1:cfg.outer.max_iters

    % 内层：固定网格，更新 gamma 与 beta
    [gamma, beta, Sigma, Mpost, inner_info] = inner_cb_updates(Y, A, gamma, beta, cfg);

    % 计算活跃度
    q = sum(abs(Mpost).^2, 2) / size(Y,2) + real(diag(Sigma));
    active_idx = find(q > cfg.evolution.tau_act);

    history.outer(t).grid_deg = grid_deg;
    history.outer(t).gamma = gamma;
    history.outer(t).beta = beta;
    history.outer(t).q = q;
    history.outer(t).active_idx = active_idx;
    history.outer(t).inner = inner_info;

    % 外层：网格演化
    [grid_new, evolved_info] = evolve_grid(grid_deg, A, gamma, beta, Sigma, Mpost, Y, q, active_idx, cfg);
    grid_new = unique(sort(grid_new(:).'));

    gamma_new = map_gamma_to_new_grid(grid_deg, gamma, grid_new, cfg.grid.min_separation_deg);
    A_new = normalize_columns(steering_ula(grid_new, M, cfg.array.d_lambda));

    grid_change = max_grid_change(grid_deg, grid_new);
    gamma_interp_old = interp_gamma(prev_grid_deg, prev_gamma_interp, grid_new);
    spec_rel = norm(gamma_new - gamma_interp_old) / max(norm(gamma_interp_old), 1e-12);

    history.outer(t).evolution = evolved_info;
    history.outer(t).grid_change = grid_change;
    history.outer(t).spec_rel = spec_rel;

    grid_deg = grid_new;
    gamma = gamma_new;
    A = A_new;

    prev_grid_deg = grid_deg;
    prev_gamma_interp = gamma;

    if grid_change < cfg.outer.tol_grid_change_deg && spec_rel < cfg.outer.tol_spectrum_rel
        break;
    end
end

% 用最终网格做一次内层精炼
[gamma, beta, Sigma, Mpost, inner_info] = inner_cb_updates(Y, A, gamma, beta, cfg);

result.grid_deg = grid_deg(:).';
result.gamma = gamma(:);
result.beta = beta;
result.Sigma = Sigma;
result.Mpost = Mpost;
result.q = sum(abs(Mpost).^2, 2) / size(Y,2) + real(diag(Sigma));
result.spectrum = build_spectrum_from_gamma(result.gamma);
result.A = A;
result.history = history;
result.final_inner = inner_info;

end

function [gamma, beta, Sigma, Mpost, info] = inner_cb_updates(Y, A, gamma, beta, cfg)
[M, L] = size(Y);
N = numel(gamma);

a = cfg.hyper.a;
b = cfg.hyper.b;
c = cfg.hyper.c;
d = cfg.hyper.d;
eps_reg = cfg.inner.eps_reg;

info.gamma_hist = zeros(N, cfg.inner.max_iters);
info.beta_hist = zeros(1, cfg.inner.max_iters);

for k = 1:cfg.inner.max_iters
    gamma_old = gamma;
    beta_old = beta;

    GammaInv = diag(1 ./ max(gamma, eps_reg));
    Sigma = inv(beta * (A' * A) + GammaInv + eps_reg * eye(N));
    Mpost = beta * Sigma * A' * Y;

    C = (1 / max(beta, eps_reg)) * eye(M) + A * diag(gamma) * A';
    C = (C + C') / 2;
    Cinv = inv(C + eps_reg * eye(M));

    z = zeros(N, 1);
    for n = 1:N
        an = A(:, n);
        z(n) = real(an' * Cinv * an);
    end

    row_energy = sum(abs(Mpost).^2, 2) / L;
    disc = (a - 1).^2 + 4 * (z + b) .* row_energy;
    disc = max(real(disc), 0);
    gamma = ((a - 1) + sqrt(disc)) ./ (2 * max(z + b, eps_reg));
    gamma = max(real(gamma), eps_reg);

    residual = Y - A * Mpost;
    tr_term = real(trace(A * Sigma * A'));
    denom = norm(residual, 'fro')^2 + L * tr_term + d;
    beta = (M * L + c - 1) / max(real(denom), eps_reg);
    beta = max(real(beta), eps_reg);

    info.gamma_hist(:, k) = gamma;
    info.beta_hist(k) = beta;

    rel_g = norm(gamma - gamma_old) / max(norm(gamma_old), 1e-12);
    rel_b = abs(beta - beta_old) / max(abs(beta_old), 1e-12);
    if rel_g < cfg.inner.tol_gamma_rel && rel_b < cfg.inner.tol_beta_rel
        info.stop_iter = k;
        info.gamma_hist = info.gamma_hist(:, 1:k);
        info.beta_hist = info.beta_hist(1:k);
        return;
    end
end

info.stop_iter = cfg.inner.max_iters;
end

function [grid_new, info] = evolve_grid(grid_deg, A, gamma, beta, Sigma, Mpost, Y, q, active_idx, cfg)
L = size(Y, 2);
R = Y - A * Mpost;

grid_new = grid_deg(:).';
added = [];
merged = [];
pruned = [];

% 1) Growth
for ii = 1:numel(active_idx)
    n = active_idx(ii);
    theta0 = grid_deg(n);

    halfw = cfg.evolution.growth_half_width_deg;
    ns = cfg.evolution.growth_num_candidates_each_side;
    if ns <= 0
        continue;
    end

    offsets = linspace(-halfw, halfw, 2*ns+1);
    offsets(offsets == 0) = [];
    candidates = theta0 + offsets;

    for cc = 1:numel(candidates)
        theta_c = candidates(cc);
        if min(abs(grid_new - theta_c)) < cfg.grid.min_separation_deg
            continue;
        end

        a_c = steering_ula(theta_c, size(A,1), cfg.array.d_lambda);
        a_c = a_c / max(norm(a_c), 1e-12);

        s_c = real(beta * (a_c' * a_c) - beta^2 * a_c' * A * Sigma * A' * a_c);
        q_c = real((beta^2 / L) * norm(a_c' * R, 2)^2);

        if s_c <= 0 || q_c <= s_c
            continue;
        end

        psi_grow = L * ((q_c - s_c) / s_c - log(q_c / s_c));
        if psi_grow > cfg.evolution.tau_grow
            grid_new(end+1) = theta_c; %#ok<AGROW>
            added(end+1) = theta_c; %#ok<AGROW>
        end
    end
end

grid_new = unique(sort(grid_new));

% 2) Merge
if numel(grid_new) >= 2
    gamma_tmp = map_gamma_to_new_grid(grid_deg, gamma, grid_new, cfg.grid.min_separation_deg);
    Mtmp = interp_rows_to_new_grid(grid_deg, Mpost, grid_new);

    keep = true(size(grid_new));
    for i = 1:numel(grid_new)-1
        if ~keep(i), continue; end
        for j = i+1:numel(grid_new)
            if ~keep(j), continue; end

            dtheta = abs(grid_new(i) - grid_new(j));
            if dtheta >= cfg.evolution.tau_theta_deg
                continue;
            end

            mi = Mtmp(i, :); mj = Mtmp(j, :);
            denom = norm(mi)*norm(mj);
            if denom < 1e-12
                rho = 0;
            else
                rho = abs(mi * mj') / denom;
            end

            if rho > cfg.evolution.tau_rho
                theta_merge = (gamma_tmp(i)*grid_new(i) + gamma_tmp(j)*grid_new(j)) / max(gamma_tmp(i)+gamma_tmp(j), 1e-12);
                grid_new(i) = theta_merge;
                keep(j) = false;
                merged = [merged; [i, j, theta_merge]]; %#ok<AGROW>
            end
        end
    end
    grid_new = unique(sort(grid_new(keep)));
end

% 3) Prune
gamma_tmp = map_gamma_to_new_grid(grid_deg, gamma, grid_new, cfg.grid.min_separation_deg);
Mtmp = interp_rows_to_new_grid(grid_deg, Mpost, grid_new);
w_energy = sum(abs(Mtmp).^2, 2);

keep = ~((gamma_tmp < cfg.evolution.tau_gamma) & (w_energy < cfg.evolution.tau_w_energy));
pruned = grid_new(~keep);
grid_new = unique(sort(grid_new(keep)));

info.added = added;
info.merged = merged;
info.pruned = pruned;
info.q = q;
end

function gamma_new = map_gamma_to_new_grid(grid_old, gamma_old, grid_new, min_sep)
gamma_new = zeros(numel(grid_new), 1);
for i = 1:numel(grid_new)
    [dmin, idx] = min(abs(grid_old - grid_new(i)));
    if dmin <= max(min_sep, 1e-12) * 2
        gamma_new(i) = gamma_old(idx);
    else
        gamma_new(i) = median(gamma_old);
    end
end
gamma_new = max(gamma_new, 1e-10);
end

function Mnew = interp_rows_to_new_grid(grid_old, Mold, grid_new)
L = size(Mold, 2);
Mnew = zeros(numel(grid_new), L);
for i = 1:numel(grid_new)
    [~, idx] = min(abs(grid_old - grid_new(i)));
    Mnew(i, :) = Mold(idx, :);
end
end

function v = interp_gamma(grid_old, gamma_old, grid_new)
v = zeros(numel(grid_new), 1);
for i = 1:numel(grid_new)
    [~, idx] = min(abs(grid_old - grid_new(i)));
    v(i) = gamma_old(idx);
end
end

function d = max_grid_change(g1, g2)
if isempty(g1) || isempty(g2)
    d = inf;
    return;
end
m = min(numel(g1), numel(g2));
d = max(abs(sort(g1(1:m)) - sort(g2(1:m))));
d = max(d, abs(numel(g1) - numel(g2)));
end
