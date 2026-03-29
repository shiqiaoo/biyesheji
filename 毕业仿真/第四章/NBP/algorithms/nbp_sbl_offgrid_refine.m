function out = nbp_sbl_offgrid_refine(cfg, Y, theta_support_deg, gamma_init, beta_init)
%NBP_SBL_OFFGRID_REFINE 支撑集限制的一阶 off-grid 校正
%
% 说明：
% 1) 该函数只在活动支撑集上工作，支撑集大小记为 P，通常 P << N。
% 2) 在固定活动支撑中心角度时，通过一阶泰勒近似建立局部 off-grid 模型。
% 3) 然后交替更新：
%       - 后验均值/协方差
%       - gamma 和 beta
%       - 偏移量 delta
% 4) 若偏移量逼近半个栅格，可选择刷新支撑中心。

[M, L] = size(Y);
P = numel(theta_support_deg);

a = cfg.prior.a;
b = cfg.prior.b;
c = cfg.noise_prior.c;
d = cfg.noise_prior.d;

grid_step = cfg.grid.step_deg;
delta_limit = cfg.off_grid.step_limit_factor * grid_step;

theta_base = theta_support_deg(:);
delta = zeros(P, 1);

gamma = gamma_init(:);
beta = beta_init;

for it = 1:cfg.off_grid.max_iter
    delta_old = delta;
    gamma_old = gamma;

    % 构造活动字典与导数字典
    A_S = build_ula_dictionary(theta_base.', cfg.array.d_over_lambda, M);
    B_S = build_ula_derivative_dictionary(theta_base.', cfg.array.d_over_lambda, M);

    Delta = diag(delta);
    A_tilde = A_S + B_S * Delta;

    % 当前活动支撑上的后验统计量
    Gamma = diag(gamma);
    Sigma = inv(beta * (A_tilde' * A_tilde) + inv(Gamma));
    Sigma = (Sigma + Sigma') / 2;

    M_post = beta * Sigma * A_tilde' * Y;

    % 更新 gamma
    q = sum(abs(M_post).^2, 2) + L * real(diag(Sigma));
    tmp = q + a - L - 1;
    gamma = (tmp + sqrt(tmp.^2 + 4 * (L + b + 1) .* q)) ./ (2 * (L + b + 1));
    gamma = max(real(gamma), 1e-12);

    % 更新 beta
    residual = Y - A_tilde * M_post;
    tr_term = real(trace(A_tilde * Sigma * A_tilde'));
    beta = (M * L + c - 1) / (norm(residual, 'fro')^2 + L * tr_term + d);
    beta = max(real(beta), 1e-12);

    % 更新 delta：受限最小二乘
    % E = Y - A_S * M_post, 近似 E ≈ B_S * diag(delta) * M_post
    E = Y - A_S * M_post;
    e = E(:);

    G = zeros(M * L, P);
    for p = 1:P
        G(:, p) = reshape(B_S(:, p) * M_post(p, :), [], 1);
    end

    H = real(G' * G) + cfg.off_grid.ridge * eye(P);
    rhs = real(G' * e);
    delta_ls = H \ rhs;
    delta = min(max(delta_ls, -delta_limit), delta_limit);

    % 若偏移量接近边界，可刷新支撑中心
    if cfg.off_grid.refresh_if_edge
        hit_edge = abs(delta) > cfg.off_grid.edge_ratio * delta_limit;
        if any(hit_edge)
            theta_base(hit_edge) = theta_base(hit_edge) + delta(hit_edge);
            delta(hit_edge) = 0;
        end
    end

    rel_delta = norm(delta - delta_old) / max(norm(delta_old), 1e-12 + (norm(delta_old)==0));
    rel_gamma = norm(gamma - gamma_old) / max(norm(gamma_old), 1e-12);

    if cfg.off_grid.verbose
        fprintf('[Off-grid] iter=%3d, rel_delta=%.3e, rel_gamma=%.3e, beta=%.3e\n', ...
            it, rel_delta, rel_gamma, beta);
    end

    if (rel_delta < cfg.off_grid.tol) && (rel_gamma < cfg.off_grid.tol)
        break;
    end
end

est_doa = theta_base + delta;

out.delta_deg = delta;
out.theta_base_deg = theta_base;
out.est_doa_deg = est_doa(:).';
out.gamma = gamma;
out.beta = beta;
out.M = M_post;
out.Sigma = Sigma;
out.spectrum_support = sqrt(sum(abs(M_post).^2, 2));
out.iters = it;
end
