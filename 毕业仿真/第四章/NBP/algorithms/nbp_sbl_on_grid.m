function out = nbp_sbl_on_grid(cfg, Y, A, theta_grid_deg)
%NBP_SBL_ON_GRID on-grid NBP-SBL EM
%
% 输入：
%   Y : M x L
%   A : M x N
%
% 输出：
%   out.M, out.Sigma, out.gamma, out.beta, out.spectrum, out.theta_grid_deg

[M, L] = size(Y);
N = size(A, 2);

a = cfg.prior.a;
b = cfg.prior.b;
c = cfg.noise_prior.c;
d = cfg.noise_prior.d;

gamma = cfg.on_grid.gamma_init * ones(N, 1);
beta = cfg.on_grid.beta_init;

for it = 1:cfg.on_grid.max_iter
    gamma_old = gamma;

    % 对角方差矩阵
    Gamma = diag(gamma);

    % E步：计算后验均值和后验协方差
    C = (1 / beta) * eye(M) + A * Gamma * A';
    C = (C + C') / 2;  % 数值对称化

    C_inv = inv(C);
    M_post = Gamma * A' * C_inv * Y;

    if cfg.on_grid.use_full_sigma
        Sigma = Gamma - Gamma * A' * C_inv * A * Gamma;
        Sigma = (Sigma + Sigma') / 2;
        Sigma_diag = real(diag(Sigma));
    else
        % 仅保留对角元素的近似/节省版（这里仍借助全式计算，后续你可自行替换）
        Sigma = Gamma - Gamma * A' * C_inv * A * Gamma;
        Sigma = (Sigma + Sigma') / 2;
        Sigma_diag = real(diag(Sigma));
    end

    % M步1：更新 gamma_i
    row_energy = sum(abs(M_post).^2, 2);
    q = row_energy + L * Sigma_diag;

    tmp = q + a - L - 1;
    gamma = (tmp + sqrt(tmp.^2 + 4 * (L + b + 1) .* q)) ./ (2 * (L + b + 1));
    gamma = max(real(gamma), 1e-12);

    % M步2：更新 beta
    residual = Y - A * M_post;
    tr_term = real(trace(A * Sigma * A'));
    beta = (M * L + c - 1) / (norm(residual, 'fro')^2 + L * tr_term + d);
    beta = max(real(beta), 1e-12);

    relchg = norm(gamma - gamma_old) / max(norm(gamma_old), 1e-12);
    if cfg.on_grid.verbose
        fprintf('[On-grid] iter=%3d, relchg=%.3e, beta=%.3e\n', it, relchg, beta);
    end
    if relchg < cfg.on_grid.tol
        break;
    end
end

spectrum = sqrt(sum(abs(M_post).^2, 2));  % 用后验均值行范数作谱

out.M = M_post;
out.Sigma = Sigma;
out.gamma = gamma;
out.beta = beta;
out.spectrum = spectrum(:).';
out.theta_grid_deg = theta_grid_deg(:).';
out.iters = it;
end
