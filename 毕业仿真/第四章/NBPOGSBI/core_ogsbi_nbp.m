function out = core_ogsbi_nbp(Y, A, B, angleGrid, K, opts)
%--------------------------------------------------------------------------
% core_ogsbi_nbp
%
% 功能：
%   在 off-grid 观测模型下，利用 NBP 先验进行 DOA 稀疏贝叶斯估计。
%
% 模型：
%   Y = Phi(beta) * X + E
%   Phi(beta) = A + B * diag(beta)
%
%   x_n(t) | gamma_n ~ CN(0, gamma_n)
%   gamma_n ~ BetaPrime(a, b, tau)
%   e(t) ~ CN(0, alpha0^{-1} I)
%
% 算法思路：
%   1) 给定 gamma, alpha0, beta，计算 X 的高斯后验；
%   2) 给定后验矩，更新 gamma（这是把 Laplace 改成 NBP 后最关键的一步）；
%   3) 更新 alpha0；
%   4) 用期望残差二次型更新 beta（保持 off-grid 思路）；
%   5) 重复直到收敛。
%--------------------------------------------------------------------------

    [M, T] = size(Y);
    N = size(A, 2);

    %--------------------------- 初始化 -----------------------------------%
    gamma  = opts.gamma_init(:);      % N x 1
    beta   = opts.beta_init(:);       % N x 1
    alpha0 = opts.alpha0_init;

    a_nbp = opts.nbp_a;
    b_nbp = opts.nbp_b;
    tau   = opts.nbp_tau;

    noise_c = opts.noise_c;
    noise_d = opts.noise_d;

    maxIter = opts.maxIter;
    tol     = opts.tol;
    eps_reg = opts.eps_reg;

    history.obj_change = zeros(maxIter,1);
    history.alpha0     = zeros(maxIter,1);
    history.gamma_mean = zeros(maxIter,1);
    history.beta_norm  = zeros(maxIter,1);

    mu_old = zeros(N, T);
    converged = false;

    for iter = 1:maxIter

        %=================== Step 1: 构造 Phi(beta) =======================%
        Phi = A + B * diag(beta);

        %=================== Step 2: X 的后验 =============================%
        % X(:,t) | Y ~ CN(mu(:,t), Sigma)
        %
        % Sigma = (alpha0 * Phi'Phi + Gamma^{-1})^{-1}
        % mu    = alpha0 * Sigma * Phi' * Y
        %
        % 这里的 Gamma = diag(gamma)
        GammaInv = diag(1 ./ max(gamma, eps_reg));

        Sigma = inv(alpha0 * (Phi' * Phi) + GammaInv + eps_reg * eye(N));
        mu    = alpha0 * Sigma * Phi' * Y;       % N x T

        % 后验二阶矩
        % Sx = E[XX^H | Y] = mu*mu^H + T*Sigma
        Sx = mu * mu' + T * Sigma;

        % 每一行对应的后验能量
        row_power = real(sum(abs(mu).^2, 2) + T * real(diag(Sigma)));
        row_power = max(row_power, eps_reg);

        %=================== Step 3: 更新 gamma (NBP) =====================%
        % 这里是与原始 OGSBI 最大的不同。
        %
        % 对每个 gamma_n，优化：
        %   -T log(gamma_n) - s_n/gamma_n
        %   + (a-1)log(gamma_n/tau) - (a+b)log(1+gamma_n/tau)
        %
        % 可以推出闭式正根更新：
        %
        % (T+b+1) gamma^2 - [ (a-1-T)tau + s ] gamma - s*tau = 0
        %
        % 取正根即可。
        %
        for n = 1:N
            s = row_power(n);

            A2 = T + b_nbp + 1;
            B2 = -((a_nbp - 1 - T) * tau + s);
            C2 = -s * tau;

            disc = B2^2 - 4*A2*C2;
            disc = max(real(disc), 0);

            gamma_new_n = (-B2 + sqrt(disc)) / (2*A2);
            gamma(n) = max(real(gamma_new_n), eps_reg);
        end

        %=================== Step 4: 更新 alpha0 ==========================%
        %
        % E ||Y - Phi X||_F^2
        % = ||Y - Phi mu||_F^2 + T * tr(Phi * Sigma * Phi^H)
        %
        residual_mean = Y - Phi * mu;
        err_expect = norm(residual_mean, 'fro')^2 + T * real(trace(Phi * Sigma * Phi'));

        alpha0 = (M*T + noise_c - 1) / max(err_expect + noise_d, eps_reg);
        alpha0 = max(real(alpha0), eps_reg);

        %=================== Step 5: 更新 beta ============================%
        % 保留 off-grid 思路，用期望残差构造一个有界二次优化：
        %
        % f(beta) = beta' P beta - 2 v' beta
        %
        % 然后做坐标下降 + 投影到 [-r/2, r/2]
        %
        P = real(conj(B' * B) .* (Sx.'));
        v = real(diag(B' * Y * mu') - diag(B' * A * Sx));

        beta = update_beta_coordinate_descent(beta, P, v, opts.betaMaxAbs, opts.beta_cd_loops);

        %=================== Step 6: 收敛判据 ============================%
        diff_mu = norm(mu - mu_old, 'fro') / max(norm(mu_old, 'fro'), 1);
        mu_old = mu;

        history.obj_change(iter) = diff_mu;
        history.alpha0(iter)     = alpha0;
        history.gamma_mean(iter) = mean(gamma);
        history.beta_norm(iter)  = norm(beta);

        if opts.verbose
            fprintf('[OGSBI-NBP] iter=%3d, diff=%.3e, alpha0=%.3e, mean(gamma)=%.3e, ||beta||=%.3e\n', ...
                iter, diff_mu, alpha0, mean(gamma), norm(beta));
        end

        if diff_mu < tol
            converged = true;
            break;
        end
    end

    history.obj_change = history.obj_change(1:iter);
    history.alpha0     = history.alpha0(1:iter);
    history.gamma_mean = history.gamma_mean(1:iter);
    history.beta_norm  = history.beta_norm(1:iter);

    %=================== Step 7: 计算空间谱和 DOA =========================%
    % 用每一行的后验功率作为谱值
    spectrum = real(sum(abs(mu).^2, 2) / T + real(diag(Sigma)));
    spectrum = max(spectrum, 0);

    % 取前 K 个峰
    doa_est = pick_topK_from_offgrid_spectrum(spectrum, angleGrid, beta, K);

    out = struct();
    out.mu        = mu;
    out.Sigma     = Sigma;
    out.gamma     = gamma;
    out.alpha0    = alpha0;
    out.beta      = beta;
    out.spectrum  = spectrum;
    out.doa_est   = doa_est;
    out.iter      = iter;
    out.converged = converged;
    out.history   = history;
end


%=================== 子函数：beta 坐标下降更新 ===========================%
function beta = update_beta_coordinate_descent(beta, P, v, betaMaxAbs, nLoops)
%--------------------------------------------------------------------------
% 解：
%   min_beta  beta' P beta - 2 v' beta
%   s.t.      beta_n in [-betaMaxAbs, betaMaxAbs]
%
% P 应尽量是半正定的。数值上若有轻微误差，下面也能跑。
%--------------------------------------------------------------------------

    N = numel(beta);

    % 对角线加微小正则，避免分母过小
    P = (P + P') / 2;
    P = P + 1e-12 * eye(N);

    for loop = 1:nLoops
        for n = 1:N
            pn = P(n,n);
            if pn < 1e-12
                pn = 1e-12;
            end

            tmp = (v(n) - P(n,[1:n-1,n+1:N]) * beta([1:n-1,n+1:N])) / pn;
            beta(n) = min(max(tmp, -betaMaxAbs), betaMaxAbs);
        end
    end
end


%=================== 子函数：取峰得到 DOA ================================%
function doa_est = pick_topK_from_offgrid_spectrum(spectrum, angleGrid, beta, K)
%--------------------------------------------------------------------------
% 直接用 “网格点 + beta修正” 形成最终 DOA
%--------------------------------------------------------------------------

    spec = spectrum(:).';
    grid = angleGrid(:).';
    beta = beta(:).';

    % 简单峰搜索：先找局部峰；若不够，再补最大值
    idx_peak = [];
    N = numel(spec);

    for n = 2:N-1
        if spec(n) >= spec(n-1) && spec(n) >= spec(n+1)
            idx_peak(end+1) = n; %#ok<AGROW>
        end
    end

    if isempty(idx_peak)
        [~, idx_sort] = sort(spec, 'descend');
        idx_pick = idx_sort(1:min(K, N));
    else
        [~, ord] = sort(spec(idx_peak), 'descend');
        idx_pick = idx_peak(ord(1:min(K, numel(idx_peak))));

        if numel(idx_pick) < K
            rest = setdiff(1:N, idx_pick);
            [~, ord2] = sort(spec(rest), 'descend');
            idx_pick = [idx_pick, rest(ord2(1:min(K-numel(idx_pick), numel(rest))))];
        end
    end

    doa_est = grid(idx_pick) + beta(idx_pick);
    doa_est = sort(doa_est(:)).';
end