function out = sbl_mmv_core(Y, A, opts)
%--------------------------------------------------------------------------
% 函数功能：
%   一个统一的 MMV-SBL / RVM 风格核心求解器。
%
% 说明：
%   这个核心不追求“对应某篇论文的逐式复刻”，而是提供一个可运行、
%   可替换、统一接口的 SBL 家族求解骨架。
%
% 模型：
%   Y = A X + N
%   X 的每一行服从零均值高斯先验，行方差由 gamma_i 控制
%
% 迭代思想：
%   1) 给定 gamma 和 lambda 计算后验均值 mu / 协方差 Sigma；
%   2) 用 EM / Type-II ML 风格更新 gamma；
%   3) 同时更新噪声方差 lambda；
%   4) 直到收敛。
%--------------------------------------------------------------------------

if ~isfield(opts, 'maxIter'), opts.maxIter = 150; end
if ~isfield(opts, 'tol'), opts.tol = 1e-4; end
if ~isfield(opts, 'damping'), opts.damping = 0.8; end
if ~isfield(opts, 'lambda0') || isempty(opts.lambda0), opts.lambda0 = 1e-2; end
if ~isfield(opts, 'gamma0') || isempty(opts.gamma0), opts.gamma0 = []; end
if ~isfield(opts, 'smoothGamma'), opts.smoothGamma = false; end

[M, T] = size(Y);
N = size(A, 2);

lambda = opts.lambda0;
if isempty(opts.gamma0)
    gamma = ones(N,1);
else
    gamma = opts.gamma0(:);
end

iter_hist.obj = nan(opts.maxIter,1);
iter_hist.lambda = nan(opts.maxIter,1);
iter_hist.gamma_change = nan(opts.maxIter,1);

mu = zeros(N,T);
Sigma = eye(N);

converged = false;

for iter = 1:opts.maxIter
    gamma_old = gamma;

    Gamma = diag(gamma);
    C = lambda * eye(M) + A * Gamma * A';
    C = (C + C') / 2 + 1e-10 * eye(M);

    % 后验均值
    mu = Gamma * A' * (C \ Y);

    % 后验协方差
    Sigma = Gamma - Gamma * A' * (C \ A) * Gamma;
    Sigma = (Sigma + Sigma') / 2;

    % 更新 gamma
    rowPower = sum(abs(mu).^2, 2) / T;
    sigmaDiag = max(real(diag(Sigma)), 0);
    gamma_new = rowPower + sigmaDiag;

    if opts.smoothGamma
        % 简单的局部平滑，体现“广义/稳健”风格
        gamma_new = conv(gamma_new, [1;2;1]/4, 'same');
    end

    % 阻尼，防止发散
    gamma = opts.damping * gamma + (1 - opts.damping) * gamma_new;
    gamma = max(real(gamma), 1e-12);

    % 更新噪声方差
    residual = Y - A * mu;
    lambda_new = norm(residual, 'fro')^2 / (M*T);
    lambda = opts.damping * lambda + (1 - opts.damping) * lambda_new;
    lambda = max(real(lambda), 1e-10);

    % 记录收敛信息
    iter_hist.lambda(iter) = lambda;
    iter_hist.gamma_change(iter) = norm(gamma - gamma_old) / (norm(gamma_old) + eps);
    iter_hist.obj(iter) = real(log(det(C)) + trace(Y' * (C \ Y)) / T);

    if iter_hist.gamma_change(iter) < opts.tol
        converged = true;
        break;
    end
end

iter_hist.obj = iter_hist.obj(1:iter);
iter_hist.lambda = iter_hist.lambda(1:iter);
iter_hist.gamma_change = iter_hist.gamma_change(1:iter);

out = struct();
out.mu = mu;
out.Sigma = Sigma;
out.gamma = gamma;
out.lambda = lambda;
out.spectrum = sqrt(sum(abs(mu).^2, 2)).';
out.iter_hist = iter_hist;
out.iter_num = iter;
out.converged = converged;

end
