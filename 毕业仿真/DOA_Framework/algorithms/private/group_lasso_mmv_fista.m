function out = group_lasso_mmv_fista(Y, A, lambda, opts)
%--------------------------------------------------------------------------
% 函数功能：
%   使用 FISTA 求解 MMV group-lasso / L2,1 稀疏重构问题：
%
%       min_X  0.5 * ||Y - A X||_F^2 + lambda * sum_i ||x_i||_2
%
% 说明：
%   这里的“L1-SVD”工程实现使用的是：
%   1) 先做 SVD 压缩；
%   2) 再用本函数求解行稀疏恢复。
%
% 优点：
%   - 不依赖 CVX；
%   - 完全 MATLAB 自包含；
%   - 易于阅读和改写。
%--------------------------------------------------------------------------

if ~isfield(opts, 'maxIter'), opts.maxIter = 300; end
if ~isfield(opts, 'tol'), opts.tol = 1e-5; end
if ~isfield(opts, 'step') || isempty(opts.step)
    L = norm(A, 2)^2;      % Lipschitz 常数近似
    opts.step = 1 / max(L, 1e-10);
end

[N, ~] = size(A');
T = size(Y, 2);

X = zeros(N, T);
Z = X;
t = 1;

objHist = nan(opts.maxIter,1);

for iter = 1:opts.maxIter
    X_old = X;

    grad = A' * (A * Z - Y);
    X_temp = Z - opts.step * grad;

    % 行软阈值
    rowNorm = sqrt(sum(abs(X_temp).^2, 2));
    shrink = max(0, 1 - lambda * opts.step ./ max(rowNorm, 1e-12));
    X = bsxfun(@times, X_temp, shrink);

    t_new = (1 + sqrt(1 + 4*t^2)) / 2;
    Z = X + ((t - 1)/t_new) * (X - X_old);
    t = t_new;

    objHist(iter) = 0.5 * norm(Y - A*X, 'fro')^2 + lambda * sum(sqrt(sum(abs(X).^2,2)));

    relChange = norm(X - X_old, 'fro') / (norm(X_old, 'fro') + eps);
    if relChange < opts.tol
        break;
    end
end

objHist = objHist(1:iter);

out = struct();
out.X = X;
out.row_norms = sqrt(sum(abs(X).^2,2)).';
out.iter_num = iter;
out.objHist = objHist;
out.converged = (iter < opts.maxIter);

end
