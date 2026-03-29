function algOut = wrap_l1svd(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：L1-SVD（工程版）
%
% 原理概述：
%   1) 先把多快拍观测 Y 做 SVD 压缩，保留主要信号子空间；
%   2) 在离散角度网格上建立字典 A；
%   3) 求解行稀疏重构问题：
%        min_X 0.5||Ysv - A X||_F^2 + lambda * sum_i ||x_i||_2
%   4) 通过行范数谱找峰值得到 DOA。
%
% 说明：
%   这里使用的是不依赖 CVX 的 FISTA 实现，更适合你后面直接改代码。
%--------------------------------------------------------------------------

t0 = tic;

Y = in.Y;
K = in.source.K;
grid_deg = in.grid.theta_deg;
A = steering_ula(grid_deg, in.array.M, in.array.d_over_lambda);

% 1) SVD 压缩
[~,~,V] = svd(Y, 'econ');
rank_use = min(K, size(V,2));
Ysv = Y * V(:,1:rank_use);

% 2) 稀疏重构
opts = struct();
opts.maxIter = algCfg.maxIter;
opts.tol = algCfg.tol;
opts.step = algCfg.step;

glOut = group_lasso_mmv_fista(Ysv, A, algCfg.lambda, opts);
row_norms = glOut.row_norms;

% 3) 峰值提取
[theta_hat_deg, peak_idx] = select_topk_from_spectrum(row_norms, grid_deg, K, in.eval.peakMinSepDeg);

algOut = struct();
algOut.name = 'L1SVD';
algOut.theta_hat_deg = theta_hat_deg(:).';
algOut.K_hat = numel(theta_hat_deg);
algOut.runtime_sec = toc(t0);
algOut.success = true;
algOut.converged = glOut.converged;
algOut.iter_num = glOut.iter_num;
algOut.stop_flag = 'done';
algOut.spectrum = row_norms;
algOut.grid_deg = grid_deg;
algOut.debug = struct();
algOut.debug.X_hat = glOut.X;
algOut.debug.row_norms = row_norms;
algOut.debug.lambda_reg = algCfg.lambda;
algOut.debug.rank_used = rank_use;
algOut.debug.peak_idx = peak_idx;
algOut.debug.objHist = glOut.objHist;

end
