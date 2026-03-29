function algOut = wrap_rvm_doa(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：RVM-DOA（工程风格版）
%
% 原理概述：
%   1) 在离散角度网格上建立字典；
%   2) 对每个字典原子赋予独立精度超参数 alpha_i；
%   3) 用 evidence maximization / Type-II ML 迭代保留“相关向量”；
%   4) 被保留下来的支撑位置对应 DOA。
%
% 说明：
%   由于 RVM 与 SBL 在数学形式上非常接近，这里复用同一个 MMV-SBL 核心，
%   但以 RVM 的 alpha / beta / active_set 方式组织输出，方便你以后替换。
%--------------------------------------------------------------------------

t0 = tic;

Y = in.Y;
K = in.source.K;
grid_deg = in.grid.theta_deg;
A = steering_ula(grid_deg, in.array.M, in.array.d_over_lambda);

opts = struct();
opts.maxIter = algCfg.maxIter;
opts.tol = algCfg.tol;
opts.damping = 0.75;
opts.lambda0 = 1e-2;
opts.smoothGamma = false;

sblOut = sbl_mmv_core(Y, A, opts);
spec = sblOut.spectrum;
alpha = 1 ./ max(sblOut.gamma, 1e-12);
active_set = find(alpha < algCfg.pruneThres);

[theta_hat_deg, peak_idx] = select_topk_from_spectrum(spec, grid_deg, K, in.eval.peakMinSepDeg);

algOut = struct();
algOut.name = 'RVMDOA';
algOut.theta_hat_deg = theta_hat_deg(:).';
algOut.K_hat = numel(theta_hat_deg);
algOut.runtime_sec = toc(t0);
algOut.success = true;
algOut.converged = sblOut.converged;
algOut.iter_num = sblOut.iter_num;
algOut.stop_flag = 'done';
algOut.spectrum = spec;
algOut.grid_deg = grid_deg;
algOut.debug = struct();
algOut.debug.alpha = alpha;
algOut.debug.beta = 1 / sblOut.lambda;
algOut.debug.mu_w = sblOut.mu;
algOut.debug.Sigma_w = sblOut.Sigma;
algOut.debug.active_set = active_set;
algOut.debug.iter_hist = sblOut.iter_hist;
algOut.debug.peak_idx = peak_idx;

end
