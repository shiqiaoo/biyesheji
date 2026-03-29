function algOut = wrap_gesbl(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：GESBL（工程风格版）
%
% 原理概述：
%   1) 在 SBL 框架下估计多快拍稀疏系数；
%   2) 通过更稳健的阻尼与超参数平滑，增强谱估计鲁棒性；
%   3) 从后验均值行范数中提取峰值作为 DOA。
%
% 说明：
%   这里实现的是一个广义 EM / 广义 SBL 风格的工程版本，适合用于：
%   - 统一仿真框架；
%   - 保存 gamma / beta / mu_x / iter_hist 等中间结果；
%   - 后续替换成你目标论文的严格版本。
%--------------------------------------------------------------------------

t0 = tic;

Y = in.Y;
K = in.source.K;
grid_deg = in.grid.theta_deg;
A = steering_ula(grid_deg, in.array.M, in.array.d_over_lambda);

opts = struct();
opts.maxIter = algCfg.maxIter;
opts.tol = algCfg.tol;
opts.damping = algCfg.damping;
opts.lambda0 = 1e-2;
opts.smoothGamma = true;

sblOut = sbl_mmv_core(Y, A, opts);
spec = conv(sblOut.spectrum(:), [1;2;1]/4, 'same').';

[theta_hat_deg, peak_idx] = select_topk_from_spectrum(spec, grid_deg, K, in.eval.peakMinSepDeg);

algOut = struct();
algOut.name = 'GESBL';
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
algOut.debug.gamma = sblOut.gamma;
algOut.debug.beta = 1 / sblOut.lambda;
algOut.debug.mu_x = sblOut.mu;
algOut.debug.Sigma_x = sblOut.Sigma;
algOut.debug.iter_hist = sblOut.iter_hist;
algOut.debug.peak_idx = peak_idx;

end
