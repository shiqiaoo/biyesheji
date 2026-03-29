function algOut = wrap_ogsbi(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：OGSBI（工程近似版）
%
% 原理概述：
%   1) 在固定角度网格上先做 MMV-SBL，得到稀疏谱；
%   2) 选择若干谱峰作为候选 DOA；
%   3) 使用导向矢量一阶导数对每个候选角度做 off-grid 局部修正；
%   4) 得到 refined DOA。
%
% 说明：
%   这是一个“可运行 + 易替换”的工程化 wrapper。
%   后续若你有具体论文公式，可直接在本文件中替换成逐式更新版。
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
opts.smoothGamma = false;

sblOut = sbl_mmv_core(Y, A, opts);
spec0 = sblOut.spectrum;

[theta0_deg, peak_idx] = select_topk_from_spectrum(spec0, grid_deg, K, in.eval.peakMinSepDeg);
Xsel = sblOut.mu(peak_idx, :);

refineOut = offgrid_refine_from_dictionary(Y, theta0_deg, Xsel, in.array.M, in.array.d_over_lambda, algCfg.deltaMaxDeg);
theta_hat_deg = sort(refineOut.theta_refined_deg);

algOut = struct();
algOut.name = 'OGSBI';
algOut.theta_hat_deg = theta_hat_deg(:).';
algOut.K_hat = numel(theta_hat_deg);
algOut.runtime_sec = toc(t0);
algOut.success = true;
algOut.converged = sblOut.converged;
algOut.iter_num = sblOut.iter_num;
algOut.stop_flag = 'done';
algOut.spectrum = spec0;
algOut.grid_deg = grid_deg;
algOut.debug = struct();
algOut.debug.gamma = sblOut.gamma;
algOut.debug.beta = 1 / sblOut.lambda;
algOut.debug.delta = refineOut.delta_deg;
algOut.debug.grid_refined = theta_hat_deg;
algOut.debug.mu_x = sblOut.mu;
algOut.debug.iter_hist = sblOut.iter_hist;
algOut.debug.peak_idx = peak_idx;

end
