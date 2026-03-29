function algOut = wrap_offgrid_sbl(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：Off-grid SBL（工程近似版）
%
% 原理概述：
%   1) 先在固定网格上运行 SBL，获得稀疏谱与候选支撑；
%   2) 对候选峰值附近做局部角度细化；
%   3) 输出 refined angle = grid point + delta。
%
% 与 OGSBI 的区别：
%   本实现更偏向“局部细网格 + 一阶导数联合细化”的工程写法。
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
spec0 = sblOut.spectrum;

[theta0_deg, peak_idx] = select_topk_from_spectrum(spec0, grid_deg, K, in.eval.peakMinSepDeg);

% 一阶导数细化
Xsel = sblOut.mu(peak_idx, :);
refineOut = offgrid_refine_from_dictionary(Y, theta0_deg, Xsel, in.array.M, in.array.d_over_lambda, algCfg.deltaMaxDeg);
theta1_deg = refineOut.theta_refined_deg(:).';

% 进一步在局部细网格上搜索（增强稳定性）
theta_hat_deg = theta1_deg;
for k = 1:numel(theta1_deg)
    localGrid = theta1_deg(k)-algCfg.deltaMaxDeg : 0.05 : theta1_deg(k)+algCfg.deltaMaxDeg;
    localA = steering_ula(localGrid, in.array.M, in.array.d_over_lambda);
    % 用固定支撑系数能量近似局部打分
    localScore = zeros(size(localGrid));
    for n = 1:numel(localGrid)
        proj = localA(:,n)' * Y;
        localScore(n) = norm(proj, 'fro');
    end
    [~, idxMax] = max(localScore);
    theta_hat_deg(k) = localGrid(idxMax);
end
theta_hat_deg = sort(theta_hat_deg);

algOut = struct();
algOut.name = 'OffGridSBL';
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
algOut.debug.delta = theta_hat_deg - theta0_deg;
algOut.debug.grid_refined = theta_hat_deg;
algOut.debug.mu_x = sblOut.mu;
algOut.debug.iter_hist = sblOut.iter_hist;
algOut.debug.peak_idx = peak_idx;

end
