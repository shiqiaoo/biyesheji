function algOut = wrap_root_sbl(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：Root-SBL（工程近似版）
%
% 原理概述：
%   1) 先用 SBL 得到固定网格上的稀疏谱；
%   2) 选出若干主峰；
%   3) 对每个峰值附近做二次曲线拟合（root / 顶点细化思想）；
%   4) 得到更细致的角度估计。
%
% 说明：
%   严格意义上的 root-SBL 在不同论文中可能涉及更复杂的多项式根结构。
%   本实现提供的是“峰值根细化接口”，便于统一工程调用和后续替换。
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
spec = sblOut.spectrum(:).';

[theta0_deg, peak_idx] = select_topk_from_spectrum(spec, grid_deg, K, in.eval.peakMinSepDeg);

theta_hat_deg = theta0_deg;
root_candidates = nan(1, K);
root_selected = nan(1, K);

for k = 1:numel(peak_idx)
    idx = peak_idx(k);

    % 若峰值不在边界，则用三点二次拟合做局部“root/顶点”细化
    if idx > 1 && idx < numel(grid_deg)
        x1 = grid_deg(idx-1); y1 = spec(idx-1);
        x2 = grid_deg(idx);   y2 = spec(idx);
        x3 = grid_deg(idx+1); y3 = spec(idx+1);

        p = polyfit([x1 x2 x3], [y1 y2 y3], 2);  % y = p1 x^2 + p2 x + p3
        if abs(p(1)) > 1e-12
            xv = -p(2) / (2*p(1));  % 抛物线顶点
            theta_hat_deg(k) = xv;
            root_candidates(k) = xv;
            root_selected(k) = xv;
        end
    else
        % 边界点则做局部细网格搜索
        localGrid = grid_deg(idx)-0.5 : algCfg.localFineGrid : grid_deg(idx)+0.5;
        localA = steering_ula(localGrid, in.array.M, in.array.d_over_lambda);
        score = zeros(size(localGrid));
        for n = 1:numel(localGrid)
            score(n) = norm(localA(:,n)' * Y, 'fro');
        end
        [~, iMax] = max(score);
        theta_hat_deg(k) = localGrid(iMax);
        root_candidates(k) = localGrid(iMax);
        root_selected(k) = localGrid(iMax);
    end
end

theta_hat_deg = sort(theta_hat_deg);

algOut = struct();
algOut.name = 'RootSBL';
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
algOut.debug.root_candidates = root_candidates;
algOut.debug.root_selected = root_selected;
algOut.debug.theta_root_deg = theta_hat_deg;
algOut.debug.iter_hist = sblOut.iter_hist;
algOut.debug.peak_idx = peak_idx;

end
