function Results = run_nbp_sbl_doa(cfg, Data)
%RUN_NBP_SBL_DOA 统一运行入口
%
% 整体流程：
%   1) on-grid NBP-SBL
%   2) 活动支撑提取
%   3) 支撑集限制的一阶 off-grid 校正
%   4) 汇总结果

theta_grid_deg = cfg.grid.theta_deg;
A_grid = build_ula_dictionary(theta_grid_deg, cfg.array.d_over_lambda, cfg.array.M);

% ---------- 阶段1：on-grid NBP-SBL ----------
on_grid = nbp_sbl_on_grid(cfg, Data.Y, A_grid, theta_grid_deg);

% ---------- 活动支撑提取 ----------
support_idx = pick_active_support(cfg, on_grid.spectrum, theta_grid_deg);
theta_support_deg = theta_grid_deg(support_idx);

% ---------- 阶段2：off-grid 校正 ----------
if cfg.off_grid.enable
    off_grid = nbp_sbl_offgrid_refine(cfg, Data.Y, theta_support_deg, ...
        on_grid.gamma(support_idx), on_grid.beta);
else
    off_grid.delta_deg = zeros(numel(theta_support_deg), 1);
    off_grid.theta_base_deg = theta_support_deg(:);
    off_grid.est_doa_deg = theta_support_deg(:).';
    off_grid.spectrum_support = on_grid.spectrum(support_idx);
    off_grid.gamma = on_grid.gamma(support_idx);
    off_grid.beta = on_grid.beta;
    off_grid.M = on_grid.M(support_idx, :);
    off_grid.Sigma = on_grid.Sigma(support_idx, support_idx);
end

% ---------- 最终谱图 ----------
final_spectrum = zeros(size(theta_grid_deg));
final_spectrum(support_idx) = abs(off_grid.gamma(:)).';

Results.on_grid = on_grid;
Results.on_grid.support_idx = support_idx;
Results.on_grid.est_doa_deg = theta_support_deg;

Results.off_grid = off_grid;

Results.final.est_doa_deg = sort(off_grid.est_doa_deg(:).');
Results.final.spectrum = final_spectrum;
Results.final.support_idx = support_idx;
end
