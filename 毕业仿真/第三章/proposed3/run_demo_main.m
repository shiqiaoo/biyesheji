clc; clear; close all;

cfg = default_config();

% 生成数据
data = generate_snapshots(cfg);

% 运行算法
result = alg_ags_cb_sbl_doa(data.Y, cfg);

% 提取 DOA
est_doas_deg = estimate_doas_from_gamma(result.grid_deg, result.gamma, cfg);

% 计算 RMSE
rmse_deg = compute_rmse_deg(sort(cfg.source.true_doas_deg(:).'), sort(est_doas_deg(:).'));

% 保存
Results = save_result_struct(cfg, data, result, est_doas_deg, rmse_deg);

% 显示结果
disp('真实DOA(度):');
disp(cfg.source.true_doas_deg);
disp('估计DOA(度):');
disp(est_doas_deg);
disp(['RMSE (deg) = ', num2str(rmse_deg)]);

% 绘图
if cfg.plot.show_fig
    plot_single_result(Results);
end
