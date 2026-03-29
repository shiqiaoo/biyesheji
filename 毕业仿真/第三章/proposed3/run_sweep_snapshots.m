clc; clear; close all;

cfg0 = default_config();
snap_list = [20 50 100 200 500];
mc_times = 20;

rmse_all = zeros(size(snap_list));

for i = 1:numel(snap_list)
    this_err = zeros(mc_times, 1);
    for mc = 1:mc_times
        cfg = cfg0;
        cfg.signal.snapshots = snap_list(i);
        cfg.signal.random_seed = 2000*i + mc;
        data = generate_snapshots(cfg);
        result = alg_ags_cb_sbl_doa(data.Y, cfg);
        est_doas_deg = estimate_doas_from_gamma(result.grid_deg, result.gamma, cfg);
        this_err(mc) = compute_rmse_deg(sort(cfg.source.true_doas_deg(:).'), sort(est_doas_deg(:).'));
    end
    rmse_all(i) = mean(this_err);
    fprintf('Snapshots = %d, mean RMSE = %.4f deg\n', snap_list(i), rmse_all(i));
end

figure;
plot(snap_list, rmse_all, '-o', 'LineWidth', 1.5);
grid on;
xlabel('Snapshots');
ylabel('RMSE (deg)');
title('AGS-CB-SBL DOA: RMSE vs Snapshots');
