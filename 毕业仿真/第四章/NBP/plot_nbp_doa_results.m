function plot_nbp_doa_results(cfg, Data, Results)
%PLOT_NBP_DOA_RESULTS 绘制 on-grid 和最终结果

theta_grid = cfg.grid.theta_deg;

figure('Name', 'NBP-SBL DOA Estimation', 'Color', 'w');

if cfg.plot.show_on_grid_spectrum
    subplot(2,1,1);
    plot(theta_grid, Results.on_grid.spectrum, 'LineWidth', cfg.plot.line_width); hold on;
    yline(0, 'k:');
    for k = 1:numel(Data.true_doa_deg)
        xline(Data.true_doa_deg(k), 'r--', 'LineWidth', 1.2);
    end
    title('On-grid NBP-SBL 空间谱');
    xlabel('\theta (deg)'); ylabel('Spectrum');
    grid on;
end

if cfg.plot.show_final_spectrum
    subplot(2,1,2);
    stem(theta_grid, Results.final.spectrum, 'filled'); hold on;
    yline(0, 'k:');
    for k = 1:numel(Data.true_doa_deg)
        xline(Data.true_doa_deg(k), 'r--', 'LineWidth', 1.2);
    end
    for k = 1:numel(Results.final.est_doa_deg)
        xline(Results.final.est_doa_deg(k), 'b-.', 'LineWidth', 1.2);
    end
    title('最终估计结果（含支撑集限制 off-grid 校正）');
    xlabel('\theta (deg)'); ylabel('Support Spectrum');
    legend('Final spectrum', 'True DOA', 'Estimated DOA');
    grid on;
end
end
