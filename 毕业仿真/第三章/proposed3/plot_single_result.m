function plot_single_result(Results)
%PLOT_SINGLE_RESULT 单次结果绘图

cfg = Results.cfg;
grid_deg = Results.result.grid_deg;
spec = Results.result.spectrum;
true_doas = cfg.source.true_doas_deg;
est_doas = Results.est_doas_deg;

figure;
plot(grid_deg, spec, 'LineWidth', 1.5); hold on; grid on;

yl = ylim;
for k = 1:numel(true_doas)
    xline(true_doas(k), '--');
end
for k = 1:numel(est_doas)
    xline(est_doas(k), ':');
end

xlabel('Angle (deg)');
ylabel('Normalized spectrum');
title(sprintf('AGS-CB-SBL DOA Spectrum | RMSE = %.4f deg', Results.rmse_deg));
xlim(cfg.plot.xlim_deg);
ylim([0, max(1, yl(2))]);
legend('Spectrum', 'True DOA', 'Estimated DOA');
end
