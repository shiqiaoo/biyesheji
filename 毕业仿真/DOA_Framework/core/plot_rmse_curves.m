function plot_rmse_curves(Results)
%--------------------------------------------------------------------------
% 函数功能：
%   绘制各算法 RMSE 曲线，并叠加 CRLB。
%--------------------------------------------------------------------------

x = Results.x_values;
algNames = Results.algNames;
rmseMean = Results.rmse_mean_deg;

figure('Name', 'RMSE Curves', 'Color', 'w');
hold on; grid on; box on;

for ia = 1:numel(algNames)
    plot(x, rmseMean(ia,:), '-o', 'LineWidth', 1.5, 'DisplayName', algNames{ia});
end

plot(x, Results.crlb_rmse_deg, 'k--', 'LineWidth', 2, 'DisplayName', 'CRLB');

xlabel(strrep(Results.meta.sweepVarName, '_', '\_'));
ylabel('RMSE (deg)');
title('RMSE 对比曲线');
legend('Location', 'best');
set(gca, 'YScale', 'log');

end
