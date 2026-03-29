function plot_runtime_curves(Results)
%--------------------------------------------------------------------------
% 函数功能：
%   绘制各算法平均运行时间曲线。
%--------------------------------------------------------------------------

x = Results.x_values;
algNames = Results.algNames;
timeMean = Results.runtime_mean_sec;

figure('Name', 'Runtime Curves', 'Color', 'w');
hold on; grid on; box on;

for ia = 1:numel(algNames)
    plot(x, timeMean(ia,:), '-s', 'LineWidth', 1.5, 'DisplayName', algNames{ia});
end

xlabel(strrep(Results.meta.sweepVarName, '_', '\_'));
ylabel('Average runtime (sec)');
title('运行时间对比曲线');
legend('Location', 'best');

end
