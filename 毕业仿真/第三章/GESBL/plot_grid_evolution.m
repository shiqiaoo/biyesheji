function plot_grid_evolution(history)
%PLOT_GRID_EVOLUTION Scatter plot similar to Fig. 3 in the paper.

hold on;
for k = 1:numel(history.iter)
    thetaNow = history.thetaAfterFission{k};
    x = history.iter(k) * ones(size(thetaNow));
    plot(x, thetaNow, 'b.', 'MarkerSize', 10);
end
xlabel('Iterations');
ylabel('Locations of grid points (degree)');
box on;
grid on;
end
