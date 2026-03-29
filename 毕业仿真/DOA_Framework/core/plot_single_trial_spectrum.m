function plot_single_trial_spectrum(Results, ix, imc)
%--------------------------------------------------------------------------
% 函数功能：
%   画某个 sweep 点、某次 MC 下各算法的单次谱图（若保存了 spectrum）。
%
% 输入：
%   ix  : 第几个 sweep 点
%   imc : 第几次 Monte Carlo
%--------------------------------------------------------------------------

algNames = Results.algNames;
Nalg = numel(algNames);

figure('Name', sprintf('Single Trial Spectrum (ix=%d, mc=%d)', ix, imc), 'Color', 'w');

nRow = ceil(sqrt(Nalg));
nCol = ceil(Nalg / nRow);

for ia = 1:Nalg
    subplot(nRow, nCol, ia);
    hold on; grid on; box on;

    dbg = Results.debug{ia, ix, imc};
    if isstruct(dbg) && isfield(dbg, 'spectrum') && ~isempty(dbg.spectrum) ...
            && isfield(dbg, 'grid_deg') && ~isempty(dbg.grid_deg)
        plot(dbg.grid_deg, real(dbg.spectrum), 'LineWidth', 1.2);
        xlabel('\theta (deg)');
        ylabel('Spectrum');
    else
        text(0.2, 0.5, '本次未保存谱信息', 'FontSize', 10);
        axis off;
    end
    title(algNames{ia}, 'Interpreter', 'none');
end

end
