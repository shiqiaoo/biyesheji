function [theta_hat_deg, peak_idx] = select_topk_from_spectrum(spectrum, theta_grid_deg, K, minSepDeg)
%--------------------------------------------------------------------------
% 函数功能：
%   从一维谱中选取前K个峰值，并限制峰值之间的最小角度间隔。
%
% 输入：
%   spectrum      : 1 x N 或 N x 1 谱
%   theta_grid_deg: 角度网格
%   K             : 需要的峰数
%   minSepDeg     : 峰值之间最小角度间隔
%--------------------------------------------------------------------------

spectrum = spectrum(:).';
theta_grid_deg = theta_grid_deg(:).';

[~, sortIdx] = sort(real(spectrum), 'descend');

peak_idx = [];
for ii = 1:numel(sortIdx)
    idx = sortIdx(ii);
    if isempty(peak_idx)
        peak_idx(end+1) = idx; %#ok<AGROW>
    else
        sep = abs(theta_grid_deg(idx) - theta_grid_deg(peak_idx));
        if all(sep >= minSepDeg)
            peak_idx(end+1) = idx; %#ok<AGROW>
        end
    end

    if numel(peak_idx) >= K
        break;
    end
end

peak_idx = peak_idx(:).';
theta_hat_deg = sort(theta_grid_deg(peak_idx));

end
