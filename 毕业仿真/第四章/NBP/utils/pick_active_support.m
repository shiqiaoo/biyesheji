function support_idx = pick_active_support(cfg, spectrum, theta_grid_deg)
%PICK_ACTIVE_SUPPORT 从 on-grid 谱图中选取活动支撑集
%
% 当前默认提供两种简洁策略：
%   1) topk_energy : 直接取谱值最大的 K 个索引
%   2) topk_peaks  : 先找局部峰，再取最大的 K 个
%
% 对论文仿真而言，已知 K 时，topk_peaks 通常更稳一些。

K = cfg.support.top_k;
spectrum = spectrum(:).';

switch lower(cfg.support.method)
    case 'topk_energy'
        [~, idx] = sort(spectrum, 'descend');
        support_idx = sort(idx(1:K));

    case 'topk_peaks'
        peak_idx = find_local_peaks_simple(spectrum, cfg.support.peak_min_distance);
        if isempty(peak_idx)
            [~, idx] = sort(spectrum, 'descend');
            support_idx = sort(idx(1:K));
            return;
        end
        [~, ord] = sort(spectrum(peak_idx), 'descend');
        peak_idx = peak_idx(ord);
        peak_idx = peak_idx(1:min(K, numel(peak_idx)));

        if numel(peak_idx) < K
            used = false(size(spectrum));
            used(peak_idx) = true;
            remain_idx = find(~used);
            [~, ord2] = sort(spectrum(remain_idx), 'descend');
            fill_idx = remain_idx(ord2(1:(K - numel(peak_idx))));
            support_idx = sort([peak_idx(:); fill_idx(:)]);
        else
            support_idx = sort(peak_idx(:));
        end

    otherwise
        error('未知支撑提取方法：%s', cfg.support.method);
end

support_idx = support_idx(:).';
end
