function est_doas_deg = estimate_doas_from_gamma(grid_deg, gamma, cfg)
%ESTIMATE_DOAS_FROM_GAMMA 从 gamma 中提取峰值对应的 DOA

spec = build_spectrum_from_gamma(gamma);
grid_deg = grid_deg(:).';
spec = spec(:).';

[~, idx_sort] = sort(spec, 'descend');

picked = [];
for ii = 1:numel(idx_sort)
    idx = idx_sort(ii);
    theta = grid_deg(idx);

    if isempty(picked) || all(abs(theta - picked) >= cfg.extract.peak_guard_deg)
        picked(end+1) = theta; %#ok<AGROW>
    end

    if numel(picked) >= cfg.extract.max_num_peaks
        break;
    end
end

est_doas_deg = sort(picked);
end
