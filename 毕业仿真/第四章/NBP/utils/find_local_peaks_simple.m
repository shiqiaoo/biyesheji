function peak_idx = find_local_peaks_simple(x, min_dist)
%FIND_LOCAL_PEAKS_SIMPLE 一个简洁的局部峰搜索函数
%
% 输入：
%   x        : 1 x N 序列
%   min_dist : 峰间最小索引间隔
%
% 说明：
%   不依赖工具箱，便于纯 MATLAB 运行。

x = x(:).';
N = numel(x);

cand = [];
for i = 2:N-1
    if (x(i) >= x(i-1)) && (x(i) >= x(i+1))
        cand(end+1) = i; %#ok<AGROW>
    end
end

if isempty(cand)
    [~, idx] = max(x);
    peak_idx = idx;
    return;
end

% 按峰值从大到小筛选，并保证峰间间隔
[~, ord] = sort(x(cand), 'descend');
cand = cand(ord);

selected = [];
for i = 1:numel(cand)
    if isempty(selected) || all(abs(cand(i) - selected) >= min_dist)
        selected(end+1) = cand(i); %#ok<AGROW>
    end
end

peak_idx = sort(selected);
end
