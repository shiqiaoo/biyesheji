function y = mean_omit_nan(X, dim)
%--------------------------------------------------------------------------
% 兼容版忽略 NaN 求均值函数，避免不同 MATLAB 版本对 nanmean / omitnan
% 支持不一致的问题。
%--------------------------------------------------------------------------

if nargin < 2
    dim = 1;
end

mask = ~isnan(X);
count = sum(mask, dim);
X(~mask) = 0;
y = sum(X, dim) ./ max(count, 1);
y(count == 0) = nan;

end
