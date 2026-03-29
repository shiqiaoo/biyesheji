function A = normalize_columns(A)
%NORMALIZE_COLUMNS 列归一化，避免不同原子范数影响 gamma 更新
col_norms = sqrt(sum(abs(A).^2, 1));
col_norms = max(col_norms, 1e-12);
A = A ./ col_norms;
end
