function grid = build_grid(cfg)
%--------------------------------------------------------------------------
% 函数功能：
%   根据配置 cfg 构造角度网格。
%
% 输出：
%   grid.theta_deg : 行向量，单位为度
%   grid.N         : 网格点数
%--------------------------------------------------------------------------

grid = struct();
grid.theta_deg = cfg.grid.theta_min : cfg.grid.res_deg : cfg.grid.theta_max;
grid.theta_deg = grid.theta_deg(:).';
grid.N = numel(grid.theta_deg);

end
