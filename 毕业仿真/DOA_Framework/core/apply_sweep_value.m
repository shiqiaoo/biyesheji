function cfg2 = apply_sweep_value(cfg, varName, val)
%--------------------------------------------------------------------------
% 函数功能：
%   根据扫描变量名和当前扫描值，生成新的场景配置 cfg2。
%
% 说明：
%   这是整个工程实现“只改横轴变量，不改算法主体”的关键接口。
%--------------------------------------------------------------------------

cfg2 = cfg;

switch lower(varName)
    case 'snr_db'
        cfg2.noise.snr_db = val;

    case 'snapshots'
        cfg2.source.snapshot = val;

    case 'm'
        cfg2.array.M = val;

    case 'source_sep'
        % 默认只对双源场景做对称分离
        if cfg2.source.K ~= 2
            error('source_sep 目前默认只支持双源场景。');
        end
        center = mean(cfg.source.theta_deg);
        cfg2.source.theta_deg = [center - val/2, center + val/2];

    case 'grid_res_deg'
        cfg2.grid.res_deg = val;

    otherwise
        error('未知扫描变量：%s', varName);
end

end
