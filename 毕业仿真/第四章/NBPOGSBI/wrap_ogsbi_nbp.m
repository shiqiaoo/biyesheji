function Result = wrap_ogsbi_nbp(Y, arrayGeom, angleGrid, K, opts)
%--------------------------------------------------------------------------
% wrap_ogsbi_nbp
%
% 功能：
%   OGSBI 的 off-grid 观测模型 + NBP 稀疏先验 的 DOA 估计封装接口。
%
% 输入：
%   Y         : M x T 复数观测矩阵
%   arrayGeom : 阵列结构体，至少包含
%               .sensor_pos    -> Mx1 阵元位置（单位：波长）
%   angleGrid : 1 x N 角度网格，单位：度
%   K         : 源数（用于最终取峰）
%   opts      : 参数结构体，可缺省
%
% 输出：
%   Result     : 结构体，包含
%       .alg_name        -> 算法名
%       .doa_est         -> 估计 DOA（度）
%       .spectrum        -> 空间谱
%       .grid            -> 使用的网格
%       .beta            -> 离格偏移量（单位：度）
%       .gamma           -> 行方差超参数
%       .alpha0          -> 噪声精度
%       .mu              -> 后验均值
%       .Sigma           -> 后验协方差
%       .iter            -> 实际迭代次数
%       .converged       -> 是否收敛
%       .history         -> 迭代历史
%
% 说明：
%   1) 这里保留了 OGSBI 的 off-grid 建模思想；
%   2) 只把原文中的 Laplace 层次先验替换为 NBP 先验；
%   3) 该版本适合作为“OGSBI-NBP”对比算法基线。
%--------------------------------------------------------------------------

    if nargin < 5
        opts = struct();
    end

    opts = fill_default_opts(opts, Y, angleGrid);

    % 阵列导向矩阵 A 和一阶导数矩阵 B
    [A, B] = build_offgrid_dictionary(arrayGeom, angleGrid);

    % 调核心求解器
    out = core_ogsbi_nbp(Y, A, B, angleGrid, K, opts);

    % 组织输出
    Result = struct();
    Result.alg_name   = 'OGSBI-NBP';
    Result.doa_est    = out.doa_est(:).';
    Result.spectrum   = out.spectrum(:).';
    Result.grid       = angleGrid(:).';
    Result.beta       = out.beta(:).';
    Result.gamma      = out.gamma(:).';
    Result.alpha0     = out.alpha0;
    Result.mu         = out.mu;
    Result.Sigma      = out.Sigma;
    Result.iter       = out.iter;
    Result.converged  = out.converged;
    Result.history    = out.history;
end


%======================== 子函数：默认参数 ================================%
function opts = fill_default_opts(opts, Y, angleGrid)

    [M, T] = size(Y);
    r = mean(diff(angleGrid));   % 网格间隔（默认均匀网格）

    if ~isfield(opts, 'maxIter'),       opts.maxIter = 300;          end
    if ~isfield(opts, 'tol'),           opts.tol = 1e-5;             end
    if ~isfield(opts, 'verbose'),       opts.verbose = true;         end
    if ~isfield(opts, 'gridStep'),      opts.gridStep = r;           end
    if ~isfield(opts, 'betaMaxAbs'),    opts.betaMaxAbs = r/2;       end

    % NBP 先验参数：gamma ~ BetaPrime(a,b,tau)
    if ~isfield(opts, 'nbp_a'),         opts.nbp_a = 0.5;            end
    if ~isfield(opts, 'nbp_b'),         opts.nbp_b = 1.0;            end
    if ~isfield(opts, 'nbp_tau'),       opts.nbp_tau = 1.0;          end

    % 噪声精度 alpha0 的 Gamma 超先验
    if ~isfield(opts, 'noise_c'),       opts.noise_c = 1e-6;         end
    if ~isfield(opts, 'noise_d'),       opts.noise_d = 1e-6;         end

    % 初始化
    if ~isfield(opts, 'alpha0_init')
        yvar = max(var(Y(:)), 1e-8);
        opts.alpha0_init = 1 / yvar;
    end

    if ~isfield(opts, 'gamma_init')
        opts.gamma_init = ones(1, numel(angleGrid));
    end

    if ~isfield(opts, 'beta_init')
        opts.beta_init = zeros(1, numel(angleGrid));
    end

    if ~isfield(opts, 'eps_reg'),       opts.eps_reg = 1e-12;        end
    if ~isfield(opts, 'beta_cd_loops'), opts.beta_cd_loops = 3;      end
    if ~isfield(opts, 'M'),             opts.M = M;                  end
    if ~isfield(opts, 'T'),             opts.T = T;                  end
end


%====================== 子函数：构造 A, B ================================%
function [A, B] = build_offgrid_dictionary(arrayGeom, angleGrid)
%--------------------------------------------------------------------------
% A(:,n) = a(theta_n)
% B(:,n) = da(theta)/dtheta |_{theta = theta_n}
%
% 这里默认窄带远场 ULA/任意线阵通用形式，只要给阵元位置 sensor_pos 即可。
% sensor_pos 单位为波长，即 d/lambda。
%
% steering:
%   a_m(theta) = exp(-j*2*pi*pos_m*sin(theta))
%
% 导数：
%   da/dtheta = a(theta) .* (-j*2*pi*pos_m*cos(theta)*pi/180)
%   因为 theta 用“度”，所以多一个 pi/180
%--------------------------------------------------------------------------

    sensor_pos = arrayGeom.sensor_pos(:);  % Mx1
    M = numel(sensor_pos);
    N = numel(angleGrid);

    A = zeros(M, N);
    B = zeros(M, N);

    for n = 1:N
        th = angleGrid(n);
        s = sind(th);
        c = cosd(th);

        a = exp(-1j * 2*pi * sensor_pos * s);
        da = a .* (-1j * 2*pi * sensor_pos * c * pi/180);

        A(:, n) = a;
        B(:, n) = da;
    end
end