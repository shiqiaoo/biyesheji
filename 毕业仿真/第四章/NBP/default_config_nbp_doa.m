function cfg = default_config_nbp_doa()
%DEFAULT_CONFIG_NBP_DOA 返回默认配置
% 你后续调参时，优先改这里。

%% 阵列参数
cfg.array.M = 10;                 % 阵元数
cfg.array.d_over_lambda = 0.5;    % 阵元间距/波长

%% 角度栅格
cfg.grid.min_deg = -60;
cfg.grid.max_deg = 60;
cfg.grid.step_deg = 1;
cfg.grid.theta_deg = cfg.grid.min_deg:cfg.grid.step_deg:cfg.grid.max_deg;

%% 信号参数
cfg.signal.K = 2;                              % 源数（当前用于仿真与支撑提取 top-K）
cfg.signal.true_doa_deg = [-11.3, 7.6];        % 真实DOA
cfg.signal.snapshots = 200;                    % 快拍数 L
cfg.signal.SNR_dB = 0;                         % 信噪比
cfg.signal.source_power = [1.0, 0.8];          % 每个源的相对功率
cfg.signal.is_source_coherent = false;         % 是否相干，默认否

%% NBP 先验参数
cfg.prior.a = 0.5;     % a=b=0.5 即 horseshoe 特例
cfg.prior.b = 0.5;

%% 噪声精度 Gamma 先验参数
cfg.noise_prior.c = 1e-6;
cfg.noise_prior.d = 1e-6;

%% on-grid EM 参数
cfg.on_grid.max_iter = 300;
cfg.on_grid.tol = 1e-5;
cfg.on_grid.beta_init = 1;             % 初始噪声精度
cfg.on_grid.gamma_init = 1;            % 初始行方差
cfg.on_grid.verbose = true;
cfg.on_grid.use_full_sigma = true;     % 演示代码默认直接形成完整Sigma，便于理解

%% 活动支撑提取参数
cfg.support.method = 'topk_peaks';     % {'topk_peaks','topk_energy'}
cfg.support.top_k = cfg.signal.K;      % 目前默认已知源数 K，用于选取活动支撑
cfg.support.peak_min_distance = 2;     % 峰间最小索引间隔，防止重复选峰

%% off-grid 校正参数
cfg.off_grid.enable = true;
cfg.off_grid.max_iter = 30;
cfg.off_grid.tol = 1e-4;
cfg.off_grid.step_limit_factor = 0.49; % |delta| <= 0.49 * grid_step
cfg.off_grid.ridge = 1e-8;             % 最小二乘稳定项
cfg.off_grid.refresh_if_edge = true;   % 若偏移接近半格，可刷新支撑中心
cfg.off_grid.edge_ratio = 0.95;        % 判断“接近半格”的阈值比例
cfg.off_grid.verbose = true;

%% 结果与绘图参数
cfg.plot.show_on_grid_spectrum = true;
cfg.plot.show_final_spectrum = true;
cfg.plot.line_width = 1.5;

%% 随机种子
cfg.random.seed = 20260330;
end
