function cfg = default_config()
%DEFAULT_CONFIG 统一的参数配置入口
% 说明：
% 1) 后续做任何实验，优先改这里的参数；
% 2) 算法代码内部尽量不写死参数，方便论文扫参。

%% 阵列参数
cfg.array.M = 8;                  % 阵元数
cfg.array.d_lambda = 0.5;         % 阵元间距（单位：波长）

%% 信源参数
cfg.source.true_doas_deg = [-10, 15];
cfg.source.K = numel(cfg.source.true_doas_deg);
cfg.source.source_type = 'complex_gaussian';   % 'complex_gaussian' or 'coherent'

%% 信号与噪声参数
cfg.signal.snapshots = 200;
cfg.signal.snr_db = 0;
cfg.signal.random_seed = 20260330;

%% 初始网格参数
cfg.grid.init_min_deg = -60;
cfg.grid.init_max_deg = 60;
cfg.grid.init_step_deg = 4;       % 初始粗网格
cfg.grid.min_separation_deg = 0.5;

%% Gamma 超先验参数
cfg.hyper.a = 1.0;
cfg.hyper.b = 1e-6;
cfg.hyper.c = 1.0;
cfg.hyper.d = 1e-6;

%% 初始化
cfg.init.gamma0 = 1e-2;           % gamma 初值
cfg.init.beta0 = 1;               % beta 初值，可在算法内用数据进一步修正

%% 内层 CB-SBL 迭代
cfg.inner.max_iters = 80;
cfg.inner.tol_gamma_rel = 1e-4;
cfg.inner.tol_beta_rel = 1e-4;
cfg.inner.eps_reg = 1e-10;

%% 外层网格演化
cfg.outer.max_iters = 15;
cfg.outer.tol_grid_change_deg = 1e-3;
cfg.outer.tol_spectrum_rel = 1e-3;

% 活跃原子判定
cfg.evolution.tau_act = 1e-3;

% Growth 参数
cfg.evolution.growth_half_width_deg = 3.0;
cfg.evolution.growth_num_candidates_each_side = 2;   % 每侧候选点数
cfg.evolution.tau_grow = 1e-4;

% Merge 参数
cfg.evolution.tau_theta_deg = 1.0;
cfg.evolution.tau_rho = 0.95;

% Prune 参数
cfg.evolution.tau_gamma = 1e-6;
cfg.evolution.tau_w_energy = 1e-6;

%% 结果提取
cfg.extract.max_num_peaks = cfg.source.K;
cfg.extract.peak_guard_deg = 2.0;

%% 绘图
cfg.plot.show_fig = true;
cfg.plot.xlim_deg = [cfg.grid.init_min_deg, cfg.grid.init_max_deg];

end
