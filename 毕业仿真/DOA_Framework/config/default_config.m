function cfg = default_config()
%--------------------------------------------------------------------------
% 函数功能：
%   返回一个默认配置结构体 cfg。
%
% 设计思想：
%   所有可变实验参数都尽量放到 cfg 里统一管理，这样你后面：
%   - 改横轴变量
%   - 改阵元数
%   - 改快拍数
%   - 改信源数
%   - 改网格精度
%   都不需要改算法主体代码。
%--------------------------------------------------------------------------

cfg = struct();

%------------------------ 基本实验设置 -----------------------------------%
cfg.expName = 'doa_experiment';
cfg.mcNum = 50;
cfg.seed0 = 20260326;

%------------------------ 扫描变量设置 -----------------------------------%
cfg.sweep = struct();
cfg.sweep.varName = 'snr_db';      % 'snr_db' / 'snapshots' / 'M' / 'source_sep'
cfg.sweep.values  = -10:2:20;

%------------------------ 阵列设置 ---------------------------------------%
cfg.array = struct();
cfg.array.type = 'ULA';
cfg.array.M = 10;
cfg.array.d_over_lambda = 0.5;

%------------------------ 信源设置 ---------------------------------------%
cfg.source = struct();
cfg.source.K = 2;
cfg.source.theta_deg = [-5, 8];
cfg.source.power = [1, 1];
cfg.source.snapshot = 200;
cfg.source.signalType = 'complex_gaussian';   % 'complex_gaussian' / 'qpsk'
cfg.source.coherence = 0;                     % 0表示不相干；可扩展

%------------------------ 噪声设置 ---------------------------------------%
cfg.noise = struct();
cfg.noise.snr_db = 0;

%------------------------ 网格设置 ---------------------------------------%
cfg.grid = struct();
cfg.grid.theta_min = -60;
cfg.grid.theta_max = 60;
cfg.grid.res_deg = 1;

%------------------------ 评估设置 ---------------------------------------%
cfg.eval = struct();
cfg.eval.matchTolDeg = 3;
cfg.eval.peakMinSepDeg = 1.5;

%------------------------ 保存设置 ---------------------------------------%
cfg.save = struct();
cfg.save.level = 'full';           % 'basic' / 'full' / 'debug'
cfg.save.saveY = true;
cfg.save.saveRxx = true;
cfg.save.saveSpectrum = true;
cfg.save.savePosterior = false;
cfg.save.outDir = fullfile(pwd, 'results');

%------------------------ 算法列表 ---------------------------------------%
cfg.alg = struct();
cfg.alg.enabled = {'OGSBI','GESBL','MUSIC','L1SVD','OffGridSBL','RVMDOA','RootSBL'};

%------------------------ 通用算法参数 -----------------------------------%
cfg.common = struct();
cfg.common.maxIter = 200;
cfg.common.tol = 1e-4;
cfg.common.damping = 0.7;
cfg.common.peakNum = cfg.source.K;

%------------------------ 各算法独立参数 ---------------------------------%
cfg.algParam = struct();

% MUSIC
cfg.algParam.MUSIC = struct();
cfg.algParam.MUSIC.useKnownK = true;

% L1-SVD
cfg.algParam.L1SVD = struct();
cfg.algParam.L1SVD.lambda = 0.12;     % 稀疏正则化系数
cfg.algParam.L1SVD.maxIter = 300;
cfg.algParam.L1SVD.tol = 1e-5;
cfg.algParam.L1SVD.step = [];         % 留空则自动估计步长

% OGSBI
cfg.algParam.OGSBI = struct();
cfg.algParam.OGSBI.maxIter = 150;
cfg.algParam.OGSBI.tol = 1e-4;
cfg.algParam.OGSBI.damping = 0.8;
cfg.algParam.OGSBI.deltaMaxDeg = 0.5; % 单次细化允许的最大偏移

% GESBL
cfg.algParam.GESBL = struct();
cfg.algParam.GESBL.maxIter = 150;
cfg.algParam.GESBL.tol = 1e-4;
cfg.algParam.GESBL.damping = 0.6;

% Off-grid SBL
cfg.algParam.OffGridSBL = struct();
cfg.algParam.OffGridSBL.maxIter = 150;
cfg.algParam.OffGridSBL.tol = 1e-4;
cfg.algParam.OffGridSBL.deltaMaxDeg = 0.8;

% RVM-DOA
cfg.algParam.RVMDOA = struct();
cfg.algParam.RVMDOA.maxIter = 150;
cfg.algParam.RVMDOA.tol = 1e-4;
cfg.algParam.RVMDOA.pruneThres = 1e6;

% Root-SBL
cfg.algParam.RootSBL = struct();
cfg.algParam.RootSBL.maxIter = 150;
cfg.algParam.RootSBL.tol = 1e-4;
cfg.algParam.RootSBL.localFineGrid = 0.05;   % 局部细化分辨率（度）

end
