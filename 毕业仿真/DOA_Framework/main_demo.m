%% main_demo.m
%--------------------------------------------------------------------------
% 文件功能：
%   本脚本是整个工程的主入口，用于演示如何运行七算法 DOA 统一仿真框架。
%
% 使用步骤：
%   1) 将整个工程目录加入 MATLAB 路径；
%   2) 直接运行本脚本；
%   3) 程序会自动生成结果文件，并绘制 RMSE / 运行时间 / CRLB 曲线。
%
% 说明：
%   - 默认阵列为 ULA；
%   - 默认是双源场景，但配置中可以改成多源；
%   - 默认横轴扫描变量为 SNR，也可以切换为 snapshots / M / source_sep。
%--------------------------------------------------------------------------

clear; clc; close all;

addpath(genpath(pwd));

cfg = default_config();

%--------------------- 你可以在这里快速改实验参数 ------------------------%
cfg.expName = 'demo_seven_algo_doa';
cfg.mcNum = 20;                  % 演示默认次数，正式论文可设成 100/200/500
cfg.seed0 = 20260326;

cfg.sweep.varName = 'snr_db';    % 可选: 'snr_db' / 'snapshots' / 'M' / 'source_sep'
cfg.sweep.values  = -10:5:20;

cfg.array.M = 10;
cfg.array.d_over_lambda = 0.5;

cfg.source.K = 2;
cfg.source.theta_deg = [-6, 8];  % 真实DOA，可扩展为更多源
cfg.source.power = [1, 1];
cfg.source.snapshot = 200;
cfg.source.signalType = 'complex_gaussian';   % complex_gaussian / qpsk
cfg.source.coherence = 0;                     % 0表示不相干

cfg.noise.snr_db = 0;

cfg.grid.theta_min = -60;
cfg.grid.theta_max = 60;
cfg.grid.res_deg = 1;

cfg.eval.matchTolDeg = 3;       % 成功判定角度阈值
cfg.eval.peakMinSepDeg = 1.5;   % 峰值最小间隔

cfg.save.level = 'full';
cfg.save.saveY = true;
cfg.save.saveRxx = true;
cfg.save.saveSpectrum = true;
cfg.save.savePosterior = false;
cfg.save.outDir = fullfile(pwd, 'results');

% 七算法列表
cfg.alg.enabled = {'OGSBI','GESBL','MUSIC','L1SVD','OffGridSBL','RVMDOA','RootSBL'};

%--------------------------- 运行仿真 ------------------------------------%
Results = run_experiment(cfg);

%--------------------------- 画图 ----------------------------------------%
plot_rmse_curves(Results);
plot_runtime_curves(Results);

% 画一个示例伪谱图（取第1个sweep点、第1次MC）
plot_single_trial_spectrum(Results, 2, 1);

disp('主程序执行完成。结果已保存到 results 文件夹。');
