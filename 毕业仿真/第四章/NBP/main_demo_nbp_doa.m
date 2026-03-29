addpath(genpath(fileparts(mfilename('fullpath'))));

%% main_demo_nbp_doa.m
% 基于 NBP 先验与支撑集限制一阶 off-grid 校正的 MMV-SBL DOA 估计
% -------------------------------------------------------------------------
% 说明：
% 1) 本脚本是整个工程的统一入口。
% 2) 代码结构尽量保持“参数配置 -> 数据生成 -> 算法求解 -> 结果绘图”的固定框架，
%    方便你后续替换阵列参数、快拍数、SNR、真实角度和算法超参数。
% 3) 当前实现对应你论文中已经定型的两阶段算法：
%       阶段1：on-grid NBP-SBL EM 迭代
%       阶段2：支撑集限制的一阶 off-grid 校正
% 4) 若后续你想做蒙特卡洛实验，只需在外层自己再套一层 for trial 循环即可。
%
% 作者：OpenAI（按你的论文算法整理）
% -------------------------------------------------------------------------

clear; clc; close all;

%% 1) 读取默认配置
cfg = default_config_nbp_doa();

%% 2) 生成仿真数据
Data = generate_mmv_doa_data(cfg);

%% 3) 运行算法
Results = run_nbp_sbl_doa(cfg, Data);

%% 4) 打印结果
disp('================ 估计结果 ================');
disp(['真实DOA(度)：', num2str(cfg.signal.true_doa_deg)]);
disp(['On-grid估计DOA(度)：', num2str(Results.on_grid.est_doa_deg)]);
disp(['最终估计DOA(度)：', num2str(Results.final.est_doa_deg)]);
disp(['最终偏移量(度)：', num2str(Results.off_grid.delta_deg.')]);

%% 5) 绘图
plot_nbp_doa_results(cfg, Data, Results);
