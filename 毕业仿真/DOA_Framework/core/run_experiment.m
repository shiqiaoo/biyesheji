function Results = run_experiment(cfg)
%--------------------------------------------------------------------------
% 函数功能：
%   统一执行整个 Monte Carlo 仿真流程。
%
% 核心流程：
%   1) 根据 sweep 变量生成不同实验场景；
%   2) 每个场景下进行多次 Monte Carlo；
%   3) 每次先生成数据，再调用各算法 wrapper；
%   4) 统一做 DOA 匹配与评估；
%   5) 统一保存结果；
%   6) 额外计算 CRLB 曲线。
%
% 说明：
%   这是整个工程的“总调度器”。
%--------------------------------------------------------------------------

if ~exist(cfg.save.outDir, 'dir')
    mkdir(cfg.save.outDir);
end

algNames = cfg.alg.enabled;
Nalg = numel(algNames);
Nx = numel(cfg.sweep.values);
Nmc = cfg.mcNum;
K = cfg.source.K;
KmaxSave = max(K, K+2);  % 给虚警预留一些保存空间

%--------------------------- 预分配结果 ----------------------------------%
Results = struct();
Results.meta = struct();
Results.meta.expName = cfg.expName;
Results.meta.timeStamp = datestr(now, 'yyyy-mm-dd HH:MM:SS');
Results.meta.algList = algNames;
Results.meta.cfg = cfg;
Results.meta.sweepVarName = cfg.sweep.varName;
Results.meta.sweepValues = cfg.sweep.values;
Results.meta.mcNum = cfg.mcNum;
Results.meta.seed0 = cfg.seed0;

Results.x_values = cfg.sweep.values;
Results.algNames = algNames;

Results.true_theta_deg = nan(Nx, Nmc, K);
Results.snr_db = nan(Nx, Nmc);
Results.snapshots = nan(Nx, Nmc);
Results.M = nan(Nx, Nmc);
Results.seed = nan(Nx, Nmc);
Results.noise_var = nan(Nx, Nmc);

Results.est_theta_raw = nan(Nalg, Nx, Nmc, KmaxSave);
Results.est_theta_match = nan(Nalg, Nx, Nmc, K);
Results.rmse_trial_deg = nan(Nalg, Nx, Nmc);
Results.runtime_sec = nan(Nalg, Nx, Nmc);
Results.success = false(Nalg, Nx, Nmc);
Results.converged = false(Nalg, Nx, Nmc);
Results.iter_num = nan(Nalg, Nx, Nmc);
Results.K_hat = nan(Nalg, Nx, Nmc);
Results.resolved = false(Nalg, Nx, Nmc);
Results.miss_num = nan(Nalg, Nx, Nmc);
Results.false_num = nan(Nalg, Nx, Nmc);

Results.rawY = cell(Nx, Nmc);
Results.rawRxx = cell(Nx, Nmc);
Results.debug = cell(Nalg, Nx, Nmc);

Results.crlb_rmse_deg = nan(1, Nx);

%--------------------------- 算法注册表 ----------------------------------%
algRegistry = containers.Map();
algRegistry('MUSIC')      = @wrap_music;
algRegistry('L1SVD')      = @wrap_l1svd;
algRegistry('OGSBI')      = @wrap_ogsbi;
algRegistry('GESBL')      = @wrap_gesbl;
algRegistry('OffGridSBL') = @wrap_offgrid_sbl;
algRegistry('RVMDOA')     = @wrap_rvm_doa;
algRegistry('RootSBL')    = @wrap_root_sbl;

%--------------------------- 主循环 --------------------------------------%
for ix = 1:Nx
    cfgx = apply_sweep_value(cfg, cfg.sweep.varName, cfg.sweep.values(ix));

    fprintf('==============================================================\n');
    fprintf('Sweep %d / %d, %s = %.4g\n', ix, Nx, cfg.sweep.varName, cfg.sweep.values(ix));

    %--- 当前 sweep 点上的 CRLB ---%
    Rs = diag(cfgx.source.power(:));
    Atrue_crlb = steering_ula(cfgx.source.theta_deg, cfgx.array.M, cfgx.array.d_over_lambda);
    signalPower_crlb = real(trace(Atrue_crlb * Rs * Atrue_crlb') / cfgx.array.M);
    sigma2_crlb = signalPower_crlb / (10^(cfgx.noise.snr_db/10));
    [~, ~, Results.crlb_rmse_deg(ix)] = crlb_doa_det_ula( ...
        cfgx.source.theta_deg, cfgx.array.M, cfgx.array.d_over_lambda, ...
        cfgx.source.snapshot, sigma2_crlb, Rs);

    for imc = 1:Nmc
        seed = cfg.seed0 + ix*10000 + imc;
        trial = generate_doa_data(cfgx, seed);

        % 统一算法输入
        algInput = struct();
        algInput.Y = trial.Y;
        algInput.Rxx = trial.Rxx;
        algInput.array = cfgx.array;
        algInput.source = cfgx.source;
        algInput.grid = trial.grid;
        algInput.noise = cfgx.noise;
        algInput.common = cfgx.common;
        algInput.eval = cfgx.eval;
        algInput.seed = seed;

        for ia = 1:Nalg
            algName = algNames{ia};
            algFcn = algRegistry(algName);

            try
                algOut = algFcn(algInput, cfgx.algParam.(algName));
                evalOut = evaluate_doa(algOut.theta_hat_deg, trial.theta_true_deg, cfgx);

                Results = save_trial_result(Results, ix, imc, ia, trial, algOut, evalOut, cfgx);

            catch ME
                warning('算法 %s 在 ix=%d, imc=%d 时出错：%s', algName, ix, imc, ME.message);

                algOut = struct();
                algOut.name = algName;
                algOut.theta_hat_deg = [];
                algOut.K_hat = 0;
                algOut.runtime_sec = nan;
                algOut.success = false;
                algOut.converged = false;
                algOut.iter_num = nan;
                algOut.stop_flag = ['ERROR: ' ME.message];
                algOut.spectrum = [];
                algOut.grid_deg = [];
                algOut.debug = struct();

                evalOut = evaluate_doa([], trial.theta_true_deg, cfgx);

                Results = save_trial_result(Results, ix, imc, ia, trial, algOut, evalOut, cfgx);
            end
        end

        fprintf('  MC %d / %d 完成。\n', imc, Nmc);
    end
end

%--------------------------- 汇总统计 ------------------------------------%
Results.rmse_mean_deg = squeeze(mean_omit_nan(Results.rmse_trial_deg, 3));
Results.runtime_mean_sec = squeeze(mean_omit_nan(Results.runtime_sec, 3));
Results.success_rate = squeeze(mean(double(Results.success), 3));
Results.resolve_rate = squeeze(mean(double(Results.resolved), 3));

%--------------------------- 保存文件 ------------------------------------%
saveFile = fullfile(cfg.save.outDir, [cfg.expName '_' datestr(now,'yyyymmdd_HHMMSS') '.mat']);
Results.meta.saveFile = saveFile;
save(saveFile, 'Results', '-v7.3');

fprintf('结果已保存到：%s\n', saveFile);

end
