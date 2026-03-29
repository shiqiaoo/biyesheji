function Results = save_trial_result(Results, ix, imc, ia, trial, algOut, evalOut, cfg)
%--------------------------------------------------------------------------
% 函数功能：
%   将单次仿真结果写入统一的 Results 结构体中。
%--------------------------------------------------------------------------

K = trial.K_true;

%--------------------------- 场景信息 ------------------------------------%
Results.true_theta_deg(ix, imc, 1:K) = trial.theta_true_deg;
Results.snr_db(ix, imc) = trial.snr_db;
Results.snapshots(ix, imc) = trial.snapshots;
Results.M(ix, imc) = trial.M;
Results.seed(ix, imc) = trial.seed;
Results.noise_var(ix, imc) = trial.noise_var;

if cfg.save.saveY
    Results.rawY{ix, imc} = trial.Y;
end
if cfg.save.saveRxx
    Results.rawRxx{ix, imc} = trial.Rxx;
end

%--------------------------- 算法结果 ------------------------------------%
Khat = min(numel(algOut.theta_hat_deg), size(Results.est_theta_raw,4));
Kmatch = min(numel(evalOut.theta_hat_match_deg), size(Results.est_theta_match,4));

if Khat > 0
    Results.est_theta_raw(ia, ix, imc, 1:Khat) = algOut.theta_hat_deg(1:Khat);
end
if Kmatch > 0
    Results.est_theta_match(ia, ix, imc, 1:Kmatch) = evalOut.theta_hat_match_deg(1:Kmatch);
end

Results.rmse_trial_deg(ia, ix, imc) = evalOut.rmse_trial_deg;
Results.runtime_sec(ia, ix, imc) = algOut.runtime_sec;
Results.success(ia, ix, imc) = logical(algOut.success);
Results.converged(ia, ix, imc) = logical(algOut.converged);
Results.iter_num(ia, ix, imc) = algOut.iter_num;
Results.K_hat(ia, ix, imc) = algOut.K_hat;
Results.resolved(ia, ix, imc) = evalOut.resolved;
Results.miss_num(ia, ix, imc) = evalOut.miss_num;
Results.false_num(ia, ix, imc) = evalOut.false_num;

if cfg.save.saveSpectrum
    Results.debug{ia, ix, imc} = algOut;
else
    % 为减小体积，只保留少数字段
    Results.debug{ia, ix, imc} = struct( ...
        'name', algOut.name, ...
        'stop_flag', algOut.stop_flag, ...
        'iter_num', algOut.iter_num, ...
        'runtime_sec', algOut.runtime_sec);
end

end
