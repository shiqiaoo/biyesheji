function evalOut = evaluate_doa(theta_hat_deg, theta_true_deg, cfg)
%--------------------------------------------------------------------------
% 函数功能：
%   对单次 Monte Carlo 的 DOA 估计结果进行评估。
%
% 输出：
%   evalOut.theta_hat_match_deg  : 匹配后的估计角度
%   evalOut.theta_err_deg        : 匹配误差
%   evalOut.sq_err_deg2          : 平方误差
%   evalOut.rmse_trial_deg       : 本次试验RMSE
%   evalOut.resolved             : 是否分辨成功
%   evalOut.miss_num             : 漏检数
%   evalOut.false_num            : 虚警数
%--------------------------------------------------------------------------

if nargin < 3 || isempty(cfg)
    cfg.eval.matchTolDeg = 3;
end

theta_true_deg = theta_true_deg(:).';

[theta_match, match_idx, miss_num, false_num] = match_doa_estimates(theta_hat_deg, theta_true_deg);

theta_err_deg = theta_match - theta_true_deg;
sq_err_deg2 = theta_err_deg.^2;

validMask = ~isnan(theta_match);
if any(validMask)
    rmse_trial_deg = sqrt(mean(sq_err_deg2(validMask)));
    resolved = all(abs(theta_err_deg(validMask)) <= cfg.eval.matchTolDeg) ...
             && (sum(validMask) == numel(theta_true_deg));
else
    rmse_trial_deg = nan;
    resolved = false;
end

evalOut = struct();
evalOut.theta_hat_match_deg = theta_match;
evalOut.match_idx = match_idx;
evalOut.theta_err_deg = theta_err_deg;
evalOut.sq_err_deg2 = sq_err_deg2;
evalOut.rmse_trial_deg = rmse_trial_deg;
evalOut.resolved = resolved;
evalOut.miss_num = miss_num;
evalOut.false_num = false_num;

end
