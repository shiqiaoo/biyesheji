function rmse_deg = compute_rmse_deg(true_doas_deg, est_doas_deg)
%COMPUTE_RMSE_DEG 计算 DOA RMSE
true_doas_deg = sort(true_doas_deg(:).');
est_doas_deg = sort(est_doas_deg(:).');

K = numel(true_doas_deg);
if isempty(est_doas_deg)
    rmse_deg = inf;
    return;
end
if numel(est_doas_deg) < K
    est_doas_deg = [est_doas_deg, repmat(est_doas_deg(end), 1, K - numel(est_doas_deg))];
elseif numel(est_doas_deg) > K
    est_doas_deg = est_doas_deg(1:K);
end

rmse_deg = sqrt(mean((true_doas_deg - est_doas_deg).^2));
end
