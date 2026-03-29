function Results = save_result_struct(cfg, data, result, est_doas_deg, rmse_deg)
%SAVE_RESULT_STRUCT 统一打包结果
Results = struct();
Results.cfg = cfg;
Results.data = data;
Results.result = result;
Results.est_doas_deg = est_doas_deg;
Results.rmse_deg = rmse_deg;
end
