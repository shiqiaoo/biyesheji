function algOut = wrap_music(in, algCfg)
%--------------------------------------------------------------------------
% 算法名称：MUSIC
%
% 原理概述：
%   1) 用样本协方差做特征分解；
%   2) 将最小特征值对应特征向量构成噪声子空间；
%   3) 对每个候选角度 theta，计算 MUSIC 伪谱：
%        P(theta) = 1 / (a^H En En^H a)
%   4) 取伪谱峰值作为 DOA 估计。
%--------------------------------------------------------------------------

t0 = tic;

Y = in.Y;
Rxx = in.Rxx;
M = in.array.M;
grid_deg = in.grid.theta_deg;
K = in.source.K;

[Vec, Val] = eig(Rxx);
eigvals = real(diag(Val));
[~, idx] = sort(eigvals, 'descend');
Vec = Vec(:, idx);
eigvals = eigvals(idx);

if algCfg.useKnownK
    K_use = K-1;
else
    K_use = K;   % 这里先默认用真值源数，后续可扩展AIC/MDL
end

En = Vec(:, K_use+1:end);

Agrid = steering_ula(grid_deg, M, in.array.d_over_lambda);
Pmusic = zeros(1, numel(grid_deg));
ProjN = En * En';

for n = 1:numel(grid_deg)
    a = Agrid(:,n);
    Pmusic(n) = 1 / real(a' * ProjN * a + 1e-12);
end

[theta_hat_deg, peak_idx] = select_topk_from_spectrum(Pmusic, grid_deg, K_use, in.eval.peakMinSepDeg);

algOut = struct();
algOut.name = 'MUSIC';
algOut.theta_hat_deg = theta_hat_deg(:).';
algOut.K_hat = numel(theta_hat_deg);
algOut.runtime_sec = toc(t0);
algOut.success = true;
algOut.converged = true;
algOut.iter_num = 1;
algOut.stop_flag = 'done';
algOut.spectrum = real(Pmusic);
algOut.grid_deg = grid_deg;
algOut.debug = struct();
algOut.debug.eigvals = eigvals;
algOut.debug.En = En;
algOut.debug.peak_idx = peak_idx;
algOut.debug.pseudospectrum = real(Pmusic);

end
