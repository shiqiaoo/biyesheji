function Data = generate_mmv_doa_data(cfg)
%GENERATE_MMV_DOA_DATA 生成 MMV-DOA 仿真数据
%
% 输出：
%   Data.Y         : M x L 观测矩阵
%   Data.X_true    : K x L 真实源信号
%   Data.A_true    : M x K 真实导向矩阵
%   Data.noise_var : 噪声方差

rng(cfg.random.seed);

M = cfg.array.M;
L = cfg.signal.snapshots;
K = cfg.signal.K;
doa_deg = cfg.signal.true_doa_deg(:).';
pow = cfg.signal.source_power(:).';

% 真实导向矩阵
A_true = build_ula_dictionary(doa_deg, cfg.array.d_over_lambda, M);

% 真实源信号
if cfg.signal.is_source_coherent
    s0 = (randn(1, L) + 1j * randn(1, L)) / sqrt(2);
    X_true = repmat(s0, K, 1);
    X_true = diag(sqrt(pow)) * X_true;
else
    X_true = (randn(K, L) + 1j * randn(K, L)) / sqrt(2);
    X_true = diag(sqrt(pow)) * X_true;
end

% 无噪观测
Y_clean = A_true * X_true;

% 噪声方差（按观测平均功率定义 SNR）
signal_power = norm(Y_clean, 'fro')^2 / (M * L);
noise_var = signal_power / (10^(cfg.signal.SNR_dB / 10));

Noise = sqrt(noise_var/2) * (randn(M, L) + 1j * randn(M, L));
Y = Y_clean + Noise;

Data.Y = Y;
Data.Y_clean = Y_clean;
Data.X_true = X_true;
Data.A_true = A_true;
Data.noise_var = noise_var;
Data.true_doa_deg = doa_deg;
end
