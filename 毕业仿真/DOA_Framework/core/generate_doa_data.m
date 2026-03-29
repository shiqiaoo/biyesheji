function trial = generate_doa_data(cfg, seed)
%--------------------------------------------------------------------------
% 函数功能：
%   按当前配置生成单次 Monte Carlo 的观测数据。
%
% 输出：
%   trial.Y              : M x T 复观测矩阵
%   trial.Rxx            : 样本协方差矩阵
%   trial.theta_true_deg : 真值DOA
%   trial.A_true         : 真值导向矩阵
%   trial.S_true         : 信源矩阵
%   trial.N_true         : 噪声矩阵
%   trial.noise_var      : 噪声方差
%   trial.grid           : 当前角度网格
%--------------------------------------------------------------------------

rng(seed);

M = cfg.array.M;
T = cfg.source.snapshot;
K = cfg.source.K;
theta_true_deg = cfg.source.theta_deg(:).';
powerVec = cfg.source.power(:).';

if numel(theta_true_deg) ~= K
    error('cfg.source.theta_deg 的个数必须等于 cfg.source.K');
end
if numel(powerVec) ~= K
    error('cfg.source.power 的个数必须等于 cfg.source.K');
end

% 1) 构造阵列导向矩阵
A_true = steering_ula(theta_true_deg, M, cfg.array.d_over_lambda);

% 2) 生成信源
switch lower(cfg.source.signalType)
    case 'complex_gaussian'
        S = (randn(K,T) + 1j*randn(K,T)) / sqrt(2);
    case 'qpsk'
        realPart = sign(randn(K,T));
        imagPart = sign(randn(K,T));
        S = (realPart + 1j*imagPart) / sqrt(2);
    otherwise
        error('未知信号类型：%s', cfg.source.signalType);
end

% 引入功率缩放
S = diag(sqrt(powerVec)) * S;

% 简单相关性扩展：如果 coherence > 0，则让后续源部分相关
rho = cfg.source.coherence;
if rho > 0 && K >= 2
    for k = 2:K
        S(k,:) = rho * S(1,:) + sqrt(max(1-rho^2, 0)) * S(k,:);
    end
end

% 3) 无噪声接收数据
Y0 = A_true * S;

% 4) 根据 SNR 设定噪声方差
signalPower = norm(Y0, 'fro')^2 / (M*T);
snrLin = 10^(cfg.noise.snr_db / 10);
noise_var = signalPower / snrLin;

N = sqrt(noise_var/2) * (randn(M,T) + 1j*randn(M,T));
Y = Y0 + N;

% 5) 样本协方差
Rxx = (Y * Y') / T;

% 6) 构造网格
grid = build_grid(cfg);

% 输出
trial = struct();
trial.seed = seed;
trial.Y = Y;
trial.Rxx = Rxx;
trial.theta_true_deg = theta_true_deg;
trial.A_true = A_true;
trial.S_true = S;
trial.N_true = N;
trial.noise_var = noise_var;
trial.grid = grid;
trial.snr_db = cfg.noise.snr_db;
trial.snapshots = T;
trial.M = M;
trial.K_true = K;
trial.source_power = powerVec;
trial.d_over_lambda = cfg.array.d_over_lambda;
trial.source_coherence = cfg.source.coherence;

end
