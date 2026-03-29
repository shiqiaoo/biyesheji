function data = generate_snapshots(cfg)
%GENERATE_SNAPSHOTS 生成窄带远场阵列快拍数据

rng(cfg.signal.random_seed);

M = cfg.array.M;
L = cfg.signal.snapshots;
doas = cfg.source.true_doas_deg(:).';
K = numel(doas);

A_true = steering_ula(doas, M, cfg.array.d_lambda);

switch lower(cfg.source.source_type)
    case 'complex_gaussian'
        S = (randn(K, L) + 1i*randn(K, L)) / sqrt(2);
    case 'coherent'
        s0 = (randn(1, L) + 1i*randn(1, L)) / sqrt(2);
        S = repmat(s0, K, 1);
    otherwise
        error('未知 source_type: %s', cfg.source.source_type);
end

X_clean = A_true * S;

sig_pow = mean(abs(X_clean(:)).^2);
snr_linear = 10^(cfg.signal.snr_db / 10);
noise_pow = sig_pow / snr_linear;

N = sqrt(noise_pow/2) * (randn(M, L) + 1i*randn(M, L));
Y = X_clean + N;

data.Y = Y;
data.A_true = A_true;
data.S = S;
data.N = N;
data.noise_pow = noise_pow;
end
