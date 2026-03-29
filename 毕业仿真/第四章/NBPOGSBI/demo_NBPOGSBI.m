clc; clear; close all;

%======================= 1. 阵列与信号参数 ==============================%
M = 8;                     % 阵元数
T = 100;                   % 快拍数
K = 2;                     % 源数
SNR_dB = 10;               % 信噪比

true_doa = [-8.3, 11.7];   % 真实 DOA（故意不在网格上）
angleGrid = -30:1:30;      % 粗网格，便于体现 off-grid 优势

d = 0.5;                   % 阵元间距（单位：波长）
sensor_pos = ((0:M-1) - (M-1)/2).' * d;

arrayGeom = struct();
arrayGeom.sensor_pos = sensor_pos;

%======================= 2. 生成数据 ====================================%
A_true = zeros(M, K);
for k = 1:K
    A_true(:,k) = exp(-1j * 2*pi * sensor_pos * sind(true_doa(k)));
end

S = (randn(K,T) + 1j*randn(K,T)) / sqrt(2);

Y0 = A_true * S;

signal_power = norm(Y0, 'fro')^2 / (M*T);
noise_power = signal_power / (10^(SNR_dB/10));
noise = sqrt(noise_power/2) * (randn(M,T) + 1j*randn(M,T));

Y = Y0 + noise;

%======================= 3. 算法参数 ====================================%
opts = struct();
opts.maxIter    = 200;
opts.tol        = 1e-5;
opts.verbose    = true;

% NBP 先验参数
opts.nbp_a      = 0.5;
opts.nbp_b      = 1.0;
opts.nbp_tau    = 1.0;

% 初始化
opts.gamma_init = ones(1, numel(angleGrid));
opts.beta_init  = zeros(1, numel(angleGrid));

%======================= 4. 运行算法 ====================================%
Result = wrap_ogsbi_nbp(Y, arrayGeom, angleGrid, K, opts);

disp('真实DOA:');
disp(true_doa);

disp('估计DOA:');
disp(Result.doa_est);

%======================= 5. 画谱 ========================================%
figure;
plot(Result.grid + Result.beta, 10*log10(Result.spectrum / max(Result.spectrum) + 1e-12), 'LineWidth', 1.5);
hold on;
xline(true_doa(1), '--');
xline(true_doa(2), '--');
grid on;
xlabel('DOA (deg)');
ylabel('Normalized Spectrum (dB)');
title('OGSBI-NBP Spectrum');
legend('OGSBI-NBP', 'True DOA');