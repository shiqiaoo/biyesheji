clear all;
close all;
clc

resolution = 2;
grid = (0:resolution:180)';

SNR = -10;

M = 8;
K = 2;
N = length(grid);
T = 200;

issvd = true;
% issvd = false;

% true DOA
theta = [20.3 88.6]';

% true Phi
Phi = zeros(M,K);
for m = 1:M
    for k = 1:K
        Phi(m,k) = exp(1i * pi * (m-(M+1)/2) * cos(theta(k)/180*pi));
    end
end

% true signal
% random signals
amp = [1 1]';
if T == 1
    X = exp(1i*2*pi*unifrnd(0,1,2,1));
else
    X1 = (randn(K,T) + 1i * randn(K,T)) / sqrt(2);
    X = diag(amp) * X1;
end

% % correlated signals
% amp = [1 1]';
% x1 = (randn(1,200) + 1i *randn(1,200))/sqrt(2);
% y1 = (randn(1,200) + 1i *randn(1,200))/sqrt(2);
% x2 = .99*x1 + sqrt(1-.99^2)*y1;
% X = diag(amp) * [x1; x2];

% observed signal
Y = Phi * X;
sigma2 = 10^(-SNR/10) * norm(Y,'fro')^2 / (M * T);
% error
E = sqrt(sigma2)/sqrt(2)*randn(M,T) + 1i*sqrt(sigma2)/sqrt(2)*randn(M,T);
Y = Phi * X + E;

% uniform linear array (ULA), with the origin at the middle
A = zeros(M,N);
B = zeros(M,N);
for m = 1:M
    for n = 1:N
        temp = exp(1i * pi * (m-(M+1)/2) * cos(grid(n)/180*pi));
        A(m,n) = temp;
        B(m,n) = -1i * pi * (m-(M+1)/2) * sin(grid(n)/180*pi) * temp;
    end
end

% initialize parameters
if issvd
    [s,v,d] = svd(Y,'econ');
    Y = Y * d(:, 1:K);
end

params.Y = Y;
params.A = A;
params.B = B;
params.resolution = resolution/180*pi;

params.rho = 1e-2;
params.alpha = mean(abs(A'*Y), 2);
params.beta = zeros(N,1);
params.K = K;

params.maxiter = 2000;
params.tolerance = 1e-3;
% 
% 
params.sigma2 = mean(var(Y))/100;

% isKnownSigmaVar = true;
% params.knownsigma2 = sigma2;


tstart = tic;
res = OGSBI(params);
time = toc(tstart);

% line plot
xp_rec = grid + res.beta * 180 / pi;
if issvd
    x_rec = res.mu * d(:,1:size(res.mu,2))';
    xpower_rec = mean(abs(x_rec).^2,2) + real(diag(res.Sigma)) * K / T;
else
    xpower_rec = mean(abs(res.mu).^2,2) + real(diag(res.Sigma));
end
figure(1000),plot(theta, 10*log10(amp.^2), 'bo', xp_rec, 10*log10(xpower_rec), 'rx-');
axis([0,180,min([10*log10(amp.^2); 10*log10(xpower_rec)]),max([10*log10(amp.^2); 10*log10(xpower_rec)])+3]);
xlabel('DOA (degrees)', 'fontsize',12); ylabel('Power (dB)','fontsize',12);
legend('True DOAs','OGSBI spectral');
