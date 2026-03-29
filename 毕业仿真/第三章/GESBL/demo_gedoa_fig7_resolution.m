clear; clc; close all;

% Paper-like resolution example (Section IV-B)
% The RNG seed is fixed so the reproduction is stable.
rng(27);
M = 10;
T = 50;
lambda = 1;
d = lambda / 2;
SNRdB = 10;
doaTrue = [-12, -10];
K = numel(doaTrue);

Y = generate_snapshots(doaTrue, M, T, SNRdB, d, lambda);

opts = struct();
opts.rho = 0.01;
opts.c = 1e-4;
opts.d_hyper = 1e-4;
opts.alpha0 = 1;
opts.tau = 1e-4;
opts.maxIter = 500;
opts.initGrid = linspace(-90, 90, M);
opts.minFissionInterval = 2;
opts.Nmax = 2 * M;
opts.K = K;

out = gedoa_doa(Y, d, lambda, opts);

fprintf('True DOAs      : %s\n', mat2str(doaTrue, 4));
fprintf('Estimated DOAs : %s\n', mat2str(out.estDoA(:).', 4));
fprintf('Final grid size: %d\n', numel(out.theta));

figure;
Pn = out.power / max(out.power);
plot(out.theta, Pn, 'rs-');
xlabel('angle (degree)');
ylabel('mean power (normalized)');
grid on; box on;
title('GEDOA resolution example');
