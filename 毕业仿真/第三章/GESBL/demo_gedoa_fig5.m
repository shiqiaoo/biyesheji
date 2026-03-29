clear; clc; close all;

% Paper-like setting (Section IV-A)
rng(0);
M = 10;
T = 50;
lambda = 1;
d = lambda / 2;
SNRdB = 10;
doaTrue = [-17.4, 12.7];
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
plot_grid_evolution(out.history);
title('GEDOA grid evolution');

figure;
Pn = 20 * log10(out.power / max(out.power));
plot(out.theta, Pn, 'o-');
xlabel('angle (degree)');
ylabel('mean power (dB)');
grid on; box on;
title('GEDOA spatial spectrum');
