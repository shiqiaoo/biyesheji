function out = gedoa_doa(Y, d, lambda, opts)
%GEDOA_DOA Faithful reconstruction of the GEDOA algorithm in
%"Grid Evolution Method for DOA Estimation" (IEEE TSP, 2018).
%
% Input
%   Y      : M x T measurement matrix
%   d      : sensor spacing
%   lambda : wavelength
%   opts   : struct with optional fields
%       .rho                 (default 0.01)
%       .c                   (default 1e-4)
%       .d_hyper             (default 1e-4)
%       .alpha0              (default 1)
%       .tau                 (default 1e-4)
%       .maxIter             (default 500)
%       .initGrid            (default linspace(-90,90,M))
%       .minFissionInterval  (default 2 degrees)
%       .Nmax                (default 2*M)
%       .K                   (optional, number of DOAs to report)
%
% Output fields
%   out.theta       : final evolved nonuniform grid
%   out.power       : mean row power sqrt(sum_t |mu_i(t)|^2)
%   out.mu          : posterior mean of X on final grid
%   out.delta       : final delta
%   out.alpha0      : final noise precision
%   out.estDoA      : peak-picked DOA estimates (if opts.K provided)
%   out.history     : iteration history for grid evolution plotting
%
% Note on Nmax:
%   Section III-C4 of the paper suggests N(M) = 2*M - 2, but the simulation
%   narrative for M = 10 describes a final grid of about 20 points. To make
%   the code practical and consistent with the simulation plots, the default
%   here is Nmax = 2*M. If you want the stricter Section III-C4 setting,
%   set opts.Nmax = 2*M - 2 manually.

[M, T] = size(Y);
opts = apply_defaults(opts, M);

theta = opts.initGrid(:);
delta = ones(numel(theta), 1);
alpha0 = opts.alpha0;
prevDelta = [];

history.iter = [];
history.thetaBefore = {};
history.thetaAfterLearning = {};
history.thetaAfterFission = {};
history.power = {};
history.didFission = [];
history.inserted = {};

for it = 1:opts.maxIter
    thetaOld = theta;
    N = numel(thetaOld);

    A = steering_ula(thetaOld, M, d, lambda);
    Sigma = inv(alpha0 * (A' * A) + diag(1 ./ max(delta, eps)));
    mu = alpha0 * Sigma * (A' * Y);

    P = sqrt(sum(abs(mu).^2, 2));
    S = sum(abs(mu).^2, 2) + T * real(diag(Sigma));
    deltaLearn = (-T + sqrt(max(T^2 + 4 * opts.rho * S, 0))) ./ (2 * opts.rho);

    residual = Y - A * mu;
    alpha0Learn = (T * M + opts.c - 1) / ...
        (opts.d_hyper + norm(residual, 'fro')^2 + T * real(trace(A * Sigma * A')));

    thetaLearn = thetaOld;
    activeIdx = select_active_indices(P, min(M - 1, N));

    for kk = 1:numel(activeIdx)
        i = activeIdx(kk);
        phi_i = sum(abs(mu(i, :)).^2) + T * real(Sigma(i, i));
        psi_i = A(:, i);

        sumExcept = A * Sigma(:, i) - Sigma(i, i) * psi_i;
        YminusI = residual + psi_i * mu(i, :);
        secondTerm = YminusI * conj(mu(i, :)).';
        varphi = T * sumExcept - secondTerm;

        coeff = complex(zeros(M, 1));
        coeff(1) = M * (M - 1) / 2 * phi_i;
        for mm = 2:M
            coeff(mm) = (mm - 1) * varphi(mm);
        end

        if norm(coeff) <= eps
            continue;
        end

        z = roots(coeff.');
        if isempty(z)
            continue;
        end

        [lb, ub] = grid_interval(thetaOld, i);
        bestScore = inf;
        bestTheta = thetaOld(i);

        for rr = 1:numel(z)
            sinArg = -(lambda / (2 * pi * d)) * angle(z(rr));
            sinArg = min(max(sinArg, -1), 1);
            cand = asind(sinArg);
            if cand >= lb && cand <= ub
                score = abs(abs(z(rr)) - 1);
                if score < bestScore
                    bestScore = score;
                    bestTheta = cand;
                end
            end
        end

        thetaLearn(i) = bestTheta;
    end

    [thetaNext, deltaNext, didFission, inserted] = ...
        fission_update(thetaOld, thetaLearn, deltaLearn, P, M, ...
                       opts.minFissionInterval, opts.Nmax);

    history.iter(end + 1, 1) = it;
    history.thetaBefore{end + 1, 1} = thetaOld;
    history.thetaAfterLearning{end + 1, 1} = thetaLearn;
    history.thetaAfterFission{end + 1, 1} = thetaNext;
    history.power{end + 1, 1} = P;
    history.didFission(end + 1, 1) = didFission;
    history.inserted{end + 1, 1} = inserted;

    if didFission
        theta = thetaNext;
        delta = deltaNext;
        alpha0 = alpha0Learn;
        prevDelta = [];
        continue;
    end

    theta = thetaLearn;
    delta = deltaLearn;
    alpha0 = alpha0Learn;

    if ~isempty(prevDelta) && numel(prevDelta) == numel(delta)
        rel = norm(delta - prevDelta)^2 / (norm(prevDelta)^2 + eps);
        if rel < opts.tau
            break;
        end
    end
    prevDelta = delta;
end

A = steering_ula(theta, M, d, lambda);
Sigma = inv(alpha0 * (A' * A) + diag(1 ./ max(delta, eps)));
mu = alpha0 * Sigma * (A' * Y);
P = sqrt(sum(abs(mu).^2, 2));

out.theta = theta;
out.power = P;
out.mu = mu;
out.delta = delta;
out.alpha0 = alpha0;
out.history = history;
out.options = opts;
if ~isempty(opts.K)
    out.estDoA = select_doa_from_spectrum(theta, P, opts.K);
else
    out.estDoA = [];
end
end

function opts = apply_defaults(opts, M)
if nargin < 1 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'rho') || isempty(opts.rho)
    opts.rho = 0.01;
end
if ~isfield(opts, 'c') || isempty(opts.c)
    opts.c = 1e-4;
end
if ~isfield(opts, 'd_hyper') || isempty(opts.d_hyper)
    opts.d_hyper = 1e-4;
end
if ~isfield(opts, 'alpha0') || isempty(opts.alpha0)
    opts.alpha0 = 1;
end
if ~isfield(opts, 'tau') || isempty(opts.tau)
    opts.tau = 1e-4;
end
if ~isfield(opts, 'maxIter') || isempty(opts.maxIter)
    opts.maxIter = 500;
end
if ~isfield(opts, 'initGrid') || isempty(opts.initGrid)
    opts.initGrid = linspace(-90, 90, M);
end
if ~isfield(opts, 'minFissionInterval') || isempty(opts.minFissionInterval)
    opts.minFissionInterval = 2;
end
if ~isfield(opts, 'Nmax') || isempty(opts.Nmax)
    opts.Nmax = 2 * M;
end
if ~isfield(opts, 'K')
    opts.K = [];
end
end

function A = steering_ula(thetaDeg, M, d, lambda)
thetaRad = deg2rad(thetaDeg(:).');
m = (0:M-1).';
A = exp(-1j * 2 * pi * d / lambda * m * sin(thetaRad));
end

function idx = select_active_indices(P, K)
[~, order] = sort(P(:), 'descend');
idx = sort(order(1:K));
end

function [lb, ub] = grid_interval(theta, i)
N = numel(theta);
if N == 1
    lb = -90;
    ub = 90;
    return;
end
if i == 1
    lb = theta(1);
    ub = theta(1) + 0.5 * (theta(2) - theta(1));
elseif i == N
    lb = theta(N) - 0.5 * (theta(N) - theta(N-1));
    ub = theta(N);
else
    lb = theta(i) - 0.5 * (theta(i) - theta(i-1));
    ub = theta(i) + 0.5 * (theta(i+1) - theta(i));
end
end

function mask = local_max_mask(P)
N = numel(P);
mask = false(N, 1);
if N == 1
    mask(1) = true;
    return;
end
mask(1) = P(1) >= P(2);
mask(N) = P(N) >= P(N-1);
for i = 2:N-1
    mask(i) = (P(i) >= P(i-1)) && (P(i) >= P(i+1));
end
end

function [thetaNew, deltaNew, didFission, inserted] = ...
    fission_update(thetaOld, thetaLearn, deltaLearn, P, M, minFissionInterval, Nmax)

N = numel(thetaOld);
inserted = [];
if N >= Nmax
    thetaNew = thetaLearn;
    deltaNew = deltaLearn;
    didFission = false;
    return;
end

kCand = min(M - 1, N);
[~, order] = sort(P(:), 'descend');
topIdx = order(1:kCand);
localIdx = find(local_max_mask(P));
candIdx = intersect(topIdx, localIdx);
candIdx = sort(candIdx(:));

r = diff(thetaOld);
proposals = struct('index', {}, 'side', {}, 'pos', {});

for ii = 1:numel(candIdx)
    i = candIdx(ii);
    if N + numel(proposals) >= Nmax
        break;
    end

    if thetaLearn(i) < thetaOld(i)
        if i == 1
            continue;
        end
        if r(i - 1) <= minFissionInterval
            continue;
        end
        pos = thetaOld(i) - 0.5 * r(i - 1);
        side = 'L';
    else
        if i == N
            continue;
        end
        if r(i) <= minFissionInterval
            continue;
        end
        pos = thetaOld(i) + 0.5 * r(i);
        side = 'R';
    end

    duplicate = false;
    for jj = 1:numel(proposals)
        if abs(proposals(jj).pos - pos) < 1e-12
            duplicate = true;
            break;
        end
    end
    if duplicate
        continue;
    end

    proposals(end + 1).index = i;
    proposals(end).side = side;
    proposals(end).pos = pos;
end

if isempty(proposals)
    thetaNew = thetaLearn;
    deltaNew = deltaLearn;
    didFission = false;
    return;
end

leftCell = cell(N, 1);
rightCell = cell(N, 1);
for kk = 1:numel(proposals)
    i = proposals(kk).index;
    if proposals(kk).side == 'L'
        leftCell{i}(end + 1) = proposals(kk).pos;
    else
        rightCell{i}(end + 1) = proposals(kk).pos;
    end
end

thetaBuild = [];
deltaBuild = [];
for i = 1:N
    if ~isempty(leftCell{i})
        leftPos = sort(leftCell{i});
        for kk = 1:numel(leftPos)
            thetaBuild = [thetaBuild; leftPos(kk)]; %#ok<AGROW>
            deltaBuild = [deltaBuild; 0.5 * deltaLearn(i)]; %#ok<AGROW>
        end
        thetaBuild = [thetaBuild; thetaLearn(i)]; %#ok<AGROW>
        deltaBuild = [deltaBuild; 0.5 * deltaLearn(i)]; %#ok<AGROW>
    elseif ~isempty(rightCell{i})
        rightPos = sort(rightCell{i});
        thetaBuild = [thetaBuild; thetaLearn(i)]; %#ok<AGROW>
        deltaBuild = [deltaBuild; 0.5 * deltaLearn(i)]; %#ok<AGROW>
        for kk = 1:numel(rightPos)
            thetaBuild = [thetaBuild; rightPos(kk)]; %#ok<AGROW>
            deltaBuild = [deltaBuild; 0.5 * deltaLearn(i)]; %#ok<AGROW>
        end
    else
        thetaBuild = [thetaBuild; thetaLearn(i)]; %#ok<AGROW>
        deltaBuild = [deltaBuild; deltaLearn(i)]; %#ok<AGROW>
    end
end

[thetaNew, sortIdx] = sort(thetaBuild, 'ascend');
deltaNew = deltaBuild(sortIdx);
didFission = true;
inserted = proposals;
end

function doa = select_doa_from_spectrum(theta, P, K)
mask = local_max_mask(P);
idx = find(mask);
if isempty(idx)
    [~, order] = sort(P(:), 'descend');
    idx = order(1:min(K, numel(order)));
else
    [~, order] = sort(P(idx), 'descend');
    idx = idx(order);
end
idx = idx(1:min(K, numel(idx)));
doa = sort(theta(idx));
end
