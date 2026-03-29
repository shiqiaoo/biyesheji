function Y = generate_snapshots(doaTrue, M, T, SNRdB, d, lambda)
%GENERATE_SNAPSHOTS Generate synthetic narrowband far-field data for a ULA.
%
% Each source signal is circularly symmetric complex Gaussian with unit
% variance. Noise power is chosen to match the requested array-domain SNR.

K = numel(doaTrue);
Atrue = steering_ula_local(doaTrue, M, d, lambda);
S = (randn(K, T) + 1j * randn(K, T)) / sqrt(2);
Yclean = Atrue * S;

signalPower = mean(abs(Yclean(:)).^2);
noisePower = signalPower / (10^(SNRdB / 10));
E = sqrt(noisePower / 2) * (randn(M, T) + 1j * randn(M, T));
Y = Yclean + E;
end

function A = steering_ula_local(thetaDeg, M, d, lambda)
thetaRad = deg2rad(thetaDeg(:).');
m = (0:M-1).';
A = exp(-1j * 2 * pi * d / lambda * m * sin(thetaRad));
end
