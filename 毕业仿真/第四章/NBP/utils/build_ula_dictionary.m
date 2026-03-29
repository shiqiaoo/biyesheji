function A = build_ula_dictionary(theta_deg, d_over_lambda, M)
%BUILD_ULA_DICTIONARY 构造 ULA 导向矩阵
theta_deg = theta_deg(:).';
theta_rad = deg2rad(theta_deg);
m = (0:M-1).';
A = exp(1j * 2 * pi * d_over_lambda * m * sin(theta_rad));
A = A / sqrt(M);
end
