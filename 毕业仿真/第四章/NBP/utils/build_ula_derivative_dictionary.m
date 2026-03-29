function B = build_ula_derivative_dictionary(theta_deg, d_over_lambda, M)
%BUILD_ULA_DERIVATIVE_DICTIONARY 构造 ULA 导向向量关于角度（度）的导数字典
theta_deg = theta_deg(:).';
theta_rad = deg2rad(theta_deg);
m = (0:M-1).';
A = exp(1j * 2 * pi * d_over_lambda * m * sin(theta_rad)) / sqrt(M);
B = 1j * 2 * pi * d_over_lambda * (m * cos(theta_rad)) .* A * (pi / 180);
end
