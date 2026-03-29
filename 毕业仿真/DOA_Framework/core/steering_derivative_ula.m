function D = steering_derivative_ula(theta_deg, M, d_over_lambda)
%--------------------------------------------------------------------------
% 函数功能：
%   计算 ULA 导向矢量对角度（弧度）的一阶导数。
%
% 注意：
%   输出导数是对“弧度”求导，不是对“度”求导。
%   若后续要按度做偏移，需要再乘以 pi/180 或相应换算。
%--------------------------------------------------------------------------

theta_rad = theta_deg(:).' * pi / 180;
m = (0:M-1).';
A = steering_ula(theta_deg, M, d_over_lambda);
D = (-1j * 2*pi * d_over_lambda * m .* cos(theta_rad)) .* A;

end
