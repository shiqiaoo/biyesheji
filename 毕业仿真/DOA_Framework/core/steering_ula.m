function A = steering_ula(theta_deg, M, d_over_lambda)
%--------------------------------------------------------------------------
% 函数功能：
%   生成 ULA 阵列导向矩阵。
%
% 输入：
%   theta_deg      : 角度向量（度）
%   M              : 阵元数
%   d_over_lambda  : 阵元间距 / 波长
%
% 输出：
%   A              : M x N 导向矩阵
%
% 导向矢量定义：
%   a_m(theta) = exp(-j*2*pi*(d/lambda)*(m-1)*sin(theta))
%--------------------------------------------------------------------------

theta_rad = theta_deg(:).' * pi / 180;
m = (0:M-1).';
A = exp(-1j * 2*pi * d_over_lambda * m * sin(theta_rad));

end
