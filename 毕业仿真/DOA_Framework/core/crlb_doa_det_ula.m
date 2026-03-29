function [CRB_rad, CRB_deg, rmse_lb_deg] = crlb_doa_det_ula(theta_deg, M, d_over_lambda, T, sigma2, Rs)
%--------------------------------------------------------------------------
% 函数功能：
%   计算 ULA 多源 deterministic conditional CRLB。
%
% 输入：
%   theta_deg      : 真值DOA（度）
%   M              : 阵元数
%   d_over_lambda  : 阵元间距/波长
%   T              : 快拍数
%   sigma2         : 噪声方差
%   Rs             : 信源协方差矩阵（K x K）
%
% 输出：
%   CRB_rad        : 角度估计协方差下界（弧度^2）
%   CRB_deg        : 角度估计协方差下界（度^2）
%   rmse_lb_deg    : 多源平均RMSE下界（度）
%
% 常用公式：
%   CRB_theta = [ (2T/sigma^2) * Re{ (D^H P_A^perp D) .* Rs^T } ]^{-1}
%--------------------------------------------------------------------------

theta_rad = theta_deg(:) * pi/180;
K = numel(theta_rad);
m = (0:M-1).';

A = zeros(M, K);
D = zeros(M, K);

for k = 1:K
    a = exp(-1j * 2*pi * d_over_lambda * m * sin(theta_rad(k)));
    da = (-1j * 2*pi * d_over_lambda * m * cos(theta_rad(k))) .* a;
    A(:,k) = a;
    D(:,k) = da;
end

Pperp = eye(M) - A / (A' * A) * A';

FIM = (2*T/sigma2) * real( (D' * Pperp * D) .* (Rs.') );

% 为避免数值病态，这里做轻微正则
FIM = (FIM + FIM') / 2;
FIM = FIM + 1e-10 * eye(K);

CRB_rad = inv(FIM);
CRB_deg = CRB_rad * (180/pi)^2;
rmse_lb_deg = sqrt(trace(CRB_deg) / K);

end
