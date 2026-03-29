function A = steering_ula(doas_deg, M, d_lambda)
%STEERING_ULA ULA 导向矢量
% 输入 doas_deg 可以是标量也可以是行/列向量
theta = doas_deg(:).';
m = (0:M-1).';
A = exp(-1i * 2*pi * d_lambda * m * sind(theta));
end
