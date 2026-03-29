function refineOut = offgrid_refine_from_dictionary(Y, theta0_deg, Xrows, M, d_over_lambda, deltaMaxDeg)
%--------------------------------------------------------------------------
% 函数功能：
%   对固定网格估计出的峰值方向做一阶导数型局部细化。
%
% 说明：
%   这不是严格的完整论文版 OGSBI / off-grid SBL 更新式，而是一个统一的
%   工程近似接口：
%     - 已知某个候选网格点 theta0；
%     - 已知其对应稀疏系数行向量 x；
%     - 利用导向矢量一阶导数估计一个小偏移 delta；
%     - 输出 refined angle = theta0 + delta。
%
% 输入：
%   Y            : M x T 观测矩阵
%   theta0_deg   : 初始网格角度（1 x K）
%   Xrows        : K x T，每个候选峰值对应的一行系数
%   M            : 阵元数
%   d_over_lambda: 阵元间距/波长
%   deltaMaxDeg  : 限制单次细化的最大角度（度）
%--------------------------------------------------------------------------

theta0_deg = theta0_deg(:).';
K = numel(theta0_deg);

delta_deg = zeros(1, K);
theta_refined_deg = theta0_deg;

for k = 1:K
    theta = theta0_deg(k);
    xk = Xrows(k, :);

    a = steering_ula(theta, M, d_over_lambda);
    da_drad = steering_derivative_ula(theta, M, d_over_lambda);

    % 当前方向对应的 rank-1 拟合
    Yk = a * xk;

    % 利用一阶模型 Y ≈ a*x + delta*(da*x)
    B = da_drad * xk;          % M x T
    R = Y - Yk;

    denom = norm(B, 'fro')^2 + 1e-12;
    delta_rad = real(sum(conj(B(:)) .* R(:)) / denom);

    delta_deg(k) = max(min(delta_rad * 180/pi, deltaMaxDeg), -deltaMaxDeg);
    theta_refined_deg(k) = theta + delta_deg(k);
end

refineOut = struct();
refineOut.delta_deg = delta_deg;
refineOut.theta_refined_deg = theta_refined_deg;

end
