function [theta_match, match_idx, miss_num, false_num] = match_doa_estimates(theta_hat_deg, theta_true_deg)
%--------------------------------------------------------------------------
% 函数功能：
%   将估计DOA与真值DOA做一一匹配。
%
% 说明：
%   多源DOA估计不能直接做 theta_hat - theta_true，因为估计输出的顺序
%   可能与真值顺序不同。这里采用“穷举排列 + 最小平方误差”的方式匹配。
%
% 输入：
%   theta_hat_deg   : 估计角度，长度 Khat
%   theta_true_deg  : 真值角度，长度 K
%
% 输出：
%   theta_match     : 与真值顺序对应的估计角度，长度 K；若缺失则 NaN
%   match_idx       : 真值第k个源匹配到了 theta_hat 中的哪个索引；无匹配则 NaN
%   miss_num        : 漏检数
%   false_num       : 虚警数
%--------------------------------------------------------------------------

theta_true_deg = theta_true_deg(:).';
theta_hat_deg = theta_hat_deg(:).';

K = numel(theta_true_deg);
Khat = numel(theta_hat_deg);

theta_match = nan(1, K);
match_idx = nan(1, K);

if Khat == 0
    miss_num = K;
    false_num = 0;
    return;
end

nPair = min(K, Khat);

% 穷举估计集合中取 nPair 个，再对其做排列
hatSelList = nchoosek(1:Khat, nPair);

bestCost = inf;
bestPermHat = [];
bestPermTrue = [];

for i = 1:size(hatSelList,1)
    curHatSel = hatSelList(i,:);
    permsHat = perms(curHatSel);

    trueSel = 1:nPair;
    permsTrue = perms(trueSel);

    for p1 = 1:size(permsHat,1)
        for p2 = 1:size(permsTrue,1)
            hidx = permsHat(p1,:);
            tidx = permsTrue(p2,:);

            cost = sum((theta_hat_deg(hidx) - theta_true_deg(tidx)).^2);
            if cost < bestCost
                bestCost = cost;
                bestPermHat = hidx;
                bestPermTrue = tidx;
            end
        end
    end
end

if ~isempty(bestPermHat)
    theta_match(bestPermTrue) = theta_hat_deg(bestPermHat);
    match_idx(bestPermTrue) = bestPermHat;
end

miss_num = max(K - Khat, 0);
false_num = max(Khat - K, 0);

end
