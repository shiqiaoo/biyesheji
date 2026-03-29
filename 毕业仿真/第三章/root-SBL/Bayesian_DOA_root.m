function [Pm,search_area]=Bayesian_DOA_root(Y,search_area,etc)
% 该函数使用 Root Sparse Bayesian Learning (Root SBL) 方法进行 DOA 估计
% 输入:
%   Y - 传感器阵列接收到的信号数据 (M×T 矩阵)
%   search_area - 初始搜索 DOA 角度（粗栅格）
%   etc - 选择的 DOA 数量
% 输出:
%   Pm - 方向角对应的功率谱
%   search_area - 迭代优化后的 DOA 角度

% 获取阵列传感器的数量 M 和时间快照数 T
[M,T]=size(Y);
% 搜索栅格的数量，即 DOA 候选角度数
K_hat=length(search_area);

% 计算搜索栅格间隔（步长）
reslu=search_area(2)-search_area(1);
% 计算搜索栅格的左、中、右边界
search_mid_left=search_area-reslu/2;
search_mid_right=search_area+reslu/2;

% 计算每个 DOA 角度对应的弧度值
a_search=search_area*pi/180;
% 计算阵列流形矩阵 A_theta
A_theta=exp(-1i*pi*(0:M-1)'*sin(a_search));
% 设定 SBL 先验分布的超参数
a=0.0001; b=0.0001; d=0.01;
% 设定最大迭代次数
maxiter=500;
% 设定收敛阈值
tol=1e-4;

% 初始化噪声精度参数 beta
beta=1;
% 初始化稀疏信号的方差参数 delta
delta=ones(K_hat,1);

% 迭代优化 DOA 估计
converged = false;
iter = 0;

while ~converged
   iter = iter + 1;
   delta_last = delta;
   
   % 计算 SBL 的均值 mu 和协方差矩阵 Sigma、计算后验分布
   Phi=A_theta; % 观测矩阵
   V_temp= 1/beta*eye(M) +  Phi *diag(delta) * Phi'; % 计算观测噪声影响
   Vinv=inv(V_temp); % 计算协方差矩阵的逆
   Sigma = diag(delta) - diag(delta) * Phi' * Vinv * Phi * diag(delta); % 计算后验协方差（11）
   mu = beta * Sigma * Phi' * Y; % 计算均值 mu（10）
   % 计算 gamma1 参数
   gamma1 = 1 - real(diag(Sigma)) ./ (delta); 

   % 更新稀疏先验参数 delta（14）
   temp=sum(mu.*conj(mu), 2) + T*real(diag(Sigma));     
   delta= ( -T+ sqrt(  T^2 + 4*d* real(temp) ) ) / (  2*d   );  
     
   % 更新噪声精度 beta（15）
   resid=Y-Phi*mu; % 计算残差
   beta=( T*M + (a-1))/( b +  norm(resid, 'fro')^2  +  T / beta * sum(gamma1) );

   % 判断是否收敛
   erro=norm(delta - delta_last)/norm(delta_last);
   if erro < tol || iter >= maxiter
       converged = true;
   end
   % 多项式求根优化 DOA
   f=sqrt(sum(mu.*conj(mu),2));
   [~,sort_ind]=sort(f);
   index_amp=sort_ind(end:-1:end-etc+1);

   for j=1:length(index_amp)
       ii=index_amp(j);
       mut=mu(ii,:);
       Sigmat=Sigma(:,ii);
       phi=mut*mut' +  T* Sigmat(ii);
       tempind=[1:K_hat]; tempind(ii)=[];
       Yti=Y- Phi(:, tempind)*mu(tempind,:);
       varphi=  T* Phi(:,tempind)*  (Sigmat(tempind))  -Yti*(mut');
       
       z1=[1:M-1]';
       c=zeros(M,1);
       c(1)=M*(M-1)/2*phi;
       c(2:end)=z1.*varphi(2:end);

       % 求解多项式根
       ro=roots(c);%公式（19）
       abs_root=abs(ro);
       [~,indmin]=min(abs(abs_root-1));
       angle_cand=  asin(-angle(ro(indmin))/pi)   /pi*180;%公式20      

       if angle_cand<=search_mid_right(ii) && angle_cand>=search_mid_left(ii)
           search_area(ii)=angle_cand;
           A_theta(:,ii)= exp(-1i*pi*(0:M-1)'*sin(angle_cand*pi/180));               
       end
   end    
end

% 计算 DOA 角度的平均功率谱
Pm=mean(mu.*conj(mu),2);



