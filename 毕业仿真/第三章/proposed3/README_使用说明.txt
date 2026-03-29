基于自适应网格演化策略的稀疏贝叶斯 DOA 估计（CB + Gamma超先验）MATLAB代码包
======================================================================

一、代码结构
----------------------------------------------------------------------
run_demo_main.m                主脚本：单次演示
run_sweep_snr.m                扫描 SNR 的示例脚本
run_sweep_snapshots.m          扫描快拍数的示例脚本
default_config.m               参数配置函数
generate_snapshots.m           阵列数据生成
alg_ags_cb_sbl_doa.m           论文算法主体
build_spectrum_from_gamma.m    由 gamma 生成空间谱
estimate_doas_from_gamma.m     从 gamma 中提取 DOA
steering_ula.m                 ULA 导向矢量
normalize_columns.m            列归一化
plot_single_result.m           单次结果绘图
compute_rmse_deg.m             RMSE 计算
save_result_struct.m           结果打包保存

二、算法对应关系
----------------------------------------------------------------------
本代码对应“基于自适应网格演化策略的稀疏贝叶斯 DOA 估计”这一章，核心思想为：

1. 在固定字典下，使用层次 SBL 建模：
   - p(Y|W,beta) 为复高斯似然
   - p(W|gamma) 为复高斯条件先验
   - p(gamma_n) 与 p(beta) 采用 Gamma 超先验

2. 内层迭代使用 CB（convex-bounding）思想更新 gamma 与 beta：
   - 先算后验协方差 Sigma
   - 再算后验均值 Mpost
   - 用 z_n = a_n^H C^{-1} a_n 构造 gamma 的更新
   - 再用残差与 trace 项更新 beta

3. 外层执行自适应网格演化：
   - Growth：在活跃原子附近生成候选网格
   - Merge：合并距离过近的冗余原子
   - Prune：删除低证据原子

三、如何运行
----------------------------------------------------------------------
1. 先运行：
   run_demo_main

2. 若要做 SNR 扫描：
   run_sweep_snr

3. 若要做快拍数扫描：
   run_sweep_snapshots

四、最常改动的参数（在 default_config.m 中）
----------------------------------------------------------------------
cfg.array.M                    阵元数
cfg.source.true_doas_deg       真实 DOA
cfg.source.K                   信源数
cfg.signal.snapshots           快拍数
cfg.signal.snr_db              信噪比
cfg.grid.init_min_deg          初始网格最小角
cfg.grid.init_max_deg          初始网格最大角
cfg.grid.init_step_deg         初始网格步长
cfg.hyper.a, cfg.hyper.b       gamma 的 Gamma 先验参数
cfg.hyper.c, cfg.hyper.d       beta 的 Gamma 先验参数
cfg.outer.max_iters            外层最大迭代次数
cfg.inner.max_iters            内层最大迭代次数

五、说明
----------------------------------------------------------------------
1. 为了保证代码结构清晰，本包强调“参数集中配置 + 算法单独封装 + 结果统一保存”。
2. 当前版本优先服务于论文复现和参数对比，不追求极端优化。
3. 若后续你要加入对比算法（如 MUSIC / OGSBL / off-grid SBL 等），建议沿用同样框架：
   - 单独一个 alg_xxx.m
   - 主脚本统一收结果
   - 图与 RMSE 函数共用
