【工程说明】基于 NBP 先验与支撑集限制一阶 off-grid 校正的 MMV-SBL DOA 估计
========================================================================

一、文件结构
--------------------------------------------------------------------------
main_demo_nbp_doa.m               : 主入口脚本
default_config_nbp_doa.m          : 参数配置文件
generate_mmv_doa_data.m           : 数据生成
run_nbp_sbl_doa.m                 : 统一运行入口
plot_nbp_doa_results.m            : 结果绘图

algorithms/nbp_sbl_on_grid.m      : on-grid NBP-SBL 主算法
algorithms/nbp_sbl_offgrid_refine.m : 支撑集限制一阶 off-grid 校正

utils/build_ula_dictionary.m      : ULA 导向矩阵
utils/build_ula_derivative_dictionary.m : ULA 导数字典
utils/pick_active_support.m       : 活动支撑提取
utils/find_local_peaks_simple.m   : 简易峰值搜索

二、使用方法
--------------------------------------------------------------------------
1) 打开 main_demo_nbp_doa.m
2) 在 default_config_nbp_doa.m 中修改参数：
   - 真实角度 cfg.signal.true_doa_deg
   - 快拍数 cfg.signal.snapshots
   - 信噪比 cfg.signal.SNR_dB
   - 阵元数 cfg.array.M
   - 栅格步长 cfg.grid.step_deg
   - NBP 参数 cfg.prior.a, cfg.prior.b
3) 直接运行 main_demo_nbp_doa.m

三、当前实现说明
--------------------------------------------------------------------------
1) 代码对应你论文中已经定型的算法：
   - 第一阶段：on-grid NBP-SBL
   - 第二阶段：支撑集限制的一阶 off-grid 校正

2) 当前活动支撑提取默认使用 top-k 峰值方式。
   因为仿真中一般已知源数 K，所以这个方法最稳、最容易复现。

3) 若你后续要做批量实验，建议：
   - 外层自己写 for snr_idx / for snap_idx / for trial
   - 每次 trial 调用 generate_mmv_doa_data + run_nbp_sbl_doa
   - 把输出保存到 Results 结构体数组中

四、你后续最可能改的参数
--------------------------------------------------------------------------
1) 若要测试 horseshoe 特例：
   cfg.prior.a = 0.5;
   cfg.prior.b = 0.5;

2) 若要测试更强零点压缩：
   减小 a

3) 若要测试更强大信号保幅：
   减小 b

4) 若要让 off-grid 校正更保守：
   减小 cfg.off_grid.step_limit_factor

5) 若要让峰值提取更稳：
   调整 cfg.support.peak_min_distance

五、说明
--------------------------------------------------------------------------
本工程优先保证：
1) 结构清晰
2) 与论文公式对应
3) 便于你后续改参数、加实验循环、扩展对比算法

若后续你还要：
- 批量仿真框架
- RMSE/SNR 曲线
- RMSE/快拍数 曲线
- 与 MUSIC / OGSBI / 其他 SBL 统一比较框架
可在此基础上继续扩展。
