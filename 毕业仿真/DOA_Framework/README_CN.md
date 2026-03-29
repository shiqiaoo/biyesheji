# DOA 七算法统一仿真框架（MATLAB）

## 1. 工程目标

本工程服务于多源 DOA 估计仿真，目标是：

1. 用统一接口驱动不同算法，便于横向比较；
2. 通过统一配置 `cfg` 控制 SNR、快拍数、阵元数、源间隔等变量变化；
3. 在 Monte Carlo 仿真中保存足够完整的原始结果，后续可以直接复现画图、分析异常点，而不必重新跑所有实验；
4. 统一支持以下七类算法的对比：
   - OGSBI
   - GESBL
   - MUSIC
   - L1-SVD
   - off-grid SBL
   - RVM-DOA
   - root-SBL
5. 同时提供 CRLB 曲线用于作为理论下界参考。

---

## 2. 使用前的重要说明

### 2.1 关于“能跑”和“论文级复现”的区别

本工程的定位是：

- **提供一个完整、统一、可直接运行的仿真骨架；**
- **MUSIC 与一个不依赖外部优化工具箱的 L1-SVD 风格实现为完整可跑版；**
- **SBL / RVM 家族提供的是统一工程接口下的“可运行近似实现 + 详细中文注释 + 可替换骨架”**。

原因是：
- 你列出的 OGSBI、GESBL、off-grid SBL、RVM-DOA、root-SBL 在不同论文中公式细节差异较大；
- 不同作者对超参数更新、网格修正、停止准则、噪声方差估计、峰值提取方式都有不同版本；
- 若强行给出“看起来像论文但未经你目标文献逐式对应”的代码，反而容易误导你。

因此，本工程采用的策略是：

- 先搭建**统一可跑框架**；
- 在 `algorithms/` 下给出七个算法的独立 wrapper；
- 对 SBL / RVM 变体给出**足够清晰的近似工程实现**，同时在代码中明确标出哪些位置适合你以后替换成你自己的论文版主体；
- 这样你可以先用这套框架跑 RMSE / 运行时间 / 成功率 / CRLB 图，再逐步把你已经整理好的算法主程序替换进去。

---

## 3. 七个算法的主要原理（写代码前先看这一节）

---

### 3.1 MUSIC

**核心思想：**  
利用样本协方差矩阵的特征分解，把观测空间分成“信号子空间”和“噪声子空间”。当导向矢量与噪声子空间正交时，对应角度就是 DOA。

**关键步骤：**
1. 由快拍数据构造样本协方差矩阵 \( \mathbf{R}_{xx} = \frac{1}{T}\mathbf{Y}\mathbf{Y}^H \)；
2. 做特征分解，提取噪声子空间 \( \mathbf{E}_n \)；
3. 构造 MUSIC 伪谱
   \[
   P_{\text{MUSIC}}(\theta) = \frac{1}{\mathbf{a}^H(\theta)\mathbf{E}_n\mathbf{E}_n^H\mathbf{a}(\theta)}
   \]
4. 在角度网格上找峰值，得到 DOA 估计。

**优点：**
- 原理清晰；
- 在中高 SNR、快拍数足够、源不强相关时性能较好；
- 适合作为子空间基准算法。

**缺点：**
- 强依赖样本协方差质量；
- 对低快拍、低 SNR、相干源、栅格外误差较敏感；
- 一般还需要已知或预设源数 \(K\)。

---

### 3.2 L1-SVD

**核心思想：**  
把多快拍问题写成稀疏重构模型，在离散角度网格上假设只有少数方向存在信源；再利用多测量向量（MMV）模型和行稀疏约束恢复支撑集。  
SVD 常用于对观测数据做降维，减少运算量并增强稳健性。

**常见目标函数：**
\[
\min_{\mathbf{X}} \frac{1}{2}\|\mathbf{Y}-\mathbf{A}\mathbf{X}\|_F^2 + \lambda \sum_i \|\mathbf{x}_{i,:}\|_2
\]

这里 \(\mathbf{X}\) 的非零行对应信源方向。

**本工程实现：**
- 先对 \(\mathbf{Y}\) 做经济型 SVD；
- 取前 \(K\) 个主子空间分量形成压缩观测；
- 用不依赖 CVX 的 FISTA 近端迭代求解 \( \ell_{2,1} \) 型 MMV 稀疏重构；
- 由行范数谱找峰值得到 DOA。

**优点：**
- 多快拍利用充分；
- 工程上比较容易实现；
- 与稀疏框架兼容性高。

**缺点：**
- 依赖网格；
- 正则化参数选择敏感；
- 当真值偏离网格时存在栅格失配。

---

### 3.3 OGSBI（Off-Grid Sparse Bayesian Inference）

**核心思想：**  
传统稀疏重构假设真实 DOA 恰好落在网格点上，但实际往往不成立。  
OGSBI 引入“网格偏移量”来修正每个网格点附近的失配，把导向矢量对角度的一阶泰勒展开纳入模型。

设网格点为 \(\bar{\theta}_n\)，真实角度为 \(\theta_n = \bar{\theta}_n + \delta_n\)，则
\[
\mathbf{a}(\theta_n) \approx \mathbf{a}(\bar{\theta}_n) + \delta_n \mathbf{a}'(\bar{\theta}_n)
\]

再把偏移量和稀疏系数一起在贝叶斯框架下更新。

**本工程实现：**
- 先进行固定网格 SBL；
- 再对选中峰值做一阶导数修正；
- 作为一个**工程近似版 OGSBI wrapper**，便于你后续替换成完整论文版本。

**适合你后续替换的位置：**
- `algorithms/wrap_ogsbi.m`
- `algorithms/private/offgrid_refine_from_dictionary.m`

---

### 3.4 GESBL

**核心思想：**  
GESBL 可以理解为在 SBL 框架上引入更一般的层次先验、EM / 广义 EM 更新、或组结构约束，以增强稀疏性表达、鲁棒性和栅格适应能力。

其本质通常仍然是：
1. 给每个稀疏系数赋予高斯先验；
2. 给超参数赋予 Gamma / 广义稀疏先验；
3. 通过 EM / Type-II ML / 广义 EM 迭代更新后验均值、后验协方差、稀疏超参数和噪声参数。

**本工程实现：**
- 使用带阻尼的 MMV-SBL 更新；
- 通过更稳健的超参数演化和谱平滑体现“GE”风格；
- 保留 `gamma / beta / mu_x / iter_hist` 等关键变量。

它是一个**适合作为统一实验接口的 GESBL 风格实现**，不是某一篇固定论文逐字复刻版。

---

### 3.5 off-grid SBL

**核心思想：**  
与 OGSBI 类似，都是为了解决网格失配问题。  
不同文献的 off-grid SBL 在参数化方式上略有差异，但共通点是：
- 在固定字典基础上引入角度偏移；
- 通过后验均值与超参数联合更新 DOA；
- 通常最终得到“网格点 + 偏移量”的估计。

**本工程实现：**
- 先运行固定网格 SBL；
- 再对峰值位置做局部导数 / 抛物线联合细化；
- 输出 `delta`、`grid_refined` 等变量，便于你之后替换为完整 off-grid SBL。

---

### 3.6 RVM-DOA

**核心思想：**  
RVM（Relevance Vector Machine）与 SBL 的联系非常紧密，本质上也是对系数施加稀疏先验并更新精度超参数。  
在 DOA 场景中，RVM-DOA 可理解为：
- 在字典列（各个角度网格）上选择“相关向量”；
- 被保留下来的基向量对应可能的 DOA；
- 通过证据最大化得到稀疏解。

**本工程实现：**
- 采用与 SBL 同源的 MMV-RVM 更新；
- 单独保存 `alpha`、`beta`、`active_set` 等，更贴近 RVM 记号习惯；
- 作为后续替换你自己论文版 RVM-DOA 的骨架。

---

### 3.7 root-SBL

**核心思想：**  
这类方法通常试图结合：
- SBL 对稀疏支撑的估计能力；
- root 型方法对角度精细定位的能力。

一些文献中会通过多项式根、Toeplitz 结构或谱峰精修来实现更高精度估计。

**本工程实现：**
- 先用 SBL 得到稀疏谱支撑；
- 再做局部根/曲线细化近似；
- 保存 `root_candidates`、`root_selected`、`theta_root_deg` 等字段；
- 这是一个**工程化 root-SBL 风格近似版**，便于以后更换为你目标论文的严格版本。

---

## 4. 工程目录说明

```text
DOA_SevenAlgo_Framework/
│
├─ README_CN.md
├─ main_demo.m
│
├─ config/
│   └─ default_config.m
│
├─ core/
│   ├─ run_experiment.m
│   ├─ apply_sweep_value.m
│   ├─ generate_doa_data.m
│   ├─ steering_ula.m
│   ├─ steering_derivative_ula.m
│   ├─ build_grid.m
│   ├─ evaluate_doa.m
│   ├─ match_doa_estimates.m
│   ├─ select_topk_from_spectrum.m
│   ├─ crlb_doa_det_ula.m
│   ├─ save_trial_result.m
│   ├─ plot_rmse_curves.m
│   ├─ plot_runtime_curves.m
│   └─ plot_single_trial_spectrum.m
│
└─ algorithms/
    ├─ wrap_music.m
    ├─ wrap_l1svd.m
    ├─ wrap_ogsbi.m
    ├─ wrap_gesbl.m
    ├─ wrap_offgrid_sbl.m
    ├─ wrap_rvm_doa.m
    ├─ wrap_root_sbl.m
    └─ private/
        ├─ sbl_mmv_core.m
        ├─ group_lasso_mmv_fista.m
        └─ offgrid_refine_from_dictionary.m
```

---

## 5. 结果保存策略

每次 Monte Carlo 都保存：

- 当前场景参数：
  - SNR
  - 快拍数
  - 阵元数
  - 真实 DOA
  - seed
- 原始数据：
  - `Y`
  - `Rxx`
- 每个算法的输出：
  - `theta_hat_deg_raw`
  - `theta_hat_deg_match`
  - `rmse_trial_deg`
  - `runtime_sec`
  - `success`
  - `converged`
  - `iter_num`
- 每个算法的附加信息：
  - MUSIC：特征值、噪声子空间、伪谱
  - L1-SVD：稀疏行范数谱、重构系数
  - SBL / RVM / off-grid：`gamma/alpha/beta/delta/mu_x/iter_hist/grid_refined`

---

## 6. 如何运行

### 第一步：进入工程根目录
把整个工程文件夹加入 MATLAB 路径，或者在 MATLAB 中 `cd` 到工程根目录。

### 第二步：运行主脚本
```matlab
main_demo
```

### 第三步：查看输出
运行后会自动：
- 执行 Monte Carlo 仿真；
- 生成 `results/` 目录下的 `.mat` 结果文件；
- 绘制 RMSE / 运行时间 / CRLB 图。

---

## 7. 你后续最推荐做的两件事

### 7.1 先用这套框架跑通所有流程
也就是先确认：
- 扫描变量接口正确；
- 结果保存完整；
- 画图函数正常；
- 你的多源匹配与 RMSE 定义一致。

### 7.2 再逐个替换你整理好的论文算法主体
替换入口就是：
- `wrap_ogsbi.m`
- `wrap_gesbl.m`
- `wrap_offgrid_sbl.m`
- `wrap_rvm_doa.m`
- `wrap_root_sbl.m`

这些 wrapper 的输入输出已经统一好，你只需要把主体求解器替换进去即可。

---

## 8. 最后说明

本工程优先保证的是：

- 框架完整；
- 接口清晰；
- 结果可复现；
- 注释详细；
- 后续易于替换为你自己的严格论文版算法。

如果你已经有某篇 OGSBI / off-grid SBL / RVM-DOA / root-SBL 的具体目标公式版本，建议你下一步把论文的更新式告诉我，我可以继续帮你把对应 wrapper 精确改成该论文的逐式实现。
