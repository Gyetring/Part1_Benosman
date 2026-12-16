# CS270 Custom Project — Part 1 (Ryad Benosman Method) 交付说明

本目录包含 Part 1 交付给 Part 3 复现实验与撰写最终英文报告所需的全部材料：独立实现的 MATLAB 程序、运行说明、固定参数与调参记录、逐点 CSV 结果、统计汇总表以及第 2 项拟合对照图与原理解释。

---

## 一、目录结构与交付清单

```text
Part1_Benosman/
├── run_part1_all.m                          # 主入口脚本：一键复现全部实验、CSV 与图像
├── README_Part1.md                          # 本文档（运行说明、参数记录、结果汇总与原理解释）
├── lib/
│   ├── fit_plane_orthogonal.m               # 方法1：正交距离最小二乘平面拟合 (SVD)
│   ├── fit_plane_ols.m                      # 方法2：时间戳预测误差最小二乘 (t = ax + by + c)
│   ├── fit_plane_ols_origin.m               # 方法3：过查询点的时间戳最小二乘 (dt = a*dx + b*dy)
│   ├── plane_to_normal_flow.m               # 平面斜率换算 (s/px) 与法向光流 (vx, vy)
│   ├── benosman_estimate.m                  # Benosman (2014) 完整估计器（邻域二分查找 + 迭代剔点）
│   ├── run_task1_benosman.m                 # 任务1：test_27 调参 + 论文配置(3x3,±1ms) vs 对照(5x5,±5ms)
│   ├── run_task2_fitting_comparison.m       # 任务2：同一组16邻近事件上的三种拟合对比
│   ├── run_task3_units_origin_scale.m       # 任务3：时间单位、坐标原点、时空尺度对比
│   └── plot_task2_comparison.m              # 任务2作图脚本（3D视图 + 2D法向截面 + 等比例直角放大）
├── results/
│   ├── results_eval378_all.csv              # 378评估点全部17组设置汇总（标准格式）
│   ├── results_eval378_task1.csv            # 378评估点任务1逐点结果
│   ├── results_eval378_task2.csv            # 378评估点任务2逐点结果
│   ├── results_eval378_task3.csv            # 378评估点任务3逐点结果
│   ├── results_test27_all.csv               # 27测试点全部17组设置汇总（标准格式）
│   ├── results_test27_task1.csv             # 27测试点任务1逐点结果
│   ├── results_test27_task2.csv             # 27测试点任务2逐点结果
│   ├── results_test27_task3.csv             # 27测试点任务3逐点结果
│   ├── task1_tuning_test27.csv              # 任务1在test_27上的距离阈值调参记录
│   ├── task1_detailed_counts_all.csv        # 任务1每查询初/终事件数、不同像素数与迭代次数
│   ├── task2_pairwise_diff_eval378.csv      # 任务2两对拟合速度差与真值误差 (378点)
│   ├── task2_pairwise_diff_test27.csv       # 任务2两对拟合速度差与真值误差 (27点)
│   ├── task2_figure_metrics.csv             # 任务2三张示例图的平面斜率、cosθ与RMS残差数值
│   ├── task3_diagnostics_eval378.csv        # 任务3速度差、条件数 cond([x y 1]) 与改尺度误差 (378点)
│   ├── task3_diagnostics_test27.csv         # 任务3速度差、条件数与改尺度误差 (27点)
│   ├── summary_metrics.csv                  # 全部实验的有效率、中位/均值/P75误差与耗时汇总
│   └── io_loading_times.csv                 # MAT文件与Part 2 CSV读取耗时（与单点算法耗时分开记录）
└── figures/
    ├── task2_fitting_comparison_E_MOTION_q0.{png,pdf,fig}   # E-MOTION 测试查询 0（对应样例CSV）
    ├── task2_fitting_comparison_E_MOTION_q150.{png,pdf,fig} # E-MOTION 评估查询 150（斜率适中、两平面方向一致）
    └── task2_fitting_comparison_DVSFLOW16_q81.{png,pdf,fig} # DVSFLOW16 评估查询 81（慢速边缘典型案例）
```

---

## 二、MATLAB 复现与运行说明

1. **运行环境**：纯 MATLAB 实现，不依赖任何额外 Toolbox，兼容 Windows 与 Linux 下的 MATLAB（已于 MATLAB R2026a Update 5 验证通过）。
2. **目录摆放**：将 `Part1_Benosman/` 与数据目录 `CS270_MAT数据_378点.`、`CS270_Part2给Part1_选点结果与样例.` 放在同一父目录下（脚本通过通配符 `CS270_MAT*` 和 `CS270_Part2*` 自动定位路径；若目录名不同，可在 `run_part1_all.m` 第 0 节手动指定路径）。
3. **一键运行**：
   - 在 MATLAB 中将当前目录切换至 `Part1_Benosman/`，直接运行：
     ```matlab
     run_part1_all
     ```
   - 或命令行批处理：
     ```bash
     matlab -batch "run('path/to/Part1_Benosman/run_part1_all.m')"
     ```
4. **标准 CSV 字段说明**（所有 `results_*.csv` 统一采用以下列，无有效输出时 `vx_px_s`、`vy_px_s` 填 `NaN` 并保留整行）：
   - `dataset`: 数据集名称（`E-MOTION` 或 `DVSFLOW16`）
   - `setting`: 实验设置标识
   - `query_id`: 查询编号（从 0 起算，对应 MAT 文件中索引 `i = query_id + 1`）
   - `vx_px_s`, `vy_px_s`: 估计法向速度（像素/秒）
   - `elapsed_ms`: 单查询从选点到输出判定的耗时（毫秒）；文件读取时间另记于 `io_loading_times.csv`
   - `invalid_reason`: 无输出原因（有效时为空字符串）
5. **查询前后取数范围说明**（供 Part 3 记录）：
   - 任务 1 的邻域定义为以查询点为中心的对称时间窗 $[t_q - \Delta t,\ t_q + \Delta t]$（论文组 $\pm 1\text{ ms}$，对照组 $\pm 5\text{ ms}$），采用对有序 `clip.t_us` 二分查找定位起止索引，并筛选同极性、空间窗内全部事件。
   - 受共享 MAT 片段截断范围影响：所有查询前均有至少 $99.98\text{ ms}$ 历史事件；而 E-MOTION 的 Clip 0–7 与 DVSFLOW16 的 Clip 2–3（核心查询片段）结束于该片段最后一条查询时刻（`min_after = 0 us`，片段内靠后查询的后半窗受片段终点自然截断），E-MOTION 的 Clip 8–10 与 DVSFLOW16 的 Clip 4–7 在查询后均有 $8.9\text{ ms}$–$1402\text{ ms}$ 完整事件。

---

## 三、固定参数与 `test_27` 调参记录

所有参数严格在 E-MOTION 的 **27 个测试点（`development_mask == 1`）** 上确定，正式评估前固定不变：

- **时空尺度**：$1\text{ ms} = 1\text{ px}$
- **迭代收敛阈值**（Benosman 2014 Algorithm 1）：$\|\Pi^{(k)} - \Pi^{(k-1)}\|_2 \le 10^{-5}$（法向量归一化为单位长度，比较前统一方向使 $\mathbf{n}^{(k)}\cdot\mathbf{n}^{(k-1)} \ge 0$）
- **最少不同像素数**：最终保留点至少覆盖 6 个不同 $(x,y)$ 像素，否则判为无效（`insufficient_unique_pixels`）
- **距离阈值**：**`th_dist = 1.0`**（在 $1\text{ ms} = 1\text{ px}$ 尺度下，对应 $1$ 单位正交距离）

### 为什么在 `test_27` 上固定 `th_dist = 1.0`？

在 `test_27` 上检查发现：E-MOTION 盒子外轮廓运动速度约 $170\text{--}215\text{ px/s}$（约 $5\text{ ms/px}$），因此在 $3\times 3$ 像素、$\pm 1\text{ ms}$ 的极窄窗口内，27 个测试点最多仅触发 4 个不同像素（`0/27` 达到 6 个不同像素），单靠 $3\times 3, \pm 1\text{ ms}$ 无法在 `test_27` 上区分阈值。因此我们在 `test_27` 上同时考察了同尺度（$1\text{ ms} = 1\text{ px}$）下的邻域正交残差分布，并以 `5x5, ±5ms` 和 Part 2 的 16 邻近事件作为 `test_27` 阈值标定诊断（完整表见 `results/task1_tuning_test27.csv`）：

| `th_dist` (1ms=1px) | `3x3 ±1ms` 有效数 | `5x5 ±5ms` 诊断有效数 | `5x5 ±5ms` 中位误差 | `test_27` 16邻域诊断有效数 | `test_27` 16邻域中位误差 | `test_27` 16邻域均值误差 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0/27 | 0/27 | NaN | 0/14 | NaN | NaN |
| 0.10 | 0/27 | 0/27 | NaN | 0/14 | NaN | NaN |
| 0.20 | 0/27 | 0/27 | NaN | 5/14 | 82.85 | 80.71 |
| 0.50 | 0/27 | 1/27 | 287.08 | 10/14 | 66.01 | 59.89 |
| 0.70 | 0/27 | 5/27 | 150.21 | 12/14 | 69.39 | 67.64 |
| **1.00 (选定)** | **0/27** | **6/27** | **166.56** | **14/14** | **62.21** | **61.35** |
| 1.50 | 0/27 | 7/27 | 281.33 | 14/14 | 67.85 | 72.80 |
| Inf (不剔点) | 0/27 | 7/27 | 129.12 | 14/14 | 67.85 | 80.33 |

可见：在 $1\text{ ms}=1\text{ px}$ 尺度下，像素网格离散化（$\pm 0.5\text{ px}$）与事件计时抖动导致真实边缘内点的正交残差处于 $0.2\text{--}0.8$ 数量级；若盲目照搬较小数值（如 $0.05$）会误删全部内点；而 **`th_dist = 1.0`** 在 `test_27` 上既保持了高有效覆盖率，又有效剔除了粗大离群事件（16 邻域中位误差降至最低 $62.21\text{ px/s}$，均值误差由 $80.33$ 降至 $61.35\text{ px/s}$）。

---

## 四、正式评估集（`evaluation_378`）核心实验结果

### 1. 任务 1：论文配置（`3x3, ±1ms`, 迭代剔点） vs 对照配置（`5x5, ±5ms`, 保留全部）

| 数据集 | 实验设置 | 有效数 / 总数 | 有效率 | 自身有效点中位误差 (px/s) | 共同有效点中位误差 (px/s) | 中位单点耗时 (ms) | 主要无输出原因 |
|---|---|---:|---:|---:|---:|---:|---|
| **E-MOTION** | `3x3, ±1ms` (迭代) | 10 / 210 | 4.76% | 2562.02 | 2562.02 (n=10) | 0.059 (有效点 0.100) | `insufficient_events`(112), `insufficient_unique_pixels`(88) |
| **E-MOTION** | `5x5, ±5ms` (全部) | 187 / 210 | 89.05% | 81.31 | 73.38 (n=10) | 0.148 (有效点 0.151) | `insufficient_unique_pixels`(18), `insufficient_events`(5) |
| **DVSFLOW16** | `3x3, ±1ms` (迭代) | 1 / 168 | 0.60% | 5608.30 | 5608.30 (n=1) | 0.023 (有效点 0.165) | `insufficient_events`(142), `insufficient_unique_pixels`(25) |
| **DVSFLOW16** | `5x5, ±5ms` (全部) | 136 / 168 | 80.95% | 130.23 | 67.60 (n=1) | 0.097 (有效点 0.104) | `insufficient_unique_pixels`(24), `insufficient_events`(8) |

**现象分析**：论文原配置（$3\times 3, \pm 1\text{ ms}$）对慢速或中速运动过于狭窄（DVSFLOW16 速度仅 $30\text{--}95\text{ px/s}$，跨 1 像素需 $10\text{--}33\text{ ms}$），绝大多数查询根本凑不齐 6 个不同像素；而极少数在 $\pm 1\text{ ms}$ 内触发 $\ge 6$ 个像素的点多由近同步爆发或噪声引起，拟合平面近乎水平（斜率极小），导致反算速度 $v = (a,b)/(a^2+b^2)$ 急剧放大至数千 px/s。扩大至 $5\times 5, \pm 5\text{ ms}$ 后，有效覆盖率跃升至 81%–89%，误差下降约两个数量级。

### 2. 任务 2：同一组 16 条连通邻近事件上的三种拟合比较

| 数据集 | 有效数 / 总数 | 拟合1 (正交, 1ms=1px) 中位误差 | 拟合2 (OLS自由截距) 中位误差 | 拟合3 (OLS过查询点) 中位误差 | 中位速度差 $\|v_1 - v_2\|$ | 中位速度差 $\|v_2 - v_3\|$ |
|---|---:|---:|---:|---:|---:|---:|
| **E-MOTION (eval)** | 71 / 210 (33.81%) | **33.77 px/s** | 76.14 px/s | 34.27 px/s | 62.27 px/s | 73.59 px/s |
| **DVSFLOW16 (eval)** | 95 / 168 (56.55%) | **13.98 px/s** | 58.98 px/s | 19.82 px/s | 48.12 px/s | 54.21 px/s |
| **E-MOTION (test_27)** | 14 / 27 (51.85%) | **67.85 px/s** | 90.99 px/s | 73.94 px/s | 67.86 px/s | 84.43 px/s |

**关键发现**：
- **拟合 1 vs 拟合 2**：在两组数据集上，正交距离拟合（拟合 1）的误差均显著低于自由截距 OLS（拟合 2）。原因是空间网格离散化、像素响应延迟和邻域中的历史/离群事件会使自由截距 OLS 发生**回归衰减（斜率偏向 0、平面被拉平）**，而光流公式 $(a,b)/(a^2+b^2)$ 对斜率取倒数，平面稍被拉平就会导致估计速度严重高估甚至爆炸。正交拟合同时度量空间与时间方向的距离，对陡峭时空平面（尤其是慢速运动如 DVSFLOW16）更具稳健性。
- **拟合 2 vs 拟合 3**：强制平面经过查询事件 $(0,0,0)$ 后（拟合 3，即 SOFEA 的拟合方式），误差较自由截距 OLS 大幅降低（E-MOTION 从 76.14 降至 34.27 px/s，DVSFLOW16 从 58.98 降至 19.82 px/s），因为将平面锚定在最新到达的查询事件上抑制了旧事件/噪声拉平整个平面的自由度。

### 3. 任务 3：时间单位、坐标原点与时空尺度对比

| 检验维度 | 指标 | E-MOTION (eval, n=71) | DVSFLOW16 (eval, n=95) | 结论 |
|---|---|---:|---:|---|
| **换时间单位** | 直接用秒 vs 微秒的中位速度差 $\|v_s - v_{\mu s}\|$ | 66.82 px/s | 48.23 px/s | **改变了拟合目标**（秒级退化近 OLS，误差 76.14 / 58.96；微秒级趋近空间正交，误差 36.06 / 14.02） |
| **换时间单位** | 统一换算到 $1\text{ ms}$/格后的最大差值 | $6.99 \times 10^{-13}\text{ px/s}$ | $2.45 \times 10^{-13}\text{ px/s}$ | **完全一致**（浮点机器精度量级） |
| **换坐标原点** | 拟合 1 差值 vs 原坐标的最大速度差 | $1.76 \times 10^{-10}\text{ px/s}$ | $5.79 \times 10^{-12}\text{ px/s}$ | **不改变几何目标**（中心化 SVD 平移不变） |
| **换坐标原点** | 拟合 2 `cond([dx dy 1])` 中位数 | **4.77** | **4.36** | 差值坐标矩阵良态 |
| **换坐标原点** | 拟合 2 `cond([x y 1])` 中位数 | **538,305** ($1.13\times 10^5\times$) | **25,398** ($5.82\times 10^3\times$) | **显著恶化数值条件数**（纯数值条件效应，未改变精确数学目标） |
| **改时空尺度** | `0.5 ms/1 px` vs `1 ms/2 px` 最大速度差 | **$0.000 \times 10^{0}\text{ px/s}$** | **$0.000 \times 10^{0}\text{ px/s}$** | **严格一致**（两者纵横时空比同为 $0.5\text{ ms/px}$，仅整体缩放 2 倍） |
| **改时空尺度** | 中位真值误差 (`0.5 / 1 / 2 ms/格`) | `35.97 / 33.77 / 36.11` px/s | `14.01 / 13.98 / 13.89` px/s | 改变时间/空间尺度比会实质性改变正交拟合目标 |

---

## 五、任务 2 对比图说明与传感器计时误差分析

交付目录 `figures/` 中提供了三组示例图（每组均含 300 DPI PNG、PDF 与可编辑 `.fig`）：
- `task2_fitting_comparison_E_MOTION_q0.png`（对应 Part 2 提供的样例 `example_E_MOTION_0.csv`）
- `task2_fitting_comparison_E_MOTION_q150.png`（E-MOTION 评估点 150）
- `task2_fitting_comparison_DVSFLOW16_q81.png`（DVSFLOW16 评估点 81，清晰展现慢速边缘下正交拟合与 OLS 的巨大差异）

每幅图由三联图组成：
- **(a) 3D 视图**：以简洁的半透明多边形平面展示 16 条邻近事件点云、查询点 $(0,0,0)$、平面 1（蓝色实线边框，正交拟合）与平面 2（橙色虚线边框，OLS 拟合），以及每个点到平面 1 的**蓝色垂线**和沿时间轴到平面 2 的**橙色竖直虚线**（高亮点加粗显示）。
- **(b) 高亮点精确二维剖面**：取经过高亮点 $P_k$ 且沿平面 1 法向的精确竖直剖面，完整呈现封闭直角三角形——蓝色实线垂距 $d_\perp$（在 E-MOTION 上采用严格 `1 px = 1 ms` 等比例并标出 $90^\circ$ 直角符号）、蓝色点线竖直时间差 $|\delta t_1|$（落点严格位于蓝色平面 1 交线上）以及橙色虚线竖直时间差 $|\delta t_2|$（落点严格位于橙色平面 2 交线上）。
- **(c) 全部 16 条邻近事件的残差对比柱状图**：逐点对比正交垂距 $d_\perp$（蓝柱）与沿时间轴的 OLS 时间残差 $|\delta t_2|$（橙柱），直观展示压缩因子 $\cos\theta = 1/\sqrt{a^2+b^2+1}$ 在全体 16 个点上的量化效果。

### 结合传感器计时误差说明两种距离如何变化

设平面在选定尺度（$1\text{ ms}=1\text{ px}$）下写作 $\Delta t = a\,\Delta x + b\,\Delta y + c$（其中 $a,b$ 单位为 $\text{ms/px}$，斜率大小 $m = \sqrt{a^2+b^2} = 1000 / \|v_n\|$ 随边缘运动变慢而增大）。若传感器存在计时误差（如像素模拟前端延迟抖动、读出仲裁排队延迟或折射期影响），导致某事件触发时刻产生偏移 $\delta t$，而像素坐标 $(x,y)$ 固定在离散网格上：

1. **沿时间轴的时间残差（拟合 2 优化目标）**：
   $$|\delta t_{\text{time}}| = |\Delta t_i - (a\Delta x_i + b\Delta y_i + c)|$$
   它与计时误差 $\delta t$ **直接呈 1:1 线性变化**，不随平面倾角变化。当真实边缘速度较慢或时间窗内存在延迟离群事件时，大 $|\delta t|$ 的平方在 OLS 中产生极大权重，迫使平面向水平方向偏转（斜率 $m$ 被拉小），进而使速度估计 $v_n \propto 1/m$ 剧烈高估（如 DVSFLOW16 Query 81 中平面 2 斜率被拉平至 $3.77\text{ ms/px}$，速度飙升至 $(155.9, -166.5)\text{ px/s}$）。
2. **点到平面的正交垂距（拟合 1 优化目标）**：
   $$d_{\perp} = \frac{|\Delta t_i - (a\Delta x_i + b\Delta y_i + c)|}{\sqrt{a^2 + b^2 + 1}} = |\delta t_{\text{time}}| \cdot \cos\theta$$
   其中 $\cos\theta = \frac{1}{\sqrt{a^2 + b^2 + 1}}$ 是平面法向量与时间轴夹角的余弦：
   - **边缘越慢（平面越陡，斜率 $m$ 越大，$\cos\theta$ 越小）**：同一计时误差 $\delta t$ 对应的正交垂距 $d_\perp$ 被因子 $\cos\theta$ **大幅压缩**（例如 E-MOTION Query 0 中 $\cos\theta = 0.154$，垂距 $d_\perp = 1.74$ 远小于时间差 $|\delta t_1| = 11.29\text{ ms}$；DVSFLOW16 Query 81 中 $\cos\theta = 0.022$，垂距 $1.86$ 仅相当于时间差 $83.44\text{ ms}$ 的 2.2%）。因此计时误差在正交拟合中的惩罚权重被缩小，拟合更偏向保持陡峭的空间边缘几何，抗计时噪声能力更强。
   - **边缘越快（平面越平缓，$m \to 0$，$\cos\theta \to 1$）或时间轴用“秒”作单位（$a,b \sim 10^{-3} \ll 1$）**：$\sqrt{a^2+b^2+1} \approx 1$，正交垂距退化为沿时间轴的时间残差，拟合 1 与拟合 2 趋于重合。
