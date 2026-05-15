# Newmark 系列算法设计说明

说明：本说明针对 `论文/` 目录下以 `newmark` 开头的 7 个 MATLAB 算法文件的代码设计思路与框架进行概述，便于阅读、维护与二次开发。文件位置：`论文/`。

涉及文件
- `newmark_solver.m`：基础 Newmark 时间积分器（无接触）。
- `newmark_solver_lcp.m`：将接触作为位移/速度约束的 LCP 求解流程封装（位移/速度型 LCP）。
- `newmark_solver_lcp_impulse.m`：冲量-速度形式的接触处理（无阻尼）。
- `newmark_solver_lcp_impulse_damped.m`：冲量-速度形式 + 阻尼处理。
- `newmark_solver_lcp_impulse_damped_keff.m`：使用有效刚度矩阵（K_eff）映射冲量到位移/速度/加速度的求解器。
- `newmark_solver_lcp_impulse_damped_cb.m`：结合 Craig-Bampton 降阶后的 Newmark+冲量求解（CB 降阶接口）。
- `newmark_solver_lcp_impulse_damped_cb_keff.m`：CB 降阶 + K_eff 加权的完整实现（最高耦合等级）。

通用设计目标
- 清晰分层：时间积分核心（Newmark）独立于接触求解模块；接触模块提供统一接口（组装 LCP，调用求解器，返回冲量/力量）。
- 可复用性：将质量/刚度/阻尼矩阵与接触几何、边界映射分开，便于在原始/降阶模型间切换。
- 可配置性：通过 `options` 结构参数控制积分参数 `beta,gamma`、恢复系数 `e`、是否使用 K_eff、是否调用 CB 降阶等。
- 稳定性与数值鲁棒：对 K_eff 求逆采用分解缓存或带正则化的求逆策略；LCP 求解器支持 Lemke/pivot 与回退到带障碍项的最小二乘近似。

建议的函数接口（伪签名）
- `[u,v,a] = newmark_solver(M,K,C,f0,u0,v0,dt,t_end,options)`
- `[u,v,a] = newmark_solver_lcp(M,K,C,f0,u0,v0,dt,t_end,contactModel,options)`
- `lambda = assemble_lcp(Keff,B,G,u_pred,v_pred,options)` — 返回 LCP 系数矩阵 `A` 与向量 `q` 并调用 LCP 求解器。

模块化实现要点
1. 时间积分（Newmark）核心
   - Predictor step：计算自由预测 `u*, v*, a*`（不考虑接触修正）。
   - Corrector step：在获得接触冲量/力后，按 Newmark 修正位移/速度/加速度（使用 theta 或标准更新公式）。
   - 缓存：若使用 K_eff，预先组装并分解 `K_eff`（LU/Cholesky），以加速对多个接触方程的反演。

2. 接触检测与接触模型
   - contactModel 封装几何检测（gap、法向/切向方向）、接触点到自由度映射矩阵 `B`、法向映射 `G`、摩擦/恢复系数等。
   - 对于降阶模型，应提供映射从降阶 DOF 到全自由度的插值/投影接口。

3. Keff 的构造与使用
   - 公式：K_eff = K + (gamma/(beta*dt)) C + (1/(beta*dt^2)) M。
   - 目的：将冲量/力映射为等效位移修正，保持与 Newmark 预测-校正框架一致。
   - 实现要点：对 K_eff 做稀疏分解并缓存，必要时加入小正则项 `eps*I` 防止奇异。

4. LCP 组装与求解（速度/冲量形式）
   - 组装：A = G * (K_eff^{-1} * B)，q_v = G*v_pred + e*G*v_prev（或对应的速度项）。
   - 求解：调用 LCP 求解器，得到 `lambda`（冲量或等效速度修正）。
   - 接口化：将 LCP 求解器抽象为 `lambda = solve_lcp(A,q,options)`，可选择 Lemke 或迭代法。

5. 与 CB 降阶的耦合
   - 在 `*_cb*` 文件中：加入降阶映射 `T`，在时间步内先在降阶坐标上预测，再在降阶坐标组装 `B_red = T^T * B` 与 `K_eff_red = T^T * K_eff * T`（或直接在降阶空间组装），求解后再映射回全尺度更新。
   - 注意保持边界自由度（CB 保留的接口 DOF）以正确处理接触边界条件。

6. 阻尼与能量监测
   - 在含阻尼实现中，保证 K_eff 正确包含阻尼项项对速度的影响；跟踪系统能量以便诊断能量注入问题。

运行流程（每个时间步）
1. 计算外力（含时间依赖项）。
2. Newmark 自由预测：`u*, v*, a*`。
3. 接触检测：找到激活接触集、构造 `B,G` 与 `gap`。
4. 构造 `K_eff`（或其降阶表示），组装 LCP `A,q`。
5. 调用 `solve_lcp`（Lemke）得到 `lambda`。
6. 通过 `Delta_u = K_eff^{-1} * B * lambda` 计算位移/速度/加速度修正并更新 `u,v,a`。
7. 记录结果、能量并继续下一步。

简要性能建议
- 对大型全尺度模型优先使用 CB 降阶版本：在降阶空间做 LCP 能显著减少矩阵规模与求解时间。
- 缓存分解：对 K_eff 或 K_eff_red 做一次分解并重用（每步若 M/K/C 不变）。
- 多接触点并行化：组装 LCP 时利用稀疏结构与块矩阵加速。

短说明：Lemke 算法（用于 LCP）
- Lemke 是一种基于单纯形/枢轴的算法，用于求解线性互补问题（LCP）：找到 `z >= 0, w = Az + q >= 0, z^T w = 0`。
- 算法思路：引入辅助变量与人工基，逐步枢轴消去直到找到互补解或检测到无解/循环。
- 优点：对中小型问题通常可靠且精确；对稀疏/特定结构问题表现良好。
- 缺点：最坏情况枢轴次数可能很高，数值退化时需加扰动或回退策略；对大型密集问题耗时且内存重。
- 实现注意：repo 中已有 `lemke.m`（见附录），可直接调用。为鲁棒性，建议：
  - 对 A 做对角扰动 `A + eps*I`（极小 eps）以避免退化；
  - 在遇到失败时退回到带罚项/最小二乘近似（primal-dual）或使用定制迭代 LCP 求解器。

附：示例 options 字段（建议）
```matlab
options.beta = 0.25;
options.gamma = 0.5;
options.useKeff = true;
options.useCB = false;
options.cbTransform = [];
options.lcpSolver = 'lemke'; % 或 'pivot','minquad'
options.e = 0.5; % 恢复系数
options.verbose = true;
```

联系方式与后续
- 如需，我可以把上述伪接口转为具体的 MATLAB 代码模板（每个 `newmark_*` 文件一个 wrapper + 一个公共 `lcp_interface.m` 与 `keff_utils.m`），并添加运行示例与单元测试。