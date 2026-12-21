# VORTEX-70 高速直驱离心叶轮 · 工程设计报告

**基线：** B1（2026-12-21）  
**性质：** 概念设计评审包 · 非生产放行 · 1D / 解析筛算非 CFD / FEA  
**唯一事实来源：** `素材包/design_inputs.json`（只读）；全部实测、筛算与判定见 `out/metrics.json`。

> 重要声明：本报告中的性能数字是前期一维筛算或带明确假设的解析计算，不是 CFD、试验或强度认证结果。几何为可由 CadQuery/OCP 重建的 B-rep 单体，但未完成制造级公差、圆角、表面与工艺验证。

## 1. 执行摘要

- 最终基线为**一个合法、封闭、连通的 B-rep 实体**；STEP 再导入实体数 1、valid = `true`，面数 166，边数 992。
- 再导入体积 **60088.3 mm³**，质量 **0.26619 kg**（ρ = 4430 kg/m³）；原始 B-rep 体积 60050.9 mm³，往返偏差 0.0623%。
- 最终 B-rep 三角化包络 **75.00 × 74.98 × 31.50 mm**（X × Y × Z）；STL 与 GLB 均由同一最终几何按 0.022 mm / 0.13 rad 网格化，三角面 1,373,002，watertight = `true` / `true`，体积 59980.7 mm³。
- 判定汇总：**13 PASS / 1 ATTENTION / 14 项**。ATTENTION 项：`aero.eta_implied_at_target_PR`。
- 气动筛算要点：U₂ = 333.79 m/s（限值 380）；进口叶尖相对马赫数 0.618（限值 0.80）；在 η_is = 0.78 假设下，滑移–连续闭合预测 PR = 2.056（目标 1.90）；但闭合成目标压比所需隐含效率 0.6864 低于 0.78。
- 结构筛算要点：等厚旋转圆盘孔边周向应力 414.23 MPa；对 Rp0.2 = 880 MPa 的筛算 SF = 2.124 ≥ 1.5（许用应力 586.67 MPa）。**这是解析筛算，不是 FEA，也不是强度认证。**

## 2. 设计输入快照

| 类别 | 项目 | 冻结值 / 来源 |
|---|---|---|
| 工况 | 工质 | dry air, ideal-gas screening |
| 工况 | 质量流量 `mass_flow_kg_s` | 0.07 kg/s |
| 工况 | 进口总温 `inlet_total_temperature_K` | 298.15 K |
| 工况 | 进口总压 `inlet_total_pressure_kPa_abs` | 101.325 kPa(a) |
| 工况 | 目标总-总压比 `total_to_total_pressure_ratio_target` | 1.9 |
| 工况 | 目标 1D 效率 `isentropic_efficiency_target_1D` | 0.78（设计假设） |
| 工况 | 转速 `rotational_speed_rpm` | 85,000 rpm |
| 气体 | R / cp / γ | 287.05 J/(kg·K) / 1005.0 J/(kg·K) / 1.4 |
| 材料 | 名称 | Ti-6Al-4V (Grade 5), forged bar / additive screening basis |
| 材料 | ρ / E / ν | 4430 kg/m³ / 114 GPa / 0.34 |
| 材料 | Rp0.2 / 要求筛算 SF | 880 MPa / 1.5 |
| 几何 | 构型 | semi-open (open-faced) centrifugal impeller; one monolithic part = axisymmetric hub/back disc + 7 full main blades + 7 splitter blades; no separate shroud part |
| 几何 | 叶片数 | 7 主 + 7 分流；分流起点 m = 0.42，厚度系数 0.9 |
| 几何 | R2 / 出口叶高 | 37.5 mm / 6.0 mm |
| 几何 | 进口眼 r_hub / r_shroud | 10.5 mm / 23.5 mm |
| 几何 | 通孔 / 后端面 / 前端面 | Ø12.0 mm / z = 0.0 / z = 31.5 mm |
| 设计限值 | t_min / SF_min / U2_limit / Mrel_limit | 0.3 mm / 1.5 / 380.0 m/s / 0.8 |

坐标约定：+Z 为旋转轴，原点在后端面中心；θ 自 +X 绕 +Z 正向；气流从 +Z 端轴向进入叶轮眼，转向后近似径向排出。`m` 是子午参数（0 前缘、1 出口），`u` 是叶高参数（0 轮毂流面、1 自由叶尖包络）。完整 JSON 快照在 `metrics.inputs_snapshot`。

## 3. 建模方法与实现路线

### 3.1 子午与中面

- 轮毂流面半径/轴向坐标、叶尖包络半径/轴向坐标和 β 控制点用 **PCHIP 保形三次插值**（SciPy `PchipInterpolator`）。β 控制站位为 0.00…0.90、1.00，子午控制站位为 0.00…0.88、1.00；代码对不同控制网格分别插值，不混用。
- `θ_c(m,u)=∫₀ᵐ cotβ(m,u)/r(m,u)·(ds_u/dm) dm`；`ds_u=sqrt((dr/dm)²+(dz/dm)²)` 在固定 u 处计算。实现用包含控制站位、分流起点 m=0.42 与细分流的 2001+ 点网格累计积分（梯形积分在细分网格上），并逐一抽查少量点的 `scipy.integrate.quad`。r、z 先用 mm，最后 θ 为 rad、输出转 deg；因此 r 与 ds 单位一致。
- 实际积分包角：轮毂 u=0 **130.44°**，中面 u=0.5 **118.38°**，叶尖 u=1 **124.60°**；β₂ = 55° 表示相对径向反弯 35°。三组值均写入 `metrics.model_curves.wrap_summary_deg`。
- 线性 span 混合：r(m,u)=(1−u)r_h+u r_s，z 同理；β(m,u)=(1−u)β_h+u β_s。前缘径向积叠 θ_c(0,u)=0，全部正向。

### 3.2 管壁 / 叶片厚度构造

- 冻结厚度律：tmax(u) 线性插值 2.2 → 1.6 → 1.1 mm（u=0/0.5/1）；相对厚度分布沿 ξ 用 PCHIP（前缘 0.35、峰值 1.0、尾缘 0.32）。主叶片 ξ=m；分流叶片 ξ=(m−0.42)/0.58，并在同叶高处乘以 0.9。名义最小厚度为分流叶片尾缘叶尖 **0.3168 mm**。
- 实现采用**真实法向偏置**：S+/S− = C(m,u) ± t(m,u)/2 · N(m,u)。N 由冻结中曲面的 du×dm 单位化并对 +eθ 定向，因此法向壁厚由构造直接保持；不再使用周向偏置、1/|N·eθ| 补偿或 1.75 倍校准。两端为局部 (T,N) 平面内的半圆边。
- **包络保形平移：**每个恒定 u 截面（含圆边）整体做径向平移 dr(u) 与轴向平移 dz(u)，随叶高平滑变化；主叶片最大径向平移 **0.324 mm**、最大轴向平移 **0.066 mm**，分流叶片为 **0.507 / 0.000 mm**。径向目标经 0.04 mm 网格半径校准（主/分流校准后 rmax 分别为 **37.471 / 37.465 mm**），最终 0.022 mm 网格的 R2 与出口包络由 QA 实测复核。该整体平移不改变法向厚度。
- **射线复核：**最终 B-rep 网格上的法向射线实测最小壁厚为 **0.377 mm**（≥ 0.30 mm）；名义最小值为 0.317 mm。该估计不是逐点认证，也不是 CFD/FEA。
- 每个截面包含 +N 叶面、−N 叶面与首尾半圆角；分流叶片从 m=0.42 开始，截面向后延伸至 m=1。根部沿轮毂流向曲线的内法向多延伸 0.30 mm 的截面，使融合时穿透轮毂。

### 3.3 放样、封闭与布尔

- 每片主叶片沿流向采样约 75 个站位（含控制点与端点），分流叶片约 54 个站位；沿叶高取 15 个 u 层 + 根部延伸层，共 16 个截面。
- 使用 OCP `BRepOffsetAPI_ThruSections`（非 ruled、非 solid）生成四条侧面的放样皮肤。由于三元截面不是平面曲线，`MakeSolid=True` 不能自动封口；实现改用 `BRepOffsetAPI_MakeFilling` 对首尾截面各做一个 C0 N-sided 面，以 `BRepBuilderAPI_Sewing` 缝合成 6 面闭合壳，再用 `BRepBuilderAPI_MakeSolid` 生成实体；负体积时整体反转得到正体积实体。
- 回转轮毂母体由冻结 (r,z) 多边形构建平面面域后绕 +Z 回转 360° 得到。Ø12 mm 通孔在母体中保留；三处倒角直接由平面多边形的 45° 顶点实现：前孔口 0.6×45°、后孔口 0.6×45°、后盘外缘 0.5×45°。
- 逐片旋转 7 片主叶片（360°/7 节距）与 7 片分流叶片（半节距 +360°/14），依次对轮毂母体做 `BRepAlgoAPI_Fuse`（fuzzy 2×10⁻⁵ mm）。每次融合均检查 `BRepCheck_Analyzer(shape, True)`、单体个数、正体积，并在日志记录体积（`out/build.log`）。最终结果由 `build.py` 再次验证。
- **未添加 0.8 mm 叶根圆角**：多叶片布尔融合的稳健性风险高；按冻结规则只省略该次要特征，保留清晰相交面，不添加工具件、不留下空隙。

## 4. 几何质检、导出与网格

| 对象 | valid / 单体数 | 体积 mm³ | 质量 kg | 包围盒 mm (X×Y×Z) |
|---|---:|---:|---:|---|
| 原始 B-rep | True / 1 | 60050.88 | 0.266025 | 75.000 × 74.978 × 31.500 |
| STEP 再导入 | True / 1 | 60088.31 | 0.266191 | 75.000 × 74.978 × 31.500 |
| STL（同最终几何） | watertight=True | 59980.69 | — | 75.000 × 74.978 × 31.500 |
| GLB（同最终几何） | watertight=True | 59980.69 | — | 75.000 × 74.978 × 31.500 |

- **STEP：** AP214IS，单位 mm；由 OCP `STEPControl_Writer` 写出，`STEPControl_Reader` 读回；读回后单实体数 1，valid=True。原/读回体积偏差 0.0623%。
- **质心（再导入）：** [0.000642, -0.001072, 9.4787] mm。**Izz（@COM）：** 1.35165293e-04 kg·m²；主惯量 [8.184282e-05, 8.184877e-05, 1.351653e-04] kg·m²。
- **网格化公差：** STL/GLB 用线性挠度 0.022 mm、角度挠度 0.13 rad；1,373,002 个三角面，686,501 个顶点。与 STEP 再导入体积偏差 0.179%。渲染用独立网格为 0.022 mm / 0.13 rad，仍由同一最终 B-rep 网格化。
- **包围盒口径：**最终包络取最终 B-rep 三角化的顶点 min/max（公差 0.022 mm / 0.13 rad），而非 `BRepBndLib.AddOptimal` 的返回值；该 OCC 例程会把部分 N-sided 封口曲面的未裁剪 BSpline 极点计入，给出偏大的极值（例如 z>45 mm 的假性上界），与真实裁剪曲面和三角化不一致。体积/质量/质心/惯量仍来自 OCC GProp 的 B-rep 积分。此口径在 `metrics.geometry.bbox_method` 明示。

**最终 B-rep 上的几何测量与限值：**

| 项目 | 实测/估计 | 目标 / 限值 | 判定 | 方法摘要 |
|---|---:|---|---|---|
| 最终 B-rep 网格最大半径 = 叶尖半径 | 37.50 mm | 37.44 … 37.56 | PASS | max(sqrt(x²+y²)) over vertices of final B-rep tessellation (0.022 mm linear / 0.13 rad angular) |
| 出口尾缘叶尖半径 | 37.47 mm | 37.44 … 37.56 | PASS | max radial coordinate of final mesh vertices at outlet tip band r≥37.44 mm, 8.5≤z≤9.5 mm |
| 出口叶片高度（叶尖外缘 z − 轮毂出口 z） | 6.000 mm | 5.94 … 6.06 | PASS | Final mesh z max at outlet tip (r≈37.5 mm, z≈9 mm) minus hub outer-rim top z (r≈37.5 mm, z≈3 mm); consistent with frozen hub/geometry sampling |
| 中心通孔直径（STEP 圆柱面半径×2） | 12.00 mm | 11.98 … 12.02 | PASS | Minimum Z-axis cylindrical face radius in re-imported final B-rep; through-bore remains open at both ends |
| 最终实体在 r=37.0 mm、z=6.0 mm 圆周探针上计得的叶片瓣数 | 14 count | = 14 | PASS | Final B-rep tessellation sectioned by plane z=6.0 mm; projected polylines intersected with circle r=37.0 mm; 28 crossings form 14 closed material intervals. Build records 7 main + 7 splitter solids fused. |
| 主叶片数（参数化构造与融合工具体计数） | 7 count | = 7 | PASS | Seven main blade solids generated from the frozen full-length camber and each fused into the hub; the final planar-section / circle-crossing probe independently confirms 14 blade lobes total. |
| 分流叶片数（m≥0.42，半节距，0.9 厚度） | 7 count | = 7 | PASS | Seven splitter solids generated for m∈[0.42,1], shifted +360/14 deg, thickness×0.9, each fused; the final planar-section / circle-crossing probe confirms 14 lobes. |
| 沿叶高最小法向叶片厚度估计（最终实体网格射线法） | 0.377 mm | >= 0.3 | PASS | IntCurvesFace-equivalent via trimesh RayMeshIntersector on the final B-rep tessellation; samples at 14 span stations and ~30 streamwise locations for each blade population; N from frozen camber surface; entry-to-exit distance along −N.; 714 valid rays; nominal minimum 0.3168 mm at splitter tip trailing edge |

- **14 片叶片核验：**在最终 B-rep 三角化的 z=6.0 mm 平面上截取封闭轮廓，投影后用 r=37.0 mm 圆周切割，得到 28 次交点与 14 个独立材料区间；平均节距 25.713°，与 360°/14 = 25.714° 一致。构造日志记录 7 主 + 7 分流工具，全部融合后仍为单体。
- **最小法向厚度估计：**IntCurvesFace-equivalent via trimesh RayMeshIntersector on the final B-rep tessellation; samples at 14 span stations and ~30 streamwise locations for each blade population; N from frozen camber surface; entry-to-exit distance along −N. 共请求 798 条，有效 714 条；最薄弱点位于 m=0.9768、u=0.975、分流叶片，测得 0.3775 mm；名义最小 0.3168 mm。

**参考值对拍（仅 sanity check，不作为交付结果）：**

| 项目 | 本次实算 | 素材参考 | 偏差 |
|---|---:|---:|---:|
| tip_speed_U2_m_s | 333.794 | 333.8 | -0.00% |
| tip_speed_factor_rho_U2sq_MPa | 493.584 | 493.6 | -0.00% |
| rotating_disc_bore_hoop_stress_uniform_annulus_MPa | 414.228 | 414.2 | +0.01% |
| stanitz_slip_factor_sigma_with_Z_14 | 0.858628 | 0.8586 | +0.00% |
| euler_work_coefficient_psi_at_design | 0.69398 | 0.694 | -0.00% |
| exit_flow_coefficient_phi2 | 0.0999825 | 0.115 | -13.06% |
| exit_meridional_velocity_m_s | 33.3736 | 38.5 | -13.32% |
| inlet_axial_velocity_m_s | 42.9084 | 45.2 | -5.07% |
| inlet_shroud_tip_speed_m_s | 209.178 | 209.2 | -0.01% |
| inlet_hub_tip_speed_m_s | 93.4624 | 93.5 | -0.04% |
| inlet_shroud_relative_Mach | 0.617836 | 0.62 | -0.35% |

偏差绝对值最大 13.32%；超过 ±10% 的项目为 `exit_flow_coefficient_phi2, exit_meridional_velocity_m_s`。已核对单位、r 与 ds 一致性、β 定义（相对切向）与出口后弯角度。φ2/Cm2 偏差来自闭合方式不同：本包在 η_is=0.78 下同时闭合 Stanitz 滑移出口速度三角形、Euler 功、出口静 / 总状态与环形出口连续方程；素材参考为不耦合近似，故不调参去凑参考值。

## 5. 一维气动筛算

### 5.1 公式、符号与假设

- 转速 `n` → 角速度 `ω=2πn/60`；`U₂=ωR₂`，`U₁s=ωr_shroud`，`U₁h=ωr_hub`。
- 进口无预旋、无堵塞、理想气体、绝热；`Cm₁=ṁ/(ρ₁A₁)`，`A₁=π(r_shroud²−r_hub²)`；`T₁=T₀₁−Cm₁²/(2cp)`，`P₁=P₀₁(T₁/T₀₁)^(γ/(γ−1))`，`ρ₁=P₁/(RT₁)`，固定点迭代至收敛。`W₁s=sqrt(Cm₁²+U₁s²)`，`a₁=sqrt(γRT₁)`，`M_rel=W₁s/a₁`（无预旋）。
- 目标工况所需 Euler 比功 `Δh₀,is=cpT₀₁(PR^((γ−1)/γ)−1)`，`Δh₀,req=Δh₀,is/η_is,target`，`ψ=Δh₀,req/U₂²`。
- 滑移模型：**Stanitz** `σ=1−0.63π/Z_total`，取 `Z_total=14`（7 主 + 7 分流）；适用条件是后弯离心叶轮的一维初步关联，不能替代 CFD 校准。出口速度三角：`Cθ₂=σU₂−Cm₂tan(35°)`，其中 β 自切向计，55° 对应相对径向 35° 后弯。
- 闭合：`Δh₀=U₂Cθ₂`（进口无预旋）；`T₀₂=T₀₁+Δh₀/cp`；`PR=[1+η_is(T₀₂/T₀₁−1)]^(γ/(γ−1))`；`C₂=sqrt(Cm₂²+Cθ₂²)`，`T₂=T₀₂−C₂²/(2cp)`，`P₀₂=P₀₁PR`，`P₂=P₀₂(T₂/T₀₂)^(γ/(γ−1))`，`ρ₂=P₂/(RT₂)`；出口环形面积 `A₂=2πR₂b₂`；连续方程 `ṁ=ρ₂A₂Cm₂` 用 Brent 求根，得 `Cm₂` 与 `φ₂=Cm₂/U₂`。未计入叶片出口堵塞、二次流、叶尖泄漏、扩压器与轴承/电机损失。

### 5.2 结果

| 量 | 数值 | 单位 | 性质 |
|---|---:|---|---|
| 叶尖速度 U₂ | 333.794 | m/s | 1D 筛算 |
| 进口叶尖圆周速度 U₁s | 209.178 | m/s | 1D 筛算 |
| 进口轮毂圆周速度 U₁h | 93.4624 | m/s | 1D 筛算 |
| 进口轴向速度 Cm₁ | 42.9084 | m/s | 1D 筛算 |
| 进口叶尖相对马赫数 | 0.617836 | - | 1D 筛算 |
| 叶尖动压尺度 ρU₂² | 493.584 | MPa | 1D 筛算 |
| 所需 Euler 比功 Δh₀,req | 77322.3 | J/kg | 1D 筛算 |
| 所需 Euler 功系数 ψ | 0.69398 | - | 1D 筛算 |
| Stanitz 滑移系数 σ | 0.858628 | - | 1D 筛算 |
| 出口流量系数 φ₂ | 0.0999825 | - | 1D 筛算 |
| 出口子午速度 Cm₂ | 33.3736 | m/s | 1D 筛算 |
| 出口切向速度 Cθ₂ | 263.237 | m/s | 1D 筛算 |
| 1D 筛算压比 PR（η_is=0.78 假设） | 2.05634 | - | 1D 筛算 |
| 隐含总-总效率（闭合到目标 PR=1.90） | 0.686395 | - | 1D 筛算 |
| 筛算轴功率（ṁΔh₀） | 6.15068 | kW | 1D 筛算 |
| 出口总温 T₀₂ | 385.58 | K | 1D 筛算 |
| 出口静温 T₂ | 350.551 | K | 1D 筛算 |
| 出口静压 P₂ | 149.294 | kPa(a) | 1D 筛算 |

**解读：**在假设总-总效率 0.78 下，滑移–连续闭合给出 PR = 2.056，高于目标 1.90（+8.2%）；但这一结果是以 0.78 为输入算出的，不能当作效率已经达到 0.78 的验证。若把目标 PR=1.90 固定，同一滑移功下所需隐含效率仅 0.6864，低于 0.78，故 `aero.eta_implied_at_target_PR` 判为 ATTENTION。

### 5.3 假设敏感性（同一 1D 闭合，不是新 CAD 变体）

| η_is 假设 | 1D 筛算 PR | φ₂ | 隐含效率 @目标 PR |
|---:|---:|---:|---:|
| 0.70 | 1.915 | 0.1070 | 0.6907 |
| 0.74 | 1.985 | 0.1034 | 0.6885 |
| 0.78 | 2.056 | 0.1000 | 0.6864 |
| 0.82 | 2.130 | 0.0967 | 0.6844 |
| 0.86 | 2.206 | 0.0935 | 0.6825 |

| 出口后弯 / β₂ | ψ | Cθ₂ (m/s) | 筛算 PR | 隐含 η @目标 PR |
|---|---:|---:|---:|---:|
| 30° / 60° | 0.8009 | 267.3 | 2.077 | 0.6759 |
| 35° / 55° | 0.7886 | 263.2 | 2.056 | 0.6864 |
| 40° / 50° | 0.7747 | 258.6 | 2.033 | 0.6987 |

## 6. 结构筛算（解析，不是 FEA）

- 转速 `n` → `ω=2πn/60`；叶尖切向速度 `U₂=ωR₂`；`ρU₂²` 以 MPa 计作为离心载荷尺度。
- 带中心孔、等厚、自由边、无叶片旋转圆盘的孔边周向应力：

  `σθ(ri) = (3+ν)/4 · ρ · ω² · [ro² + (1−ν)/(3+ν) · ri²]`，ro = R2 = 37.5 mm，ri = 6.0 mm，ν = 0.34，ρ = 4430 kg/m³。

- 代入得 **σθ(ri) = 414.228 MPa**；按项目 Rp0.2 = 880 MPa 与要求筛算 SF = 1.5，许用应力 = 586.667 MPa。筛算安全系数 **SF = 2.124**，大于 1.5，通过。
- 从最终 B-rep 再导入得到的质量 0.266191 kg、Izz（质心系）1.35165293e-04 kg·m²；在 85,000 rpm 下的旋转动能 5.355 kJ。
- 由独立叶片 B-rep 体积 / 质心积分得到的两组叶片离心力：单主叶片 3.287 g，r_com = 18.640 mm，F = 4854.8 N；单分流叶片 1.414 g，r_com = 27.393 mm，F = 3068.4 N；7+7 合计 **55462.5 N**。此处未做叶根名义应力换算，也不据此给出强度判定。
- **局限：**该圆盘公式不含叶片离心载荷、轮毂加厚、孔边应力集中、热载、陀螺载荷、振动、低周疲劳与材料许用值分散性；不能把 SF = 2.12 解读为真实叶轮已通过强度认证。下一阶段必须做含圆角的三维 FEA、LCF/HCF 与超速试验规划。

## 7. 制造关注点（定性）

- **五轴铣削：**半开式三元扭曲流道与密集 7+7 叶片意味着刀具可达性、长悬伸刀柄刚性、叶尖 / 前缘薄壁让刀与振纹控制是主要风险；叶片根部清晰相交（0.8 mm 圆角已省略）会形成应力集中与清洗死角，进入详细设计时应重新评估刀位与圆角可制造性。
- **增材（如 LPBF Ti-6Al-4V）：**复杂扭曲流道需要评估悬垂角、支撑去除、残余应力与变形、孔口与流道内表面粗糙度；85,000 rpm 下表面质量和动平衡要求高。筛算密度与强度不是打印态或热处理态的材料许用值。
- **平衡与检测：**建议在详细阶段定义动平衡等级、同轴度 / 端面跳动、通孔与后盘基准、叶型截面检测、无损检测及超速试验方案；本包不含这些公差规范或认证结论。

## 8. 假设、局限与降级记录

- Concept design and preliminary screening only; not production release, not certified, not directly manufacturable without detailed design validation.
- 1D aero is not CFD and the 0.78 efficiency is a design assumption, not an independent prediction; PR=2.06 is conditional on that assumption.
- Analytical rotating-disc stress is not FEA: it omits blades, thickened hub contour, bore stress concentration, thermal/gyroscopic loads and fatigue.
- Root fillet 0.8 mm is omitted under the frozen fallback rule; sharp blade-root intersections remain and are a stress concentration concern.
- Thickness uses true camber-surface normal offsets plus small rigid per-span envelope shifts (no circumferential compensation); actual B-rep normal wall thickness is ray-sampled, not certified at every point.
- Casing and 0.30 mm tip running clearance are not modelled.
- No manufacturing certification, rotor-dynamic stability, LCF/HCF, creep, fracture or test validation is included.

降级 / 设计路线记录：

- omitted under frozen fallback rule: 0.8 mm blend across 14 cast blades judged kernel-risky; clean sharp intersection retained and recorded
- 倒角：bore front 0.6 x 45 deg, bore rear 0.6 x 45 deg, outer rear rim 0.5 x 45 deg；方法：bevel vertices integrated directly into the planar revolved precursor polygon before revolution。
- 厚度近似：The rigid span-profile shift changes no normal wall thickness; only the whole profile position moves to keep the frozen radial and outlet envelope. Final-B-rep rays give the delivered QA estimate; the QA mesh uses 0.022 mm linear / 0.13 rad angular deflection.
- 机匣与 0.30 mm 叶尖运行间隙仅设计注记，未建模，见冻结 JSON `design_targets.tip_clearance_note`。
- 冻结 JSON 未被修改。所有“目标值 / 假设 / 预测 / 实测”在 `metrics.json` 分列；参考值只在 `reference_sanity` 中作 sanity check。

## 9. 自动化测试与复现

- 主重建命令：`python build.py`（从冻结输入读取，生成 CAD、指标、图纸、渲染、评审册、网页与 README）。在空输出目录/全新副本中会从零生成；已有已验证中间产物时自动复用 CAD 与原始渲染以加速，并重建指标、文档、网页、测试与清单；`python build.py --from-scratch` 可强制全量重算。默认会运行测试并在最终文档中写入真实结果。
- 测试命令：`python -m pytest -q`（JUnit 摘要写至 `out/test_results.xml`，并汇总到 `metrics.tests`）。
- **本次测试摘要：**`12 passed, 0 failed, 0 skipped`，耗时 23.00 s；命令 `python -m pytest -q`。
  - `tests.test_artifacts::test_all_p0_artifacts_exist_and_are_nonempty` — passed（0.00 s）
  - `tests.test_artifacts::test_renders_are_rgb_and_large_enough` — passed（0.01 s）
  - `tests.test_artifacts::test_review_and_drawing_pdfs` — passed（0.12 s）
  - `tests.test_artifacts::test_metrics_shape_and_required_sections` — passed（0.00 s）
  - `tests.test_artifacts::test_web_is_offline_and_measured` — passed（0.01 s）
  - `tests.test_artifacts::test_source_has_no_placeholder_core_stubs` — passed（0.00 s）
  - `tests.test_cad_quality::test_final_brep_is_one_valid_closed_solid_with_bore_and_14_blades` — passed（4.57 s）
  - `tests.test_cad_quality::test_step_roundtrip_volume_and_bbox_agree` — passed（4.16 s）
  - `tests.test_cad_quality::test_stl_and_glb_match_final_brep_mass_properties` — passed（4.16 s）
  - `tests.test_engineering::test_1d_and_rotating_disc_hand_calculations` — passed（0.00 s）
  - `tests.test_engineering::test_one_d_additional_physics_and_limit_logic` — passed（0.00 s）
  - `tests.test_engineering::test_thickness_perturbation_10pct_regenerates_parameterised_blade` — passed（8.50 s）
- 文档最终化后的产物快速复核：`4 passed, 0 failed`。
- 运行环境：Python 3.12.10；Windows-11-10.0.26300-SP0；CadQuery/OCP、SciPy、NumPy、trimesh、ReportLab、PyMuPDF、Playwright、Blender Cycles 等版本见 `requirements.txt` 与 `out/build.log`。
- 离线网页可由 `python -m http.server 8000 -d web` 预览，不引用 CDN 或外链字体 / 脚本 / 图片。`build.py` 用无头 Chromium 在 1440×900 与 390×844 实测并保存截图到 `out/web_screenshots/`。

## 10. 文件清单

| 路径 | 说明 |
|---|---|
| `README.md` | 30 秒总览、缩略图、三个入口、复现与限制 |
| `build.py / requirements.txt / src/vortex70/` | 可复现代码与依赖清单 |
| `素材包/design_inputs.json` | 冻结 B1 输入（只读，未改动） |
| `out/cad/VORTEX-70_baseline.step` | AP214 权威 B-rep；单一有效封闭实体 |
| `out/cad/VORTEX-70_baseline.stl / .glb` | 同一最终 B-rep 网格（STL / GLB） |
| `out/metrics.json` | 全部实测、筛算、检查、测试、清单（机器可读） |
| `out/docs/VORTEX-70_engineering_report.md` | 本中文工程报告 |
| `out/drawings/VORTEX-70_01_meridional_definition.svg` | A3 子午剖面 / 轴面定义图 |
| `out/drawings/VORTEX-70_02_blade_definition.svg` | A3 叶片定义图（β、θ、厚度、俯视投影） |
| `out/drawings/VORTEX-70_geometry_definition.pdf` | 两张定义图的合并 PDF |
| `out/VORTEX-70_design_review.pdf` | 10 页 A4 横向中文设计评审册 |
| `out/renders/01_hero.png … 06_poster.png` | 六张主视觉（RGB PNG） |
| `out/web_screenshots/desktop_1440x900.png / mobile_390x844.png` | 离线网页实测截图与检查 JSON |
| `web/index.html + web/assets/ + web/downloads/` | 离线展示网页、交互 3D 与本地下载副本 |
| `tests/` | pytest 自动化测试 |
| `out/test_results.xml / out/build.log` | 真实测试摘要与构建日志 |

## 11. 原创 / 素材声明

本交付在单一会话中由原生 harness 从零生成。几何由冻结 `design_inputs.json` 计算与构造；图表、SVG 图纸、版式、文案、Blender 场景、网页与所有渲染均由本包代码原创生成。仅使用冻结输入、开源 Python/JavaScript 库、Blender 与本机系统字体；未下载或引用外部模型、图片、贴图、HDRI、参考图、字体；未调用任何 skill、subagent / 多智能体、workflow、外部模型或视频生成模型；未做任何 git push 或对外发布。素材包说明其内容为原创、无第三方资产与个人数据。
