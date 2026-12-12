# 看结果之前 · Before seeing the results

2026-12-13 · [中文](../README.md) · [English](../README.en.md)

## 同样的趋势能否在新初态上重现？

入门课用过种子 731，已知 4 fs 的相对能量波动大于 1 fs。现在把这次观察当成假设的来源。下面五个种子不含 731。在查看它们的结果前固定这份教学方案。它是课程内的时间记录，不是外部注册的研究。

1. 保持惰性粒子盒、最小化、预平衡、1 ps 生产时长及每 20 fs 采样不变。依次使用种子 101、211、307、401、503 初始化坐标和恒温器，速度种子各加 1。每个初态分别跑 1 和 4 fs。另跑 2 fs 作为敏感性分析。
2. 每条轨迹计算 R = maxᵢ |Eᵢ − E₀| / K₀，包含首尾共 51 帧。K₀ 是初始动能。每个种子取配对差 D = R₄ − R₁，报告每一对、差值中位数、范围和 D > 0 的个数。独立比较单位是种子，不能把帧当成重复。
3. 五个差值全部为正才称“方向在这五组中一致”。任一差值小于或等于零就报告例外。失败、缺失或初态不匹配时报告未完成并定位原因，不替换种子。温度相邻帧相关仅作描述。每隔一帧重新计算 R，检查 40 fs 采样是否改变方向。另报 R₁ < R₂ < R₄ 成立的组数。两项敏感性检查不改变主判据。
4. 不从五组短轨迹推断长期平衡、普适最优步长或实验性质。交付原始表、程序版本、图、异常记录和可复算的结论。

## Does the direction recur across new starting states?

The introductory seed 731 already showed a larger fractional energy excursion at 4 fs than at 1 fs. That observation motivated this question. The five seeds below exclude 731. This teaching plan precedes inspection of their results. It is an internal record, with no external registration.

1. Hold the inert box, minimization, equilibration, 1 ps production time and 20 fs sampling interval fixed. Use seeds 101, 211, 307, 401 and 503 for coordinates and the thermostat. Add one for velocities. From each state compare 1 with 4 fs. Add 2 fs as a sensitivity analysis.
2. Compute R = maxᵢ |Eᵢ − E₀| / K₀ over all 51 frames including endpoints, with initial kinetic energy K₀. Within each seed take D = R₄ − R₁. Report every pair, median and range of D and the count of D > 0. The replicate is a seed. Frames do not constitute independent replicates.
3. Call the direction consistent across these five starts only if all five differences are positive. Report any zero or negative difference. Failure, missing output or a mismatched start makes the analysis incomplete. Diagnose it without replacing seeds. Adjacent temperature correlation is descriptive. Recompute R from alternating frames to see whether 40 fs sampling changes the direction. Count cases with R₁ < R₂ < R₄. Neither sensitivity check changes the primary rule.
4. These short trajectories cannot establish long-term equilibrium, a universal best step or experimental properties. Deliver raw tables, software versions, a figure, anomaly records and a reproducible conclusion.
