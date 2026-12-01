# 0.4.6 搜索与资源语义

## 两阶段权重评分

通过 `--refine-probes N --refine-budget B` 启用。固定折成员、评分量和根种子；初筛每折使用 `--probes` 个探针，候选和各轮细化仍按所选搜索几何产生。初筛分值最优者、前 `--refine-top` 名、与最优差在 `--refine-gap × score_scale` 内的候选以及已访问网格上距最优点最近的一圈进入名单。探针不足的点优先尝试近邻，保留原访问顺序打破并列。

复评按一次候选的可评分折数乘以 N 预留预算，从头在每个相同训练集重建该权重的核和估计。失败的预留也计入上限。两阶段使用相同的 ID 探针前缀，精评允许更严的 `--refine-mc-tol`。只在完成全部精评折的权重中进行全群核认证和回退。B 是整次搜索的额外复评额度；初筛的上限另为访问点数 × 可评分折数 × 初筛探针数。一次全群终拟合独立记账，使用 N 个探针。若终拟合仍耗尽精度，可用 tuning.tsv 的选中权重调用固定权重 fit 并显式选择另一探针配置。相同种子只提高最大探针数有时仍会达到 REML 迭代上限。

`screening.tsv` 保存两个阶段的得分、预留、实际使用、方差求解失败原因、近邻标记和额外 RHS/matvec。`search.tsv` 的 eligible_for_selection 和 review_attempted 标明每点能否参与最终决策。`tuning.tsv` 的 candidates_fully_scored 在该模式下统计完整精评点，candidates_visited 统计访问数。unresolved_challengers 包含未得到合格最终评分的点，具体分类在逐点表。domain_certification 描述已访问点的核认证覆盖。整个连续权重域的最优性仍依赖搜索分辨率和评分精度。

`paired_cv.tsv` 并列列出选中者与已评分最佳竞争者的同折记录。竞争者排除已被全群拒绝的点，其他点的全群状态见 search.tsv。RMSE 的 paired_difference 是竞争者减选中者的折均差；最大化指标的汇总方向相反。每行 competitor_minus_selected 始终保留原始指标方向。点估计上的 logdet 标准误来自同一训练集和共同探针的校正对数行列式差。它以各候选所采纳的方差和有限深度求积为条件。预测损失的不确定度与这种迹估计误差有不同单位，跨折重复性另由不同种子、折划分及独立参考衡量。

## 计算路径

`--likelihood-compare screened` 在使用 Lanczos、仅截距且训练数大于 64 的可核验边界比较中，用已有求积规则筛选方差比，对有竞争力的射线做真实 PCG 复核。每次最多复核 4 个，有剩余争议时保留未分辨状态。默认 checked 延续原比较路径。小核继续使用前版的精确误差对比谱，各轮误差和成本在 reml_trace.tsv 和 pcg_summary.tsv。

`--design-panel N` 在 PCG 下按列批处理固定效应 RHS，各列分别使用其 RHS 范数设置容差并核验真实残差。默认宽度为 1。跨性状复用由库入口 prepare_trait_fits 实现，其返回对象绑定核算子、顺序、覆盖、设计矩阵、预条件器和精度设置；调用者须在全部调用期间持有同一不可变缓存。遇到不同训练行、表型缺失掩码、权重、预处理、精度或缓存版本时重新创建对象。复用限于同一进程中的显式对象，跨文件名或跨权重没有自动命中。

`prepare --parent-cache-slots 0` 可运行禁用标量亲缘缓存的对照，默认 8192。B 的 b_calibration.tsv 同时给出 Gss 和最终 K 的相对 Frobenius 修正量、负斜率标志，以及修正达到 5% 的标志。5% 为报告分栏阈值，正定判定仍使用选择的 strict/nearPD 策略。
