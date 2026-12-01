# 数值与发布验收记录

## 0.4.7 全群重拟合、权重搜索和多性状算子

本轮从远端 `cpp` 的 `19425fed5b7e069e181cfd3b49436c3ba983adb5` 和干净工作树开始。Slurm 36059 从新目录编译基线，原有 32 个 CTest 全部通过。首次作业 36058 在配置阶段遇到归档相对路径错误，修正后重新构建。[环境和原始日志](validation/v047/baseline)

在 192 个体、96 个参考的小型反例上，两个探针种子、两档 CV 预算和两种存储路径重现了 fold_seed=91 的 8 次全群失败。保持原精度，以同一种子扩大初始探针前缀后 8 次均成功。原始失败、实际计算量、有限网格的选择、方差、似然及逐 ID 对照均可追溯。[终拟合专项报告](validation/v047/deployment/README.md)

发布源码快照为 `eff8bba`。采用该快照编译的 Linux x86_64 包已在无 R 的 UBI 9 Minimal 上完成官方 C 模式 nearPD 拟合。独立重建使用 Matrix 1.7-0 和 rrBLUP 4.6.3。1407 个体的修正核最大逐元素差为 5.98×10⁻¹⁴，相对 Frobenius 差为 5.23×10⁻¹⁴。178 个参考与 20 个候选的 u、yhat 最大绝对差分别为 4.33×10⁻⁶、4.14×10⁻⁶，相同 λ 的独立 GLS 最大差为 5.46×10⁻¹¹。这些误差的基准是独立实现。投影本身相对加过 jitter 的输入改变 8.55089%。[官方示例逐项误差](validation/v047/package/official.json) · [干净环境执行日志](validation/v047/package/smoke.log) · [协方差修正与候选名单敏感性](validation/v047/covariance/README.md)

发布 ELF 的独立基准、同进程寿命与检测器均有对应的终态作业记录。Release、ASan+UBSan（开启泄漏检测）、独立 TSan、独立 LSan 和独立 Valgrind Memcheck 在更新采样夹具后各通过 35 项。初次 Memcheck 为 34/35，一处资源计数断言缺少可区分的最终 FD 和线程读数；原始失败被保留。修订后的夹具检验故意持有的 FD 和仍活跃的线程，五个对应的应用 ELF 哈希均与初次一致。1000 轮真实失败及重试后 FD 为 4、线程为 1；独立 Memcheck 寿命进程报告 0 错误，直接、间接和可能丢失均为 0 B。[完整检测记录、例外和复现](validation/v047/debug/README.md)

多性状 C++ 算子在两种参考掩码上分别重建训练限制和设计。同一发布核心的四个性状各有 360 个候选，444 次运行的前 1%、5%、10% 名单与独立 dense GLS 完全一致。随机 AI/EM 在探针或方差精度不足时仍可返回可诊断的失败，详细结果列出了估参状态及对应成本。[逐 ID、多面板与失败对照](validation/v047/traits/README.md) · [通过发布 ELF 的中型选权对照](validation/v047/screening/integrated/README.md) · [本轮复现入口](validation/v047/README.md)

三个宽作业 9/9 臂均以 0 退出。三种策略在 15 万个体上逐 ID 得到相同结果，3 万候选前 300、1500、3000 的名单均完全重合。对成功作业清单另行设置了缺项阴性对照。[终态三组、36 个原始文件校验和及跨重复比较](validation/v047/wide/README.md)

## 0.4.6 数值、兼容性与调试

本轮起点是远端 cpp 与本地共同的 `8a66d1cbd2e2d824301e24cbb4cbd9538e200f23`，开始时工作树干净。首先在全新目录重新编译基线，通过原 30 项 Release CTest，另行调用 hidden_peak.py、prospective.py、parent_pairs.py。最终构建包含 32 个 CTest。公开示例包和 15 万模拟面板作为固定输入复用，拟合、计时与候选排序均由本轮进程生成。[模块与提交](validation/v046/architecture.md) · [环境及指纹](validation/v046/environment.txt) · [基线 CTest](validation/v046/baseline-ctest.log) · [最终 Release CTest](validation/v046/final-ctest.log)

**独立参考。** 重新安装 Matrix 1.7-0、rrBLUP 4.6.3，在 R 中重新构造 1407 个体的 C 模式原始核、投影及独立预测。0.4.6 的修正 K 对 R 最大元素差为 5.98×10⁻¹⁴，178 个参考和 20 个候选的最大绝对 Δu 为 4.33×10⁻⁶，相同 λ 下独立 GLS 最大差为 5.46×10⁻¹¹。官方结果来自无 R 的 UBI 9 Minimal、glibc 2.34 独立运行。独立的 192 个体 SciPy 试验对每折 15 点剖面和 GLS 直接枚举，另按 ID 重建探针。24 个边际及配对 logdet 标准误的最大绝对差为 2.46×10⁻¹⁴。[本轮 R 重建](validation/v046/official-fresh-R.json) · [独立似然与探针误差](validation/v046/numerics/README.md)

**初筛与部署。** 在两个折种子、两个探针种子、两档额度及两种存储的 16 次比较中，初筛加精评都恢复该有限网格的独立最优权重。其中 8 次终拟合成功，96 个候选的前 1、5、10 名与独立参考全部一致。其他 8 次中有 4 次耗尽探针、4 次达到 REML 迭代上限。固定选中的权重独立重跑，提高全群探针上限或起始前缀后，两个种子的逐 ID 预测最大绝对误差均低于 4.02×10⁻⁹。[逐次失败与计算成本](validation/v046/numerics/summary.tsv) · [单独全群复评](validation/v046/numerics/refits.tsv)

420 个体、每折训练 110 个体的补充算子试验超出小核谱比较范围。两种折种子均与稠密 direct/profile 选中 (.5,.5)，200 个候选的前 2、10、20 名全部一致。两个配置对直接法的全体最大绝对 Δu 分别为 .00301 和 .03869。相同权重和前部名单仍可伴随可测的估参及预测量差异。[大于小核阈值的名单与误差](validation/v046/numerics/larger-folds.tsv)

同一批输入用 yhat-RMSE 评分，将表型乘 1000、乘 .001 或整体加 100 后，精评成功集合均为原来的 5 点，最终均选 (.5,.5)。还原到原单位后，各 ID 的预测差小于 3.58×10⁻⁹。[初筛及复评单位回归](validation/v046/numerics/units.tsv)

**兼容性。** 在相同输入的 15 点搜索上，比对重新编译的 0.4.5、首批 0.4.6、重构后以及最终版本的模型、预测和折表。对该次搜索的所有既有 TSV 列逐行检查，仅耗时与进程 RSS 列出现差异。公开 hidden_reml 用例及官方 1407/198/74 示例也按 ID 复跑。[逐文件旧列对照](validation/v046/compatibility/columns.tsv)[文件 SHA-256](validation/v046/compatibility/checksums) · [CLI 与预算语义](validation/v046/methods.md)

**软件检测。** 各批快照独立构建 Release、启用泄漏检测的 ASan+UBSan、TSan 和 Valgrind Memcheck。另在独立目录运行单独的 ASan、UBSan、LSan 与阳性对照。拟合、搜索、重试和故障展开的同进程测试预热后运行 1000 轮，prepare 成功和失败另运行 1000 轮。记录 FD、线程、RSS/PSS、存活分配及退出堆。最终 Release 另重跑整套 CTest，在 Python 夹具边界记录了 218 个正常退出和 53 个非零退出的 CLI 子进程。每次非零退出均在通过的测试内，原始命令和错误流见归档。单独 LSan 的第一次通用阳性对照正常退出，未检出注入泄漏。对最初的阳性程序单独排查时，保留栈扫描返回 0，仅关闭栈扫描就能检出 79 字节，表明栈中仍有可达指针。正式补验恢复默认根扫描，并换用独立的 79 字节泄漏夹具重新运行整套 CTest 和对照，干净进程返回 0，泄漏进程返回 23 并给出准确字节数。[Slurm 退出记录](validation/v046/slurm.tsv) · [分批检测](validation/v046/detectors.tsv) · [单独检测器](validation/v046/standalone-sanitizers.tsv) · [逐夹具退出计数](validation/v046/fixture-exits.tsv) · [prepare 生命周期](validation/v046/prepare-lifetime.tsv)

**模拟育种效果。** 五代、3 个场、两种遗传/环境比例及不同参考群规模的 420 组比较中，6300 个调参配置全部完成，1056 次构建与拟合均返回 0。评价目标分为直接 SNP、组学介导遗传、总加性育种值、潜在总值和表型。环境强、每代 104 个体且末代全测时，融合和纯 G 的表型相关为 .7187 和 .5634，加性育种值相关为 .6115 和 .8232。24 次 C 最终拟合中有 21 次正定修正超过 5%。这些指标来自模拟群体，真实多场猪群的跨代准确度仍需外部测量。[按部署条件的命中率与校准](validation/v046/selection.md)

[可复跑命令及原始归档说明](validation/v046/reproduction) · [性能与宽计算](PERFORMANCE.md)

## 0.4.5 数值、校准和部署验证

本地与 GitHub cpp 起点均为 `d9b6b5db4cdaac02e6102beb83fcb3f6c50720f7`，工作树干净。冻结源码重建 Release，原 27 项 CTest 全部通过。数值批次为 `a9a6b5c`，校准和可用性批次为 `98179d5`。第三批包含系谱缓存及总体资源验证。附件的独立参考、候选组学实验、亲本缓存原型均已在本机重新运行，原型从单独的基线快照编译。[基线、附件指纹与原始结果](validation/v045/before)

| 反例 | 0.4.4 | 0.4.5 |
|---|---|---|
| 12 个训练个体的窄内部峰 | 随机 AI/EM 在第 0 次更新接受残差零，ℓ=7.68867038，预测 C1>C2 | 两者均得到 Vu=5.890043805、Ve=.000958509470、ℓ=8.805044171714。C1=.397007401、C2=1.742365977。全部 14 个 ID 对独立 GLS 的最大绝对预测差 <1.8×10⁻¹³ |
| B 模式原始 O 乘 1.2 | 旧 R 公式下首名 i32→i41，最大候选绝对 Δu=.12421494 | 启用 match-moments 后首名保持 i32，直接解最大绝对 ΔK=2.23×10⁻¹⁶、Δu=7.78×10⁻¹⁶，非并列对逆序数为 0。仍可显式复现 legacy 结果 |
| 历史全测、未来未测 | 默认参考覆盖退化，需要逐配置外部拟合 | 内置前向遮蔽在 360 个训练个体的测量上校准，120 个验证个体仅有 A/G。720 个配置评估中，540 个有附件独立对照，全测场景逐 ID 差为 0，遮蔽场景最大绝对 Δu、Δyhat 均 <4.78×10⁻⁹ |

似然使用正交误差对比定义并剖面化公共方差尺度。12 个体独立有理数检查在正半轴确定三个驻点。较优点的 Ve/Vu=.000162733844，位于原随机候选窗下界 .00079509665 以下。小核的两张坐标图覆盖从 0 到无穷的比率，界定区间导数并精化内部解，谱试算限 32768 次。对该例随机 AI 的总计数由 58 RHS/362 matvec 降至 24/277，EM 由 56/356 降至 22/271，均使用 16 个探针。K 放大 1000 倍并将 y 缩小 1000 倍后，两种随机估计器对换单位的独立目标似然差均小于 4×10⁻¹²。[单位、预测、成本](validation/v045/reml-units.tsv) · [逐 ID 对照](validation/v045/reml-IDs.tsv) · [受控计时](validation/v045/peak-cost.tsv)

另构造了两个内部最大值均可行的严格 SPD 核，从次峰精确初始化。0.4.4 成功返回较低的 ℓ=−4.849935936，在普通内部收敛出口也会遗漏窄峰。最终实现对该出口和端点采用同一份已缓存的谱证据，四条 AI/EM 路径均恢复 ℓ=−4.238220700、C1=−.540475764、C2=−1.361955920。普通随机收敛保留 `approx-interior` 兼容状态，实际采用谱最优点时在轨迹标注 `adopt-spectrum-optimum`。[两个内部峰及逐模型误差](validation/v045/batch1/second-peak.tsv)

超过 64 个体的一般算子使用共同探针及已有 Lanczos 规则，由 Ritz 值扩展搜索窗，在有竞争力的区间内加点。每次比较最多 17 个初始点、两侧各 14 个扩展点和 8 个细化点。考虑抽样与深度误差，真正采用候选时按求解路径校验 PCG 残差。这是有限精度的区间比较。未排除的竞争面可触发探针重试或精度失败。70 训练个体、59 固定效应列的例子在默认深度返回竞争边界未分辨。SLQ 深度 48 时，AI/EM 都恢复了内部解及 C2>C1。全创始纯 A 核在 n=64/65/128 时有结构性标量证明，少数随机方向本身不能作此认证。[70 个体误差与成本](validation/v045/operator-depth48.tsv) · [创始者核](validation/v045/batch1/size.tsv)

B 校准的 d 和 m 分别是平均对角、全元素均值。两种方法共用 s=(mG−dG)/(mO−dO)，legacy 的截距为 dO−s·dG，match-moments 的截距为 dG−s·dO。α=0 时跳过校准。有正的组学权重且 mO 与 dO 在数值精度内相同时报告不可识别。Gss 和最终 K 均沿用原 PD 策略。对外部 O 测试了 1、1.2、2 的倍率，矩匹配另测 10⁻¹⁷ 与 10⁸。通用原始特征的正比例换单位在列标准化时抵消。FPKM 对照特意放入一个全群过滤、训练折保留的特征，移走原输入文件后，两后端的折外预测仍与仅用训练组学重建缓存的独立 fit 相符。[外部核](validation/v045/batch2/calibration.tsv) · [原始特征与 FPKM](validation/v045/assays.tsv) · [各菜单折外误差](validation/v045/fold-errors.tsv)

无 R 的 UBI 9 Minimal、glibc 2.34 中以打包 ELF 实际运行了原始构核、缓存、调参以及真实 nearPD。官方 1407/198/74 示例的修正 K 对固定的 Matrix 1.7-0 独立结果元素差 <6×10⁻¹⁴，178/20 个体最大 |Δu|<4.33×10⁻⁶，同 λ 独立 GLS 差 <5.46×10⁻¹¹。还重放了旧 opposite_faces、等位基因翻转、折重命名、yhat/Pearson、29952 活跃祖先及 60000 SNP 的面板测试。[官方比较](validation/v045/official.json) · [隔离环境](validation/v045/clean-smoke.log) · [旧回归](validation/v045/previous.txt)

节点重启后，原临时根文件系统缺少 /bin/sh，独立验证首次重跑在启动 shell 时退出。随后按固定 SHA-256 从 Red Hat 镜像仓库恢复 UBI 9 Minimal 到共享存储，用相同发布 ELF 再次运行。官方示例的 K、模型及全部预测与重启前逐字节一致。[镜像层摘要](validation/v045/ubi-layer.sha256) · [恢复后的无 R 实测](validation/v045/clean-smoke-recovered.log)

同一版内仅交换折标签时，两档预算下的已评分集合、权重及逐 ID 预测一致。跨版本比较则反映了估参变化。额外预算 512 时，0.4.4 完成 13 点并选 (.25,.5)，0.4.5 完成 12 点并选 (.5,.5)，两版均实际使用 512 个额外探针。预算为 0 时，两版都完成 10 点并选 (.5,.5)。[折重命名及行序检验](validation/v045/fold-labels.tsv) · [更换估计器的独立影响](validation/v045/solver-vs-fold-labels.tsv)

每批检测均从冻结源码独立构建。另在同一进程循环 prepare 成功和故障清理，重复 fit/随机重试，并对照 FD、线程、分配和 RSS。开发中一次未冻结的增量编译在编译期间更换了头文件，导致工作区测试进程异常退出。重建不可变快照后重新跑完全部 CTest，正式包和宽作业都使用此类独立构建。首次宽作业在补测发现普通内部收敛出口问题后由开发者停止，运行 25 分 22 秒，日志保留在 pilot-wide。正式宽作业重新使用修正后的 ELF。亲本计时的初次分配只有两个物理核，重新向 Slurm 申请 8 个逻辑 CPU 后完成固定物理核的 1/2/4 线程对照。[检测器、阳性对照与资源记录](validation/v045/detectors.md) · [构建环境及 ELF 指纹](validation/v045/environment.txt)

谱比较的两张坐标图和精确收敛出口在 reml.cpp，随机路径评估与采纳在 stochastic.cpp。两种 B 校准共用 calibrated_omics，预测可用性由 tune 在各折构核前确定。亲本缓存位于 PedigreeOperator 的拓扑遍历。[精确剖面](src/reml.cpp) · [随机比较](src/stochastic.cpp) · [B 校准](src/b_calibration.hpp) · [调参及输出](src/commands.cpp) · [缓存与亲缘计算](src/cache.cpp)

在 cpp 目录执行以下命令，每次指定新的构建和输出目录。审查重放需要 Python、NumPy 及 SciPy。官方独立矩阵比较另需 pandas。OLD、NEW 均为绝对路径。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S . -B build045 -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
srun -n1 -c4 --mem=4200M cmake --build build045 -j4
ctest --test-dir build045 -j2 --output-on-failure
bash validation/v045/replay.sh "$OLD" before "$ISOLATED_PROTOTYPE"
python3 tools/v045_reml.py "$OLD" "$NEW" before numeric
python3 tools/v045_peak_cost.py "$OLD" "$NEW" before/hidden peak-cost
python3 tools/v045_calibration.py "$NEW" before calibration
python3 tools/v045_assays.py "$NEW" before assay-check
python3 tools/v045_selection.py "$NEW" before prospective
python3 validation/v045/replay/candidate_environment.py "$NEW" "$PWD" reassignment
bash validation/v044/replay.sh "$NEW" previous
```

## 0.4.4 数值与 CV 验收

开工时本地与远端 cpp 均为 `b45012cdbcc7dc83580efd3152d1066195a45e80`，工作树干净。独立分支为 `dev/0.4.4`。在基线快照重新构建 Release，运行原 24 项 CTest 及附件的六个脚本，等位基因脚本另按指定 strict 参数重放。输出目录保留每个 fit 的完整结果和失败 stderr。[环境与指纹](validation/v044/environment.txt) · [基线原始摘要](validation/v044/before)

| 复验 | 基线现象 | 0.4.4 实测 |
|---|---|---|
| 等位基因翻转 | 原方法对分数插补剂量保留全部行作分母，但该剂量不进入整数基因型计数，p+q 可小于 1。12 SNP、每列 4 缺失的 B 模式第一名从 i43 变为 i41，最大移 13 位 | 同一观测掩码、翻转全部或随机部分位点，观测法相对独立 G 最大差 8.89×10⁻¹⁶；各 ID 最大 Δu、Δyhat 绝对值小于 1.06×10⁻¹⁰，非并列候选逆序数为 0 |
| 两个可行边界 | exact AI 迭代超限，随机 AI/EM 默认均接受 genetic-zero，ℓ=3.31068552，u 全零 | 默认及近边界起点的 exact 和随机路径选中 residual-zero，Vu≈23.60858290、Ve=0、ℓ≈3.63621474867。C1 与 C2 分别为 −.48992845、.05025140 |
| 普通折重编号 | 成员相同，额外额度 512 时分别完成 12、11 点并选不同权重 | 交换两个标签后，完成点集合和按 ID 的 u/yhat 完全一致：预算 0 为 10 点、(.5,.5)；预算 512 为 13 点、(.25,.5)。再打乱表型行并改为串行，最大预测差小于 8.3×10⁻¹² |
| 评分目标 | 直接拿原表型与 u 比较会受到固定截距影响；只在训练行缺失辅助真值也会失败 | 选择 yhat 后，加 100 前后均选 (.25,0)，RMSE=.891042679，15 个点与独立折外直接 GLS 最大差 <4×10⁻¹⁵。训练专属标签缺失得到相同结果 |
| Pearson | 真值放大到 1.5×10³⁰⁸ 时有效点同时被算成零，常量预测被计作数值失败 | 两列分别按二进制指数缩放、中心化并单位化。14 个有效点保持不同分数，原单位和极大单位均选 (1,0)，相关约 .129170388；原点恒定预测单列为 undefined_metric |

新 GRM 共享观测计数并使用 G=ZZ′/Σ2pq。插补前判定缺失率，恰好一半缺失时保留，全部缺失时剔除，所有保留位点的总分母为零时失败。G.shape 与哈希清单覆盖的 sources.tsv 记录方法，2-bit 字典复用相同的插补与中心值。测试覆盖预构建 A/G/O、cache dense/operator、f64/2bit、整数和分数插补、不同缺失率及两侧 PD 动作。legacy 为复现入口，仍可能有上述方向效应。[各掩码、翻转与后端](validation/v044/paired-alleles.tsv)

精确估参在可逆的训练协方差和误差对比谱上检验端点 KKT、解析尺度与内部剖面。当两个端点都满足单侧条件时，不再要求当前迭代刚好朝较高端点移动。随机路径在接受边界前也比较对侧，复用同序探针、真实残差检查和已有内部竞争检查。至多 64 个训练个体时可逐列认证小核的 Cholesky、条件与对比空间端点，再在共同探针下比较；较大的算子不物化整个核，利用正残差射线和再次减半残差时的似然变化评估近似。后者只能报告 approx-residual-floor 或精度不足；两次正则化的差异是敏感性计量。direct/profile 的正 λ 下限仍与真正零端点有微小差异。奇异核不认证残差零，另有真遗传零、旧多峰与不可识别测试。[全部 ID 参照误差与成本](validation/v044/face-errors.tsv) · [独立端点枚举及输出](validation/v044/after/replay_opposite_faces-summary.tsv)

普通折先按原始验证成员的有序 ID 集排序，训练、验证行也按 ID 排列；重复的等价成员集不会跨权重复用。外部表使用正整数作普通折名，0/1 仍保留时间切分约定。搜索表追加未尝试、最近失败与最近完成的折数，并保留累计尝试和成功次数。对 yhat-RMSE，阈值使用验证折内的中心化尺度；u 的相对 RMS 规则和 legacy 绝对阈值仍可使用。折均分等权，有效评分记录数按实际验证出现次数计，单类或空折与恒定预测、探针耗尽及求解失败分别诊断。[折重命名及行序对照](validation/v044/cvcheck-summary.tsv) · [独立 yhat-RMSE](validation/v044/paired-scores.tsv)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
srun -n1 -c2 --mem=2G cmake --build build -j2
srun -n1 -c2 --mem=1G ctest --test-dir build --output-on-failure
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash validation/v044/replay.sh "$OLD_FSBLUP" before
bash validation/v044/replay.sh "$RELEASE_FSBLUP" after
python3 tools/v044_audit.py "$OLD_FSBLUP" "$RELEASE_FSBLUP" before paired
python3 tools/v044_cvcheck.py "$RELEASE_FSBLUP" after cvcheck
```

直接解另跑了两种 PD 策略、三种缺失率、三种剂量编码。以同一份写出的 K 在 NumPy 独立重算 GLS，最大逐 ID 差为 1.12×10⁻¹⁵。翻转前后，B 模式条件计算和投影后 K 的最大元素差为 1.84×10⁻¹⁰，直接解最大 |Δu|、|Δyhat| 分别为 7.30×10⁻¹¹、7.64×10⁻¹¹。逆序统计排除原始育种值差 ≤10⁻⁸ 的候选对。[直接 GLS 与翻转误差](validation/v044/direct-gls-summary.tsv) · [50% 缺失及插补边界](validation/v044/edge-SNP-stats.tsv)

80 个训练个体的算子独立测试超过小核认证上限。AI 和 EM 均返回正的 Ve=1.2922×10⁻¹¹ 和 `approx-residual-floor`。相对独立 Ve=0 端点的 ℓ 误差为 −4.83×10⁻⁵，残差减半后的配对增益为 2.42×10⁻⁵。旋转特征基并将探针限为 2 时，两种算法都以精度不足退出。在另一个全部表型信号只占一个重复特征值子空间的压力例中，随机 AI 的平均信息秩为 1，返回可诊断的失败；EM 得到正残差下限。原始输入及两版输出见归档的 large-face 目录。另将奇异训练核 diag(0,1,2,4) 直接传给数值核心，绕过 CLI 的 jitter，四个估计路径均恢复了真实遗传零。[80 个体实测](validation/v044/floor-check-summary.tsv) · [奇异核结果](validation/v044/singular.tsv)

三批使用冻结提交独立构建。第一批 `599a9af` 和第二批 `d797cfd` 各运行 26 项 CTest，第三批 `038623c` 运行 27 项。每批分别使用 GCC Release、Clang ASan+UBSan（启用 LSan）、独立 Clang TSan 及 Valgrind Memcheck。[每批检测结果](validation/v044/batches.tsv) · [上一版六个重放的退出状态](validation/v044/previous-six.txt)

三次寿命测试均在同一进程内完成 1000 轮，各采样点保持 4 个 FD 和 1 个线程。最终批次预热后 RSS 从 20492 到 20800 KiB，活跃分配从 411440 到 416288 字节。独立 Memcheck 的直接、间接、可能丢失字节和错误上下文均为 0。每批的泄漏阳性准确捕获 79 字节，竞争阳性触发 TSan，阴性均正常退出。[资源时间序列](validation/v044/batch-3/lifetime.tsv) · [检测器对照](validation/v044/batch-3/controls/summary.tsv) · [Memcheck 寿命日志](validation/v044/batch-3/valgrind-lifetime.log)

开发中首次重放发现近边界 EM 未能及时转向较高端点，加入了起点比较。历史局部模式的旧多峰结果随后触发回归，普通内部起点保留原局部语义。另一次复用有旧对象的构建目录混合了两种 CacheIO 布局，Valgrind 在析构中定位到非法释放。正式版从独立的空目录重新配置、编译。对应失败日志和重新构建日志收在验证压缩包中。

在无 R 的 UBI 9 Minimal 根文件系统运行了发布 ELF，实测原始文件构核、缓存、随机与精确估参、并行选权以及真实不定矩阵投影。完整官方 age 示例的 A/G/O 规模为 1407/198/74。固定 (.2,.5) 时，修正 K 对 R Matrix 1.7-0 的最大元素差 5.98×10⁻¹⁴，相对 Frobenius 差 5.24×10⁻¹⁴；178 个参考和 20 个候选的全体最大 |Δu| 为 4.33×10⁻⁶，|Δyhat| 为 4.14×10⁻⁶，相同 λ 下独立 GLS 最大差 5.46×10⁻¹¹。相对于修正前、未加 jitter 的 K，投影结果的相对 Frobenius 改变量为 8.55090%。[官方逐项比较](validation/v044/official.json) · [隔离运行记录](validation/v044/clean-smoke.log)

以下命令从 cpp 目录执行，`OLD_FSBLUP` 与 `RELEASE_FSBLUP` 均取绝对路径，每次选择新的输出目录。审查脚本使用 Python、NumPy 及 SciPy。三批检测脚本在独立的 Slurm 作业中执行，寿命测试使用同一批的检测构建。

```bash
python3 tools/v044_edges.py "$RELEASE_FSBLUP" edges
python3 tools/v044_direct.py "$RELEASE_FSBLUP" before paired direct-gls
python3 tools/v044_floor.py "$RELEASE_FSBLUP" floor-check
python3 tools/v044_stochastic_panel.py "$RELEASE_FSBLUP" after stochastic-128
for sha in 599a9af d797cfd 038623c; do
    srun -n1 -c2 --mem=1850M bash validation/v043/batch.sh "audit-$sha" "$sha"
    srun -n1 -c2 --mem=512M bash validation/v043/lifetime.sh "audit-$sha"
done
bash validation/v043/replay.sh "$RELEASE_FSBLUP" previous-six
g++ -std=c++17 -O1 -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU \
    -Isrc -I.deps/include tools/v044_singular.cpp build/libfsblup_core.a -lopenblasp -lcrypto -pthread -o /tmp/fsblup044-singular
/tmp/fsblup044-singular
bash tools/package.sh "$PWD/build" dist
bash tools/clean-smoke.sh "$UBI9_ROOT" dist/fsblup-0.4.4-linux-x86_64-glibc2.34.tar.gz clean "$OFFICIAL_EXAMPLE" "$MASKED_PHENO"
```

## 0.4.3 审查重放

开发起点为远端 cpp 与本地共同的 `50169d0b0bfb971debfad0c4cba9df267075528e`，原工作树干净，独立分支 `dev/0.4.3`。修改前运行全部 22 项 Release CTest、解压并执行本次审查的六个公开 CLI 脚本。脚本完成与各个 fit 成功是不同的记录，原始目录中保留失败轨迹。[基线测试](validation/v043/before/baseline-ctest.log) · [程序、附件和输入指纹](validation/v043/fingerprints.txt)

**内部峰。** 0.4.2 会在较低的内部驻点停止，两个局部 score 和 logdet SE 均不足以说明已比较其他方差比。0.4.3 在通过原局部收敛判据后，对共用探针的剖面候选计算配对增益，比较 3.5 个标准误、深浅求积差和浮点误差。使用 Lanczos 的优势候选另经真实残差检查的 PCG 再比较。每次最多 17 个网格比值，局部内部重启最多两次；竞争者无法区分时增加探针，达到上限后留下精度诊断。训练不超过 128 行且误差对比维数不超过 32 并小于固定效应数时，可用小的对比压缩核低成本筛查其他似然盆地；所需空间计入求解预算。公开文件中的 `interior-challenger`、`higher-interior-restart` 和 `compared-interiors` 分别标记比较、重启和有限筛查完成。有限网格可能漏掉窄峰。

8 个训练和 2 个候选的反例，默认 AI 和 EM 在旧版均给 ℓ=−13.26684620、C1>C2。独立 SciPy 正交对比 profile 的较高峰为 ℓ=−12.41283843291，Vu≈0.02430509、Ve≈10.59433057，C1≈0.0014331594、C2≈0.067579024。新版从冷、热起点与不同探针种子核对全部 ID 的 u/yhat。[内部峰重放](validation/v043/after/replay_interior_modes.tsv)

**可识别性。** 先由 `tr(K)−tr(Q′KQ)` 与残差自由度取得候选标量，再检查投影后作用与标量恒等算子之间的偏差。小训练集逐列确认；较大核用投影方向筛查，证据不足时返回精度诊断。数值舍入内的标量采用非唯一的 λ=1 约定，接近标量但超过舍入级时给出近不可识别诊断。8 个全同胞样本的随机 EM 从耗尽 20000 次更新变为 0 次更新，报告可识别的组合而非两个独立信息来源。[全同胞结果](validation/v043/after/replay_identifiability.tsv)

**验证标签。** 默认 RMSE 尺度是各可评分折验证真值均方的等权平均的平方根。同一 ID 再次出现在验证折时按本折计入；从未参与评分的行不计入。全零则用同批验证行的性状 RMS，仍为零时取 1。全部 AUC 验证折单类时，搜索在构造候选前终止，输出 `no scorable fold`、0 次折拟合与 0 个非法核。精度预算异常在数值层抛出，评估和重试层按异常类型处理。训练专属辅助标签由 0 变为 400 的反例中，原先 31 点变 19 点；新版两次得到相同尺度、序列、停止原因和权重。[时间切分](validation/v043/after/replay_temporal_scale.tsv)

8+2 反例的 16 组起点、种子与求解后端补充运行均独立核对所有个体。连同原重放中的直接/精确对照，新版逐 ID 最大 |Δu| 小于 1.31×10⁻⁷，|Δyhat| 小于 1.17×10⁻⁷，|Δℓ| 小于 5.4×10⁻¹⁵。固定效应扩展反例、全同胞相邻可识别例、零边界与旧双峰分别回归。历史冻结的 R 嵌套搜索按 legacy 几何核对；新默认搜索另与独立枚举比较。[逐 ID 误差和比较成本](validation/v043/comparison-per-id.tsv) · [随机/时间/世代及两后端的尺度](validation/v043/validation-summary.tsv)

从 cpp 目录使用新输出目录执行下列命令。重放依赖 Python、NumPy 和 SciPy，发布程序本身独立于 Python 和 R。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
srun -n1 -c2 --mem=3G cmake --build build -j2
srun -n1 -c2 --mem=2G ctest --test-dir build --output-on-failure
srun -n1 -c2 --mem=1G bash validation/v043/replay.sh "$OLD_FSBLUP" before
srun -n1 -c2 --mem=1G bash validation/v043/replay.sh "$RELEASE_FSBLUP" after
sbatch -n1 -c2 --mem=3G validation/v043/batch.sh new-audit "$(git rev-parse HEAD)"
```

### 逐批工程验收与发布状态

每批从独立 Git 快照构建，分开运行 Release、ASan+UBSan（开启 LSan）、独立 TSan 和 Valgrind Memcheck 全套 CTest。第一批四套各通过 23 项，之后各批及最终快照四套各通过 24 项。每批另运行干净、故意泄漏 79 B 与故意数据竞争的对照，以及预热后 1000 轮同进程寿命测试。最终起末均为 4 个 FD、1 个线程；RSS 从 20640 到 20864 KiB，末次活跃分配 414288 B。独立 Memcheck 寿命进程直接、间接及可能丢失均为 0 B，退出时可达 165818 B。系统 BLAS 使用发行版库。[逐批汇总](validation/v043/batches.tsv) · [对应提交](validation/v043/revisions.tsv) · [最终控制结果与原始测试日志](validation/v043/batches/bfinal)

开发期在仍有编译任务的共享增量目录中更新头文件，曾出现非法指针及缓存测试进程异常。正式验证改为各提交独立解包、独立构建，这些异常未在独立快照复现。原始记录包保留开发期错误日志。配对耗时表导出器也修正了旧版缺少新增计量列时的 KeyError，最终表来自修正后完整重跑。仓库表格在末列为空时可用引号表示，原始包保留输出字节。

x86_64 Linux 发布 ELF 指纹为 `c7f1d0f2696fe4d116e55d7ce32cc59339b1ee22031f894bab1e01908d554aff`。在无 R 的只读 UBI 9 Minimal、glibc 2.34 环境实际执行了 nearPD、缓存拟合与官方 1407 个体 C 模式示例；相对独立 Matrix 参照的修正 K 最大元素差 5.98×10⁻¹⁴，同 λ 下独立 GLS 最大差 5.46×10⁻¹¹。[官方对照](validation/v043/official.json)

## 0.4.2 数值与工程验收

开发分支起点与开工时远程 cpp 均为 `80a56ba6ad025d6dbdcd638b6efc6acae63b3851`。在更改源码前，用该提交的 Release 二进制执行审查包的全部五个脚本与原有 16 项 CTest。脚本成功运行时也会报告所调用 fsblup 的非零退出码。仓库对照表用引号标识末列空字段，交付的原始记录压缩包保留脚本输出字节。[环境与指纹](validation/v042/before/environment.txt) · [原始重放输出](validation/v042/before) · [修复后重放](validation/v042/after)

| 审查项 | 0.4.1 实测与根因 | 0.4.2 实测 |
|---|---|---|
| 8 个体随机 AI/EM | 零边界的单侧 score 合法，当前迭代似然也较低，导致直接接受 Vu=0、ℓ=−9.956007607 和所有 u=0 | 两种估计器从默认起点均到达 Vu≈1.01107841、Ve≈0.82705631、ℓ=−9.19651386833。不同探针种子、32 探针及指定内部起点都与独立误差对比 profile 和对角 GLS 一致 |
| 精确 AI/EM 极小遗传方差起点 | 精化后只保留多峰重启条件，单峰例耗尽迭代 | 当有 KKT 边界、当前起点不优于该边界且单一精化峰更高时，使用这个峰重新开始。两种方法均达到同一内部解 |
| 满秩设计换基 | [1,x,x+10⁻⁷z] 的条件数约为 2×10⁷，原归一化列直接进入 GLS 法方程，导致 PCG 错报病态 | 训练矩阵先中心化及尺度平衡，再作经济型 QR。对小三角因子的奇异值使用 `n_train × ε × σ_max` 判秩，验证及候选行解相同三角系统，原单位系数经逆变换还原。direct、PCG、固定 λ 和 AI 的训练及候选预测通过等价性断言 |
| RMSE 单位 | 同乘 0.001 后，绝对停止阈值使访问数 27→19，权重变为 (.375,.125) | 对 1、0.001、1000，均访问 27 点并选 (.4375,.1875)。另一个原始缓存交叉验证了 dense/operator、PCG/direct 与两种并行策略的全部 24 种配置 |
| 流式候选工作区 | 并发估算为每层预留固定 2048 行，40 个体、4096 SNP 在 32 MiB 下甚至不能启动一个工作者 | 同一输入、折表和预算下，blas/1、weights/1、weights/2 均完成搜索并得到相同的预测及选择 |
| B 模式稀疏预测 | 每次训练或交叉乘法嵌入全群并扫描全部基因型行 | 将校准后 G 表为原始 G、组学子集的对角扰动和一次校准的低秩修正，复用索引化训练与交叉算子；实测见性能报告 |

在另一个保留候选行且固定效应系数非零的设计中，换基前后 PCG/AI 的最大 Δu、Δyhat 绝对值为 8.91×10⁻⁹、1.60×10⁻⁸，direct/profile 对照为 1.15×10⁻⁷、1.23×10⁻⁷。原始 w 系数为 2×10⁷，恢复值的绝对误差为 .01751，相对误差为 8.76×10⁻¹⁰。[系数与候选预测](validation/v042/equivalent-design.tsv)

边界搜索在核对角均值附近取 17 个对数等距方差比。沿每条射线解析优化总尺度，使用同一组 SLQ 规则和经真实残差检查的系统求解计算限制似然差。比较计入配对标准误的 3.5 倍及深浅求积差；无法分辨时增加共同探针，达到上限后留下精度失败轨迹。有限网格与蒙特卡洛误差估计均有分辨率限制。随机残差面仍报告 `approx-residual-floor`。小规模疑似标量恒等核逐列经算子确认，精确路径仍使用正交误差谱。8 个体默认 AI/EM 均为 17 个挑战点额外执行了 85 次算子应用；总应用数分别为 748/3175。36 项非对角随机重复试验包括两种方法、两种规模和三个探针种子。[独立参照与逐 ID 误差](validation/v042/face.tsv) · [逐 ID 与独立 GLS 对照](validation/v042/face-predictions.tsv) · [随机误差校准](validation/v042/stochastic.tsv)

在 cpp 目录执行，输出路径需为新目录。重放脚本使用 Python、NumPy 和 SciPy。程序运行期间独立于 Python 与 R。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
srun -n1 -c8 --mem=12G cmake --build build -j8
srun -n1 -c4 --mem=5G ctest --test-dir build --output-on-failure
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 -c4 --mem=5G bash validation/v042/replay.sh "$OLD_FSBLUP" before
srun -n1 -c4 --mem=5G bash validation/v042/replay.sh build/fsblup after
python3 tools/v042_numeric.py "$OLD_FSBLUP" build/fsblup numerical-replay
srun -n1 -c4 --mem=4G build/repeat_test 1000
srun -n1 -c4 --mem=8G bash validation/v042/debug.sh new-debug
```

### 0.4.2 调试、资源与发布

22 项 CTest 在 Release、Clang ASan+UBSan 且开启 LSan、独立 TSan、Valgrind Memcheck 下分别通过。阳性对照发现 79 B 泄漏和真实数据竞争，阴性对照以零退出。另在同一进程预热后执行 1000 轮，覆盖构核、PCG、AI/EM、随机内部峰重启、并行缓存 CV、带重试的真实 CLI 搜索失败和输出异常。起末均为 4 个 FD、1 个线程，RSS 从 16564 至 16720 KiB，末 200 轮各采样点的活跃分配均为 393968 B。Memcheck 独立运行寿命程序时直接、间接及可能丢失均为 0 B，退出时可达 165818 B。TSan 覆盖项目代码，系统 OpenBLAS 使用发行版二进制。[Release](validation/v042/release.log) · [ASan/UBSan/LSan](validation/v042/asan.log) · [TSan](validation/v042/tsan.log) · [Memcheck](validation/v042/memcheck.log) · [对照](validation/v042/controls.tsv) · [寿命采样](validation/v042/lifetime.tsv) · [退出分配](validation/v042/mem-lifetime.log)

独立 Memcheck 运行暴露了极端 RMS 对长双精度指数范围的依赖。最终算法逐项分离二进制指数，即使在检测器的浮点仿真下，10⁻²⁰⁰ 与 10²⁰⁰ 两端也通过尺度断言。流式规划测试读取完整 stderr 时为 Memcheck 的可达分配报告放宽了 Python CSV 的单字段长度上限；检测器错误仍由独立退出码与 sentinel 检查。新测试还用相同 f64 特征分别构造 v1/v2/v3 清单，通过公开 fit 验证预测逐字节相同。

Linux x86_64 发布程序在无 R 的 UBI 9 Minimal、glibc 2.34 根文件系统中运行了实际 nearPD、嵌套搜索、缓存估参及官方 C 模式 age 示例。与锁定的 Matrix 1.7-0、rrBLUP 4.6.3 独立参照比较，1407 阶修正 K 的最大绝对差为 5.98×10⁻¹⁴，相对 Frobenius 差为 5.24×10⁻¹⁴，178 训练及 20 留出个体在同 λ 下与独立 GLS 的最大差小于 10⁻¹⁰。[隔离运行](validation/v042/clean-smoke.log) · [逐项数值结果](validation/v042/official.json)

正式发布二进制已完成 50000 SNP、120000 参考、30000 候选的完整两折多权重 CV 与全群拟合。每一折独立估参，19 个候选中 10 个完成两折。全部 150000 行预测与 0.4.1 基线记录逐字节一致。[完整宽作业验证](PERFORMANCE.md) · [候选失败与重试费用](validation/v042/wide-search.tsv)

## 0.4.1 数值回归

2026-11-27 开工时本地与远程 cpp 均为 `f21497f82830e01a465fa6b539b89f825a63284a`，工作树干净。旧版 14 项 CTest 全部通过。工作区没有 `FSBLUP_0.4.0_cpp_audit_and_replay.zip`，解析例按规划给定谱重建，其余使用仓库原始数据或种子固定的模拟数据。[旧版基线](validation/v041/baseline.log)

| 复验 | 0.4.0 现象与原因 | 0.4.1 实测 |
|---|---|---|
| 8 个参考，1 个候选，表型增加 10⁶x | 用原始表型尺度初始化，绝对梯度过小，两种方法第 0 轮均返回 Vu=Ve=571428571432 | AI 的 Vu/Ve 为 1.99999999996 / 1.00000000006，EM 为 1.99999999910 / 1.00000000244。两者 ℓ=−8.90701477885 |
| 4 个参考，请求 Vu=Ve=10¹² | 两种方法原地收敛，ℓ=−43.14713 | 保持初始比值，实际均从 1.65555556 起步，AI 4 次、EM 1962 次更新，ℓ=−3.95263739 |
| 平移、缩放、调换固定列顺序 | 协变量加 20000 或乘 10⁸使 GLS 法方程报病态 | 按训练折平衡设计并还原系数，检查了训练和候选逐 ID 的 u/yhat、表型增加 Xc 后的系数和平移量 |
| 双峰 | 单一起点停在 λ≈0.74738943、ℓ=−8.50633779 | 校验剖面局部区间与单侧 KKT 边界，AI/EM 最终 λ≈0.005105209、ℓ=−7.41302154006。选择后的更新分别为 3/50 |
| 2-bit 元数据、稀疏预测、不同预算的选权 | 整表加载、全群特征回读、证书限制改变可评分点 | 逐行解码字典、按输出 ID 做交叉乘法、参考与全群逐点认证，见性能表 |
| 固定权重 PCG 超限 | 工作目录清理时丢失内部日志和轨迹 | 测试核对退出码、stderr、目录内日志、失败摘要及成功模型文件缺席。磁盘短写和 /dev/full flush 另有测试 |
| 大尺度组学与小差值 | 未缩放平方和可溢出；在大偏移上直接更新均值会损失小差值 | build/prepare 共用偏移、二进制缩放与标准化。24 个体的 2i 和 10²⁰⁰i 核差 <10⁻¹²，预测差 <10⁻¹⁰。三组值的 SD 与 √(64/23) 相差 <10⁻¹⁴ |

解析例使用不含 −df·log(2π)/2 的正交误差对比似然，输入核在 CLI 扰动前减去 10⁻⁶I。EM 保留自身的方差更新式和迭代上限。精确内点同时检查无量纲 score、似然变化及 |yᵀPy/df−1|。对数比值的有限网格用于发现可分辨的竞争峰，不能证明任意连续谱上已找到全部峰。随机迹在两种训练规模、三组数据种子、三个探针种子和两种估计器的 36 项试验中全部完成，最大 |log λ 误差| 为 0.01053，最大相对预测 RMSE 为 0.00766。[旧版逐例输出](validation/v041/before.tsv) · [修复结果](validation/v041/after.tsv) · [随机迹](validation/v041/samples.tsv)

官方模式 C 用 R 4.4.1、Matrix 1.7-0 和 rrBLUP 4.6.3 重新计算，顺序与遮蔽保持一致。1407 个体核在一次扰动后投影 2 轮，投影量相对扰动后输入为 8.5508902542%。C++ 修正核相对 R 修正核的最大元素差为 5.98×10⁻¹⁴，相对 Frobenius 差为 5.23×10⁻¹⁴。178 个训练和 20 个留出个体的全体最大 u/yhat 差分别为 4.33×10⁻⁶ / 4.14×10⁻⁶（AI）和 4.71×10⁻⁶ / 4.50×10⁻⁶（EM）。20 个候选的排序全部一致。独立 GLS 使用相同 C++ λ 时最大差为 5.46×10⁻¹¹。[矩阵和分量误差](validation/v041/official.json) · [五种方法](validation/v041/official.tsv)

在 cpp 目录运行以下命令。旧版可从指定基线单独构建，复验脚本使用新目录。官方例重建需要上述 R 包，运行交付的 fsblup 二进制只需 Linux。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
srun -n1 -c4 --mem=8G cmake --build build -j4
srun -n1 -c4 --mem=6G ctest --test-dir build --output-on-failure
srun -n1 -c4 --mem=6G bash validation/v041/replay.sh build/fsblup /path/to/0.4.0/fsblup new-results /path/to/official-example
srun -n1 -c4 --mem=4G env OPENBLAS_NUM_THREADS=1 build/repeat_test 1000
```

0.4.0 的 PCG、AI/EM、随机迹误差、特征缓存与 Slurm 大群体记录见 [PCG 开发与验收报告](PCG.md)。下文保留之前发布版的实测基线。

0.3.0 已以 d3ba237 为基线复验官方 178/20 模型、候选排名和嵌套逐折评分，并完成并行、内存和 glibc 2.34 验收。[0.3.0 性能与严格调试报告](PERFORMANCE.md)

2026-11-26，基线 `babc8ea221664412de7deca3cdb72833d61f018a`。开发开始时上游 main 与该提交相同。主实现和参考来自仓库 `R/FSBLUP.R`，用户输入类型依据 README.md。DESCRIPTION 声明 GPL (>=3)。`renv.lock` 固定 R 4.4.1、rrBLUP 4.6.3、AGHmatrix 2.1.4、Matrix 1.7-0。已在独立目录构建 R 4.4.1 与 Matrix 1.7-0，生成脚本启动时检查四个实际版本。`R CMD build` 和 `R CMD INSTALL` 均已通过。科学来源为论文公式 3、7、Materials and methods 及补充推导。[基线源码](https://github.com/Xueyh1/FSBLUP/blob/babc8ea221664412de7deca3cdb72833d61f018a/R/FSBLUP.R) · [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12888590/) · [Additional file 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888590.1/13059_2026_3931_MOESM3_ESM.pdf) · [论文归档](https://doi.org/10.5281/zenodo.17760713)

## 覆盖与数值定义

**全覆盖。** 三个集合相同，按 A 的 ID 排列。原始融合矩阵为 (1−α−β)A+βG+αO。先检验实质非对称，容差为 1e-10 × max(1,max|Kij|)。容差内两轴取平均。默认 strict 对融合原矩阵先试 Cholesky；失败时计算最小特征值，低于 −64 ε n max(1,max|λᵢ|) 即判无效。允许合法半正定与舍入级负特征值，保留 `raw` 并在交给求解器的 K 上统一加 1e-6 I，无投影。`fusion.tsv` 记录分块与全局扰动。R 的 `adj_pos`（206–215 行）先加扰动再尝试 Cholesky，还可走 nearPD。

**组学子集 B。** 对应 `BB000`（256–291 行）。S 为有 O 的个体，U 为其余个体。默认通过 Cholesky 的块用 B=G_SS+1e-6 I；nearPD 策略触发投影时用修正后的 B。令 d 为平均对角线，m 为全矩阵元素均值。斜率 w=(m(B)−d(B))/(m(O)−d(O))，截距 v=d(O)−w d(B)。校准量 wO+v 的截距作用于所有元素。T=α(wO+v)+(1−α)B。用三角求解得到 L=G_US B⁻¹。填 H_SS=T、H_US=LT、H_UU=G_UU+L(T−B)L′，另一块按转置填。K_raw=(1−β)A+βH/d(H)。α=0 时直接取 T=B。固定 α=.2、β=.5 的 `B_base/B_cal/B_T/B_H/B_K` 记录逐步参考。子集核夹具 Ob 在原始 O 子块上加单位阵以构造可识别、稳定的校准用例。测试还对参考子集重算 B_Kref，验证它与全体先融合再截取确有差异。

**严格嵌套 C。** 公式 3 的第 3 组为空。1=A\\G，2=G\\O，4=O，全用原始 A 的相应行列。令 C=αO₄₄+βG₄₄+(1−α−β)A₄₄，Rᵢⱼ=Aᵢⱼ Aⱼⱼ⁻¹，用分解求解。以下六块与其转置完全定义生产矩阵，融合后做同样的协方差有效性检查。

| 块 | K_raw |
|---|---|
| 11 | A₁₁+R₁₄(C−A₄₄)R₁₄′ |
| 12 | R₁₂G₂₂ |
| 14 | R₁₄C |
| 22 | G₂₂ |
| 24 | R₂₄C |
| 44 | C |

G₂₂ 与 G₄₄ 来自原始基因组矩阵，O₄₄ 来自原始组学。公式 3 的这些块没有 BB000 的仿射校准或平均对角线归一化。α=0 消去共同观测块中的 O，组 2 保留 G₂₂。R 脚本独立逐元素构建 6 个体参考。固定 A/G/ID，改变 O 的一个对角和一个非对角元素，核的 11/14/24/44 块按公式响应，12 与 22 保持原值，α=0 时两次结果相同。`C_legacy.tsv` 保存旧 `CC000` 的输出，生成时严格验证相同扰动使旧版输出逐元素完全相同。R 第 315、317 行覆盖 M3，第 336 行再读取覆盖结果。

覆盖由完整输入的集合决定。组 1 为空且有组 2 时采用已验证的 B 规则。仅组 4 时采用全覆盖规则。G=O 且为 A 的真子集、O 不属于 G 的个体、A 外个体、空层均不开放融合。调参限制到参考群后若丢失区分原覆盖所需的组，报告无法辨识权重。固定权重产生实质不定协方差时返回错误。自动调参依参考群评分和既定并列规则逐个检查全体融合，直至找到可行权重或已评估的合格点耗尽。后一种情形返回错误，并保留各点的全群诊断。可另行准备已核实的共同覆盖矩阵开展同组分析，这会改变分析群体。

**原始核。** A 按亲本拓扑序递推。G 遵循 AGHmatrix 2.1.4 的 diploid VanRaden 默认分支与 Mcheck。保留缺失比例 ≤0.5 的位点，在位点内用观察剂量均值插补。插补后 p=(2n₂+n₁)/(2n)，q=(2n₀+n₁)/(2n)，整数基因型按完全相等计数。非整数插补值进入中心化剂量，不计入这些基因型计数，因此 q 可与 1−p 不同。分母为 2Σpq。所有位点均被过滤或分母为零时显式报错。O 先补零，FPKM 再删低于 0.1 的样本占比至少 95% 的列，去常数列，用样本标准差标准化，每层全部样本共同参与，O=WW′/保留列数。`Omatrix`（684–705 行）中负空索引和单列降维在 C++ 端按实际保留集合处理。测试覆盖零列需过滤、恰好 95%、仅余一列、全部丢弃。

**REML 与权重。** 每个权重和训练掩码独立拟合。在 X_T 的正交补 Q 中，令 d 为 Q′K_TT Q 的特征值，z 为按其特征向量变换的 Q′y。目标为 df log[Σ z²/(d+λ)/df]+Σ log(d+λ)，df=n_T−rank(X_T)。这是省去与 λ 无关常数的负二倍限制对数似然。对 λ∈[1e−9,1e9] 在对数轴取 64 个区间，细化采样到的局部极小点并比较两端；整段不可辨时报告状态并取 λ=1。最后用 Cholesky 白化求 GLS，u=K_*T (K_TT+λI)⁻¹(y_T−X_T b)，yhat=Xb+u。固定 λ 的核心入口也用于直接代数验收。

初始网格每轴 0、.25、.5、.75、1，单纯形内共 15 点。先按 α 再按 β 升序，差 ≤1e−12 保留最先评估点。每次从目前最佳点评估 (α±h,β±h) 四角，初始 h=.125，每轮减半，默认允许越出单纯形，总轴向位移小于 .25。`--strict-simplex` 全程限制。去重，始终保留最好合格点，改善小于 1e−4 或达到 10 轮停止。手算测试在 (.375,.375) 的平方距离上达到零。R 的 GridSearch（59 行起）走整个方格，Bisection（119 行起）步长和保优策略不同，顶层 constrain_weights 没有透传；这套确定性局部细化也是本项目对论文算法的具体取舍。

旧 `cv.cal_ab` 的 K 按表型对齐被注释（约 450 行），`tv.cal_ab` 在 529 行附近显式对齐；最终调用在 830 行遗漏 X。行 465/539/830 的 `tryCatch(error={...})` 在此 R 版本会先求值处理器表达式，对成功输入也会多求解一次、额外加扰动。脚本记录实际两次调用并验证两次所用 K 一致，存为 `legacy_solver_K.tsv`。固定 K、截距、共同 ID 顺序用于该历史对照。修复后的固定效应使用明确传 X 的 mixed.solve 参考。另用 R 原入口执行 25 个初始点及最多两轮细化，保存每个已评估点的分数和最终 u（legacy_search、legacy_search_u）。R 用按重复编号设种子的有放回折标签；跨语言比较共享提交的折表。R 用 which.max 选择 RMSE，旧 AUC 对并列依赖顺序；C++ 分别采用最小化与平均秩。

## 数值验收

在 cpp 目录执行 `ctest --test-dir build -V`。日常测试直接读取 `tests/data`。重新生成时在上述锁定版本的库路径下执行 `OPENBLAS_NUM_THREADS=1 Rscript --vanilla tests/generate.R`。脚本另存 LL 及其省略常数后的目标用于核对。以下“最大误差”为绝对值，混合判据为 atol+rtol×|参考值|。

| 输入与比较层级 | 最大误差或结果 | 坐标 / 判据 |
|---|---:|---|
| 24 个体原始 A/G/O | 0 / 4.89e−15 / 5.11e−15 | G 020,020；O 013,013；atol 1e−8，rtol 1e−7 |
| 全覆盖 α=.2 β=.5 原始 / 最终 K | 6.88e−15 / 7.11e−15 | 008,008；三个端点最大 2.23e−16 |
| B 最终 K 与 R CombineMat | 1.82e−12 | 008,007；atol 1e−8，rtol 1e−7 |
| C 原矩阵与公式 3 的独立参考 | 3.33e−15 | 001,001；另测组学扰动与零权重 |
| λ=.7，截距、年龄与 herd，b/u 对显式 GLS | u 3.67e−15 | 017；b 和 u 绝对容差 1e−8 |
| 20 个参考、4 个 NA，REML 的 u/yhat | 3.26e−6 | 016/u；atol=rtol=1e−5 |
| 同例 Vu、Ve、λ 对 mixed.solve | 1.74e−6 / 1.61e−6 / 6.64e−6 | R 的 λ=1.3847765965；目标值差 <1e−8 |
| 固定 4 折、15 个候选、60 个 RMSE | 7.80e−5 | α=.5 β=0，折 2；对 rrBLUP 绝对容差 1e−4 |
| 同折独立 Cholesky 限制似然核查 | RMSE 差 <1e−8 | 直接解 λ=1e−9，RMSE 1.2405674795 |
| 固定折表端到端搜索 | α=0，β=.25，调参 RMSE=1.4289268061 | 次优合格点 1.4509591279，随机折导出后回读轨迹完全一致 |

最大逐折差来自边界。rrBLUP 在 λ 原尺度用 R optimize 默认精度，得到 λ=6.8200e−5、目标 8.446344705；独立 R Cholesky 参考在下界的目标为 8.446198844。测试分别比较软件基线和直接解，避免将边界优化精度当作 ID/评分误差。额外覆盖包括两轴及表型独立置换、前导零、秩退化、AUC 并列与单类折、非法覆盖、半正定端点、不定核、内存限额、时间验证和无有效分数。固定真值的不可评分折对所有权重共同排除。

## nearPD 0.2.0 验收

2026-11-26 在本机 Slurm 节点复验。初始 HEAD 和远程 cpp 均为 `cff637f2da8c50f7d072dddca10344cf0bb7e4cd`，工作树干净。附件 SHA-256 为 `1718d693cb3a738b1c2873779585a674db6324534337bb043298125d1b4d55c9`，校验包内清单，执行 `git apply --check` 后仅应用 from_cff637f。下列结果来自本机重新生成的参考和实际运行。

### 实现与覆盖

CRAN Matrix 1.7-0 的 R/nearPD.R 使用 Dykstra 残差 R=Y−D，在 PSD 投影后以 X−R 更新 D。C++ 按严格大于 eig.tol×最大特征值筛选谱分量；以 ‖Y−X‖∞ / ‖Y‖∞ 为相对变化，矩阵无穷范数按最大绝对行和计算，该比值不超过 conv.tol 时收敛。阈值分别为 1e−6、1e−7，最多 100 次。最后以 posd.tol=1e−8 乘投影后最大特征值的绝对值设下限，按 PSD 投影后的对角元素（至少为该下限）对结果做对角缩放。CLI 采用协方差选项 corr=FALSE、keepDiag=FALSE。移植文件保留原作者、GPL-2.0-or-later 许可和源码位置。[Matrix 1.7-0 原始实现](https://github.com/cran/Matrix/blob/1.7-0/R/nearPD.R)

默认 strict 检查原核。显式 nearPD 仅在加过一次 1e−6 I 的块 S 仍无法 Cholesky 时投影。结果必须有限、收敛且再次通过 Cholesky。B 中参与传播的 Gss 和最终 K 分别处理。C 的 A22/A44 使用原始系谱条件块，分解失败报告块名。参考和全群各自持有与 ID 顺序绑定的融合计划，C 的索引、条件回归系数及与权重无关的 12 块可跨权重复用；最终选择的全群核直接交给 fit。每个权重在参考群中只融合一次，各折分别在自己的训练集估计方差比。

Release 用 GCC 11.5，ASan+UBSan 用 Clang 22.1.8，开启 leak detection 和遇错停止。两种构建的 6 项离线 CTest 均通过。12 个核心用例以本机 Matrix 1.7-0 重建，涵盖迭代上限、非对称、缩放、谱阈值与对角约束。CLI 用例还检查无需投影的单次扰动、无正谱、全群才需投影的选权、B 的 Gss、C 的奇异条件块和按 ID 对齐的独立 GLS。

### 官方完整示例

样本集合为 A=1407、G=198、O=74。R 4.4.1、Matrix 1.7-0、rrBLUP 4.6.3；R 与 C++ 使用 OpenBLAS 0.3.29 单线程。R 按生产模式 C 的六个分块独立重建原始核，先加 1e−6 I，再调用 Matrix::nearPD。预测比较使用输出核中相同的 198 个表型 ID，与上游旧 CC000 的算法区别见前文。

固定 α=.2、β=.5 时，原始最小特征值 −4.02844463312647，修正后为 2.45676193e−7。投影收敛于第 2 次迭代。以 S 为基准，‖P−S‖F 为 6.682462755887，相对修正为 **8.550890254%**，最大元素改变量 0.226128530225。计入对角扰动、直接与 K_raw 比较时，相对量为 8.550896333%，最大元素改变量 0.226129530225。[分块诊断](validation/nearpd/official-pd.tsv)

| 独立 R 与 C++ 的比较量 | 实测差异 |
|---|---:|
| 原始 K 最大绝对差 | 6.66e−16 |
| 修正 K 最大逐元素绝对差 | 5.94e−14（X805，X810） |
| 修正 K 相对 Frobenius 差，以 R 修正 K 为分母 | 5.24e−14 |
| 全部 198 个体 max abs Δu / Δyhat | 4.868e−6 / 4.654e−6 |
| 20 候选 max abs Δu / Δyhat | 4.868e−6 / 4.643e−6 |
| 固定 R 的 λ，在 C++ 核独立解 GLS，对 R 的 u / yhat | 2.86e−13 / 2.87e−13 |
| 固定 C++ 的 λ，独立 GLS 对 CLI 的 u/yhat，二者最大值 | 1.51e−14 |

| 参数 | C++ | R | 绝对差 |
|---|---:|---:|---:|
| Vu | 41.02977435 | 41.02974791 | 2.6434e−5 |
| Ve | 180.29668768 | 180.29670786 | 2.0180e−5 |
| λ | 4.394289039 | 4.394292362 | 3.3229e−6 |
| 截距 | 1.679963962 | 1.679963737 | 2.2533e−7 |

按原表型顺序从第 1 行开始每 10 行遮蔽 age，保留 178 个参考和 20 个候选。另将这 20 个体的 yhat 与被遮蔽的原始 age 比较，RMSE=11.56783、Pearson=0.19580；这是该次固定留出的描述性表现。[完整数值对照](validation/nearpd/official-comparison.json)

**15 个固定权重。** 在完整官方矩阵上单独拟合初始单纯形各点，15/15 均投影且在第 2 次迭代收敛。相对修正量范围为 8.55294%（.25,.5）至 8.83149%（0,0）。每个点的原始/修正最小特征值、绝对/相对 Frobenius 量及最大元素变化均已保存。原始 age 自动选权时参考群 A=198、G=198、O=74，缺少仅有系谱的组，因而报告覆盖退化。固定 .2/.5 的 strict 路径也已单独复验，拒绝最小特征值约 −4.028445 的完整核。[逐点修正表](validation/nearpd/official-grid.tsv) · [官方 age 调参诊断](validation/nearpd/official-age-auto.txt)

**可识别嵌套搜索。** 另一套 30 个体的合成输入保留 27 个参考，其中仅系谱、有系谱和基因型、三层共同观测三组分别为 7、8、12 个体。固定 3 折，三个源核的两轴分别换序。R 对参考子集重建 K、投影并用显式 GLS 剖面似然逐折优化；另在全群重建选定核。C++ 和 R 均选出 (.75,.25)。C++ 三折 RMSE 约 1.178610、1.387564、1.269387，均值 **1.278520593**。15 个初始点及 3 个细化点的各折及均值对 R 的最大差 1.58e−8，选定全群 K 最大差 1.51e−14。score 列均为参考群调参分数。这个结果与官方全群固定权重的修正表分别报告。[逐折搜索与全群检查](validation/nearpd/nested-search.tsv) · [独立 R 参考](tests/nested/scores.tsv)

### 性能复核

Slurm 单任务，Intel Xeon Silver 4216，LP64 OpenBLAS pthread 0.3.29，`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 --threads 1`。每个场景先预热一次，取后三次的中位数。表中阶段及总量为 fsblup 记录的墙钟秒，总量含其余元数据输出，RSS 单位为 KiB。完整快速路径使用相同 ID 和维度，G/O 替换为原始 A 的相应主子矩阵。投影路径使用原始官方 G/O。15 权重为 15 个独立固定 fit 的阶段时间之和，各批取最大进程 RSS；此处仅输出预测和诊断。

| 版本与场景 | 读取 s | 搜索 s | 最终融合 s | 写核 s | REML/BLUP s | 总 s | 峰值 KiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| 补丁原版，同维度仅扰动 | 0.32922 | — | 0.12988 | 2.5441 | 0.0069538 | 3.0063 | 80440 |
| 补丁原版，完整官方，固定 .2/.5 | 0.32885 | — | 3.8797 | 2.5967 | 0.0073802 | 6.8125 | 218756 |
| 补丁原版，完整官方，15 个固定权重 | 4.8585 | — | 57.564 | — | 0.11441 | 62.579 | 218996 |
| 补丁原版，30 个体，嵌套搜索 | 0.00088554 | 0.024174 | 0.0012522 | 0.0015468 | 0.00034784 | 0.028627 | 11456 |
| 复用后，同维度仅扰动 | 0.33133 | — | 0.13172 | 2.5562 | 0.0069599 | 3.0298 | 82784 |
| 复用后，完整官方，固定 .2/.5 | 0.33082 | — | 3.8956 | 2.6354 | 0.0074046 | 6.8705 | 221320 |
| 复用后，完整官方，15 个固定权重 | 4.938 | — | 58.046 | — | 0.1148 | 63.144 | 221308 |
| 复用后，30 个体，嵌套搜索 | 0.0008757 | 0.021279 | 0.0012568 | 0.0017488 | 0.00034737 | 0.026037 | 11452 |

复用仅发生在同一个进程、同一 ID 集合。30 个体搜索阶段的中位数从 0.02417 s 到 0.02128 s。完整官方单次 fit 的时间主要在谱分解和 TSV 输出。保留条件块使固定 .2/.5 的峰值 RSS 增加 2,564 KiB；单次总时间中位数由 6.81 s 变为 6.87 s。计时来自共享计算节点。复用前后使用相同输入、相同折表和独立 R 参考；官方 .2/.5 的 K_raw、K、模型和预测文件逐字节相同。已通过 Cholesky 的块跳过特征分解，参考群候选跳过仅用于最终诊断的修正后最小特征值求解。[预热与各次实测](validation/nearpd/timings.tsv)

### 复现命令

在 cpp 目录使用 README 的 Release 构建命令。下面的 R 解释器须能加载指定版本的 Matrix 与 rrBLUP。官方对照脚本另外使用 NumPy 和 pandas。运行目录须为新目录。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
cmake -S . -B build-san -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER=clang++ \
  -DARMADILLO_INCLUDE_DIR="$PWD/.deps/usr/include" -DBUILD_TESTING=ON \
  '-DCMAKE_CXX_FLAGS_DEBUG=-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all'
srun -n1 -c4 --mem=8G cmake --build build-san -j4
srun -n1 -c1 --mem=3G ctest --test-dir build-san --output-on-failure
srun -n1 -c1 --mem=2G ctest --test-dir build --output-on-failure

Rscript --vanilla tests/nearpd_generate.R tests/nearpd_cases.tsv
Rscript --vanilla tests/nearpd_nested.R tests/nested
d=example-input
srun -n1 -c1 --mem=3G Rscript --vanilla tools/nearpd_official.R "$d" nearpd-R
args=(--A "$d/test_matA.csv" --G "$d/test_matG.csv" --O "$d/test_matO.csv" --id id --trait age)
srun -n1 -c1 --mem=3G build/fsblup fit "${args[@]}" --pheno nearpd-R/masked.tsv \
  --alpha .2 --beta .5 --pd-policy nearPD --threads 1 --write-k --out nearpd-fixed
python3 tools/nearpd_compare.py nearpd-R nearpd-fixed
for scenario in official grid nested; do
  srun -n1 -c1 --mem=3G python3 tools/nearpd_bench.py build/fsblup "$d" nearpd-R/masked.tsv \
    "bench-$scenario" --scenario "$scenario" --nested tests/nested
done
# 此诊断命令按预期以非零状态退出，并写出 failure.txt。
build/fsblup fit "${args[@]}" --pheno "$d/test_pheno.csv" --pd-policy nearPD --out age-auto
```

## 0.1.0 基线的实际数据与性能

上游 example.zip 的 SHA-256 为 `c43dde9f91297b346928865e1d88fbdc731e623542b03b2e0f25e8b0a0bdafd6`。实际数据行×数值/特征列（均另有 ID）：A 1407×1407，G 198×198，O 74×74，组学 74×5000，SNP 198×5000，系谱 1407×2，表型 198×3（id、age、bf、czs）。矩阵两轴实际都使用 X 前缀字符串。完整原始文件重新构核后，按两轴 ID 对齐归档矩阵，A/G/O 的最大绝对差分别为 5.11e−15（X1393,X1393）、1.32e−14（X1328,X1313）、8.44e−15（X1292,X1292）。[示例数据](https://github.com/Xueyh1/FSBLUP/releases/download/example/example.zip)

2026-11-26 Slurm 单任务、1 CPU，Intel Xeon Silver 4216，CentOS Stream 9，GCC 11.5，OpenBLAS 0.3.29。构核用原始完整文件。固定权重对比用 74 个共同观测 ID 的相同预构 TSV 和同一性状 age，按组学文件顺序每隔 10 行遮蔽一个，66 个参考、8 个候选。R 与 C++ 都限制为 1 线程，R 用此机串行 OpenBLAS，C++ 用 pthread 构建。时间为单次计时；小数据的初始化与文本 I/O 占比较大。

| 运行 | 读取或构核 s | 融合 s | REML/BLUP s | 搜索 s | 墙钟 s | 峰值 RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| C++ 完整原始 A/G/O | .019 / .243 / .174 | — | — | — | 1.617（写入 1.180） | 33772 |
| R 同输入固定 .2/.5 | .031 | .371 | .006 | — | .409 | 268844 |
| C++ 同输入固定 .2/.5 | .021 | .00062 | .00200 | — | .0245 | 11696 |
| C++ 同输入默认 5 折×2 | .021 | .00023 | .00152 | .163 | .186 | 11808 |

R 的 .409 s 从重读与 C++ 相同的 TSV 算起，进程总耗时 3.18 s 含载包、准备子集与写输入，RSS 为进程峰值。C++ 命令的外部耗时分别 .03 s 与 .19 s。固定权重的 u 对 R 最大差 6.05e−12（X1305），λ 在上界。完整嵌套归档矩阵在 .2/.5 时最小特征值约 −4.028445。对同一例，全部 15 个初始点的最小特征值落在 −4.095 至 −3.986，strict 策略拒绝不定协方差。默认 age 调参还会因参考群中缺少仅有系谱的个体而提前终止。74 个体结果对应三层共同覆盖的子群。

```bash
# 取上游示例并解包到 example-input，然后在 cpp 目录执行
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 -c1 --mem=3G build/fsblup build --ped example-input/test_pedi.csv \
  --snp example-input/test_snp.csv --omics example-input/test_omic.csv \
  --omics-type fpkm --out example-kernels
srun -n1 -c1 --mem=3G /usr/bin/time -v Rscript --vanilla tools/benchmark.R example-input bench
args=(--A bench/A.tsv --G bench/G.tsv --O bench/O.tsv --pheno bench/pheno.tsv --id id --trait age --threads 1)
srun -n1 -c1 --mem=3G /usr/bin/time -v build/fsblup fit "${args[@]}" --alpha .2 --beta .5 --out bench/fixed
srun -n1 -c1 --mem=3G /usr/bin/time -v build/fsblup fit "${args[@]}" --folds 5 --repeats 2 --seed 42 --out bench/auto
```

## 0.2.0 发布复验

构建与打包命令见 README。解包后 `bin/fsblup` 通过相对 RPATH 找到 `lib/` 下的 libopenblasp.so.0、libstdc++.so.6、libgcc_s.so.1、libgfortran.so.5、libquadmath.so.0。系统提供动态加载器、libc 和 libm。包中附有 `linked-libraries.txt`。使用 Ubuntu Base 22.04.5 amd64 的独立只读根文件系统，Bubblewrap 隔离宿主库、R、环境变量与网络，运行 build、固定权重 fit、带搜索的 fit 和真实不定的二个体 nearPD fuse。脚本检查 K 的四个元素与二阶解析解，并检查 pd.tsv 的投影动作、两次迭代、收敛标记与正的最小特征值。根文件系统的 glibc 是 2.35，发布基线主机的 glibc 是 2.34。

```bash
curl -fLO https://cdimage.ubuntu.com/ubuntu-base/releases/22.04/release/ubuntu-base-22.04.5-base-amd64.tar.gz
echo '242cd8898b33ea806ef5f13b1076ed7c76f9f989d18384452f7166692438ff1a  ubuntu-base-22.04.5-base-amd64.tar.gz' | sha256sum -c -
mkdir ubuntu-base
tar -xzf ubuntu-base-22.04.5-base-amd64.tar.gz -C ubuntu-base --exclude='dev/*'
srun -n1 -c1 --mem=2G tools/clean-smoke.sh ubuntu-base dist/fsblup-0.2.0-linux-x86_64-glibc2.34.tar.gz clean-results
```

此测试在隔离环境内逐 ID 核验全部 24 行固定权重 u/yhat 与 R 参考的绝对误差 ≤1e−5，并检验候选数为 4。Slurm 共享宿主内核。当前支持密集单核单性状。任意非嵌套覆盖、多组学任意多核、重复记录、PLINK 原生格式、APY 和矩阵自由解法属于后续范围。

### 0.4.1 运行时与发布复验

150000 个体、50000 SNP 的两折作业和发布版同 λ 预测校验已完成，逐候选结果含探针预算耗尽的 9 个点，见[宽数据实测](PERFORMANCE.md)及[原始折分数](validation/v041/wide-search.tsv)。

Release、Clang ASan+UBSan（开启 LSan）及独立 TSan 以及 Valgrind Memcheck 均通过 16 项 CTest。独立 Memcheck 寿命进程退出时直接、间接和可能丢失字节均为 0，仍可达 165818 B。检测器阳性对照分别命中 79 字节泄漏与数据竞争，阴性对照正常退出。寿命测试在同一进程反复加载缓存、执行真实的并行折拟合、PCG、精确 AI/EM、投影和错误返回。预热后 1000 轮起末均为 4 个 FD、1 个线程，RSS 从 21332 到 23432 KiB，最后 200 轮各采样点的活跃分配均为 367648 B。TSan 首次启动工作线程会创建一个运行时线程，基线采样前先启动并 join 一个空工作线程，使其在整个测试中受到同一计数规则的检查。[寿命采样](validation/v041/lifetime.tsv) · [阳性及阴性对照](validation/v041/detectors.tsv) · [组学列统计](validation/v041/omics.tsv)

CentOS Stream 9 x86_64 构建的程序已随所需动态库打包，并在无 R 的 UBI 9 Minimal 独立根文件系统中运行。复验包括解析 nearPD、4 工作者嵌套选权、v3 缓存 prepare/fit 和官方模式 C。官方例的 K、u、yhat 在隔离环境输出后重新与 R 比较。[隔离环境官方误差](validation/v041/clean-official.json)

```bash
bash tools/package.sh build dist
srun -n1 -c4 --mem=5G bash tools/clean-smoke.sh "$UBI_ROOT" \
  dist/fsblup-0.4.1-linux-x86_64-glibc2.34.tar.gz new-ubi-results "$OFFICIAL_EXAMPLE" "$R_REFERENCE/masked.tsv"
```
