# fsblup 0.4.7

Linux 命令行工具，用于单性状、每个个体一条表型记录的融合核 BLUP。将候选个体保留在表型文件里，性状填 `NA`。在 `predictions.tsv` 中按 `role=candidate` 取其带 ID 的 `u` 和 `yhat`。未列入表型文件的系谱祖先可以参与构核。

**0.4.7** 将全群随机 REML 的预算与 CV 预算分别记账。默认 `--final-fit-policy strict` 保留一次终拟合。需要在精度不足或达到迭代上限后重试时，显式给出初始前缀和上限。例如在下面的选权命令中额外指定

```text
--final-fit-policy retry --final-probes 8 --final-max-probes 32 --final-attempts 3
```

每次尝试使用同一探针种子。查看 `final_attempts.tsv` 的前缀、方差、似然和成本，使用 `deployment.tsv` 区分全群核认证、终拟合收敛和预测验证。用成功退出的完整 `predictions.tsv` 做选种排名。

带精评的搜索可以显式指定 `--review-policy competitive`。它按折安排预算，`--review-reuse prefix|off` 控制同一训练折、同一权重的 Lanczos 前缀复用。`paired_cv.tsv` 的 `paired_logdet_se` 描述给定方差和同折的共同探针误差。评价预测误差或名单稳定性需对照逐折损失和逐 ID 的留出预测。

`model.tsv` 的 `k_projection_relative_normF` 以加过一次 jitter 的矩阵为分母，`k_used_minus_raw_relative_normF` 以原始 K 为分母并计入 jitter。纯算子路径无法直接得到原始全矩阵范数时，后一列为 `NA`。模式 B 的校准斜率为负、矩差接近零，以及任一块投影达到 5% 时，会给出解释性警告。正定认证仍按所选 PD 策略执行。[完整核和缺失组学的逐 ID 对照](validation/v047/covariance/README.md)

C++ 接口 `fit_trait_groups` 按训练个体的精确集合分组。向它传入同一 `PopulationKernel`、目标 ID、设计矩阵及一列一个性状的响应矩阵，用 NaN 表示某个性状缺测。每列单独估计方差组分并输出 `u` 和 `yhat`，同组可以共享设计、只读核与 Nyström 预条件器。调用时给出工作线程上限，程序结合当前 CPU 亲和性、BLAS 线程和内存决定并发数。命令行默认的 `--design-panel 1` 仍可使用，也可显式指定 `auto` 自适应选择固定效应 RHS 批宽。[C++ 接口](src/trait_plan.hpp)

**0.4.6** 支持用共同探针先筛选权重，再在固定总额度内重跑优胜者、近邻与得分接近的权重。下面的配置对初始 15 点用每折 4 个探针初筛，以每折 16 个探针精评。成功输出模型要求至少一个权重完成全部精评折并通过全群检查。精度不足的运行会保存诊断并返回非零状态。

```bash
fsblup fit --cache cohort-cache --pheno phenotype.tsv --trait trait \
  --folds-file folds.tsv --metric rmse --score-prediction yhat --strict-simplex \
  --search-policy grid --trace hutchinson --probe-solver lanczos --probes 4 \
  --refine-probes 16 --refine-budget 240 --refine-top 3 --refine-gap .01 \
  --likelihood-compare screened --out reviewed
```

权重初筛与精评见 `screening.tsv`，同一验证折上竞争点的预测损失和迹估计误差见 `paired_cv.tsv`。固定效应有多列时可显式试用 `--design-panel 4`。本次提交、数值和选种实测分别记录在验收报告中。[预算、计量和失效条件](validation/v046/methods.md) · [本轮验收](VALIDATION.md) · [本轮性能](PERFORMANCE.md)

**0.4.5** 在小型正定训练核上复用误差对比谱，同时比较遗传零、残差零与内部峰。算子路径能按观测到的谱尺度扩展方差比范围。较大算子的比较有算量和精度上限，失败原因及比较费用见 `reml_trace.tsv`、`pcg_summary.tsv`。[端点反例与逐 ID 实测](VALIDATION.md)

模式 B 的默认 `--b-calibration legacy-bb000` 复现原 R 公式。显式指定 `--b-calibration match-moments` 时，程序将已测组学块的全矩阵均值及平均对角同时对齐到正定处置后的 Gss。两种方法均把截距加到所有元素。最终 `b_calibration.tsv` 记录输入及输出矩、斜率、截距和 PD 处置。参数适用于 `fuse` 和 `fit`，原始 `build` 矩阵及 `prepare` 缓存可供两种融合策略复用。

### 用历史组学预测下一代

系谱和 SNP 覆盖全群、历史参考有组学、下一代候选没有组学时，将真实可用的历史组学写入缓存，候选在表型文件中保留一行，性状填 NA。部署时验证个体也没有组学，可用以下命令在每折构核和校准前遮蔽其测量。示例使用第 0–2 代训练、第 3 代验证，最后用全部参考为候选重拟合。

```bash
fsblup fit --cache cohort-cache --cache-backend operator --pheno generations.tsv \
  --trait trait --ngen 2 --omics-availability mask-validation-omics \
  --score-prediction yhat --metric rmse --varcomp fixed --weight-menu menu.tsv \
  --b-calibration match-moments --strict-simplex --write-cv-predictions --out forecast
```

`menu.tsv` 是制表符表，列名为 `alpha`、`beta`、`lambda`。每行是一个实际评估的配置，λ 为正。可把 (0,1,λ) 放入菜单比较 G-only 端点。同一模式 B 中 β=0 时，α 对结果没有影响，等效菜单行按首次出现归并。本次实测使用的两个等预算配置表可直接复用。[含 G-only 的 15 行菜单](validation/v045/menu-includeG15.tsv) · [原 15 行菜单](validation/v045/menu-original15.tsv)

普通网格也可使用遮蔽选项。默认的 `as-observed` 使用输入中的测量，未指定菜单或遮蔽时沿用原有参考群覆盖检查。

菜单或遮蔽验证使用部署群的系谱和基因型。遮蔽时每折仅用训练个体的组学，并对缓存特征重新标准化。FPKM 还会重新过滤。新建 FPKM 缓存保留带源指纹的原始测量。旧缓存使用经过哈希核对的原始文件。对预计算 O 矩阵，程序按训练 ID 取子块，矩阵生成时的特征标准化由输入决定。最终预测使用全群实际提供的测量。每折训练与验证覆盖见 `fold_counts.tsv`，可选的 `cv_predictions/` 保存有评分真值的验证行。当 B 模式 β 非零时，`search.tsv` 的有效 A/G/O 权重为 1−β、β(1−α)、βα，这些数值描述校准、传播和归一化前的名义混合比例。模式 C 的混合比例限于共同测量块。[跨代模拟与完整资源曲线](PERFORMANCE.md)

**0.4.4** 的 build 与 prepare 共享 SNP 统计、插补及中心化。默认 `--grm-method legacy-aghmatrix` 保留旧 R 数值；需要在有缺失时对等位基因剂量方向保持等价，可指定 `--grm-method vanraden-observed`。该方法仅用观测剂量估计每个位点的 p，q=1−p，缺失填 2p。两者都剔除超过一半缺失的位点，单态保留位点的分母贡献为零。缓存按写入时的规则解码；缺少方法声明的历史缓存视为 legacy。fit 使用缓存时可用同名参数核对其来源。外部预构建矩阵按给定数值使用。[数值与独立对照](VALIDATION.md)

调参默认比较 `u`。预测原始表型可用 `--score-prediction yhat`，其中固定效应仅在该折训练集估计。`--score-col` 指定评分真值，缺失的评分标签从该次验证的指标中剔除，不改变训练成员。普通 K 折按成员 ID 规范化后执行，TSV 仍展示原折标签。时间或世代验证保留训练/验证方向。缓存用 `cache_usage.tsv` 分别报告特征和系谱传播的预算与实际面板。[资源与多世代选种对照](PERFORMANCE.md)

**0.4.3** 默认对随机 AI/EM 的内部收敛点与可行边界都检查竞争解。原始似然、候选配对差、误差估计、额外 RHS 和 matvec 在 `reml_trace.tsv` 中，比较耗时在 `pcg_summary.tsv` 中。需要复现只检查边界的局部路径时显式使用 `--mode-policy local`，其内部解标为 `approx-interior-local`。全同胞等核在训练固定效应的误差对比空间判别可识别性。[独立数值验收](VALIDATION.md)

RMSE 的相对阈值仅使用可评分验证折。默认 `--search-policy neighborhood` 扩展轴向与沿单纯形边界的方向；`legacy` 使用旧四方向细化，`grid` 只访问相同的初始 15 点。可继续用 `--strict-simplex` 限制权重域、用 `--score-policy legacy` 选择原单位的绝对阈值。输出折分数与均分均采用原单位。

随机选权的 `--retry-probes N` 是整次搜索额外预算，默认 0。`--retry-policy rounds` 逐轮分配，保留已评分的折，每轮优先处理已完成折较多的候选；`legacy` 逐候选翻倍并重算全部可评分折。`tuning.tsv` 分开报告认证、评分、失败、预留与消耗。查看 `search.tsv` 可定位某个权重的失败及尝试费用。[规模与选育决定对照](PERFORMANCE.md)

0.4.1 在每个训练折平衡固定效应列，并在去除固定效应后的表型上估计方差。系数按输入单位输出。精确 AI 与 EM 复用误差对比谱检查竞争峰，`pcg_summary.tsv` 区分请求初值与实际初值，`reml_trace.tsv` 记录找到的竞争峰和迭代终点。Hutchinson 继续使用训练算子。[解析与官方示例验收](VALIDATION.md)

默认选权保留历史细化域，`--strict-simplex` 将各轮限制在单纯形。检查 `tuning.tsv` 的 `requested_domain`、`backend` 和 `search_coverage`。当预算只能认证部分候选时，`partial` 表示所选权重只在已覆盖候选中获胜。`search_coverage` 描述请求域的认证覆盖，`search.tsv` 的 `valid`、`candidate_status` 与逐折原因记录实际完成评分的候选。固定权重求解超限返回非零退出码，失败输出保留 `failure.txt`、迭代摘要及指定的目录内日志。

`prepare` 写入第 3 版缓存，清单包含拓扑亲本索引、孟德尔抽样方差和系谱对角的 SHA-256。读取第 1、2 版缓存时仍由系谱表重算。共同覆盖的预测按表型 ID 顺序输出，resident 模式复用已解码的训练行，另外仅读取候选行。[缓存与性能实测](PERFORMANCE.md)

## 直接运行

发布包适用于 x86_64 Linux、glibc 2.34 及以上。解包后保留 `bin/` 和 `lib/` 的相对位置。程序、预测与调参均可在无 R 环境运行。0.4.6 在 CentOS Stream 9 构建，已在无 R 的 Red Hat UBI 9 Minimal 独立根文件系统（glibc 2.34）实测 nearPD 和多工作线程调参。以下命令在解包目录执行，输出目录使用新名字。源码树中可分别设置 `exe=build/fsblup` 和 `d=tests/data`。

```bash
exe=bin/fsblup
d=example

# 从原始系谱、SNP 和组学开始。示例为连续型组学。
"$exe" build --ped "$d/ped.tsv" --snp "$d/snp.tsv" --omics "$d/omics.tsv" \
  --omics-type generic --out kernels
"$exe" fit --A kernels/A.tsv --G kernels/G.tsv --O kernels/O.tsv \
  --pheno "$d/pheno.tsv" --id ID --trait trait --covar age --factor herd \
  --alpha .2 --beta .5 --out fixed

# 从预构矩阵开始，按可重放折表选权重，再用全部参考个体拟合。
"$exe" fit --A "$d/A.tsv" --G "$d/G.tsv" --O "$d/O.tsv" \
  --pheno "$d/pheno.tsv" --id ID --trait trait --folds-file "$d/folds.tsv" \
  --metric rmse --out selected
awk -F '\t' 'NR==1 || $2=="candidate"' selected/predictions.tsv

# 只导出固定权重的融合核。
"$exe" fuse --A "$d/A.tsv" --G "$d/G.tsv" --O "$d/O.tsv" \
  --alpha .2 --beta .5 --out fused
```

## 求解器与方差估计

`fit` 默认使用 **Jacobi-PCG + AI-REML + 精确迹**。融合权重 `--alpha`、`--beta` 与方差比 `lambda=Ve/Vu` 分别控制构核和拟合。以下命令在源码树的 cpp 目录运行；每条命令使用新输出目录。

```bash
d=tests/data
k=(--A "$d/A.tsv" --G "$d/G.tsv" --O "$d/O.tsv")
p=(--pheno "$d/pheno.tsv" --id ID --trait trait --covar age --factor herd)
w=(--alpha .2 --beta .5)
build/fsblup fit "${k[@]}" "${p[@]}" "${w[@]}" --solver pcg --varcomp ai-reml --trace exact --out fit-ai
build/fsblup fit "${k[@]}" "${p[@]}" "${w[@]}" --solver pcg --varcomp em-reml --trace exact --out fit-em
build/fsblup fit "${k[@]}" "${p[@]}" "${w[@]}" --solver direct --varcomp profile-reml --out fit-legacy
build/fsblup prepare --ped "$d/ped.tsv" --snp "$d/snp.tsv" --omics "$d/omics.tsv" \
  --omics-type generic --snp-format 2bit --out feature-cache
build/fsblup fit --cache feature-cache "${p[@]}" "${w[@]}" --varcomp fixed --lambda .7 --out fit-fixed
```

需要大训练集时可显式选随机迹。下面使用同一套缓存和表型。参数与误差诊断保存在 `pcg_summary.tsv` 和 `reml_trace.tsv`；自动选权另有 `cv_` 前缀的折内记录。

```bash
build/fsblup fit --cache feature-cache "${p[@]}" "${w[@]}" --solver pcg --varcomp ai-reml \
  --trace hutchinson --probe-solver lanczos --probes 16 --max-probes 512 \
  --slq-depth 24 --probe-seed 42 --memory-mb 2048 --out fit-approx
```

- `--solver pcg|direct` 选择线性求解器。PCG 支持 `--pcg-rtol`、`--pcg-atol`、`--pcg-maxiter` 和 `--preconditioner jacobi|identity|nystrom`；Nyström 秩由 `--pcg-rank` 指定。
- `--varcomp ai-reml|em-reml|profile-reml|fixed` 选择估计方式。fixed 需要外部给定非负 `--lambda`。AI 与 EM 可用 `--init-vu` 和 `--init-ve` 成对指定原表型单位的初值，`--reml-maxiter` 与 `--reml-tol` 控制迭代和尺度化 score。达到上限会明确失败。
- `--trace exact|hutchinson` 适用于 AI/EM。精确迹需要训练对比谱的稠密工作区；Hutchinson 需要 PCG，可配置种子、探针上限、批大小、SLQ 深度和误差门槛。共同探针按训练 ID 派生。在 local 重正交模式下，`--slq-batch N` 可将不同探针的一次核乘合并成多列调用；N 不超过 `--probe-batch`。`--trace-rank R` 显式启用低秩控制变量。
- `--cache-backend auto|dense|operator` 和 `--cache-storage auto|stream|resident` 分别控制核后端及训练特征驻留。resident 适用于同覆盖 A，需要能够容纳实际训练特征的预算。`--write-k` 需要全群稠密输出工作区及磁盘空间。
- `--log-level off|error|warn|info|debug|trace` 默认 info，写 stderr，可附加 `--log-file FILE`。debug 按 `--log-every N` 采样，trace 包含 RHS 明细。必需日志发生打开、写入或 flush 错误时返回失败。
- `model.tsv` 保留原有字段，增加实际求解器、估计器、迹后端与误差对比对数似然。遗传方差为零的边界模型输出 u=0 和 lambda=inf；融合核包含组学时，Vu 是整个融合随机效应的方差尺度。精确、随机与旧版的目标函数约定见 [0.4.0 数值和规模验收](PCG.md)。

## 输入与运行约定

- TSV 和 CSV 使用单行表头。方阵左上角可为空，第一列为行 ID；列 ID 要与行 ID 集合相同，两轴可独立换序。字符串 ID 区分大小写并保留前导零。数值必须有限。每个个体最多一行。
- 系谱使用 `ID,Sire,Dam`，忽略列名大小写。亲本可出现在后面。0 表示未知。存在已知 ID 但无系谱行的父母按无亲缘创始者加入。循环系谱会报错。
- 特征文件第一列为样本 ID，其余列为特征。SNP 支持二倍体 0/1/2、NA、空字段和 -9。组学缺失补零。FPKM 输入使用 `--omics-type fpkm`，连续型其它组学使用 `generic`。每层在其所有输入样本上计算标准化统计量。`qc.tsv` 记录保留特征、过滤、常数列和插补数，三层均输出 ID 清单。
- `fit` 默认含截距，`--covar age,weight` 指定数值列，`--factor herd,sex` 指定分类列。每个分类变量以字符串排序的第一水平为参照，写入 `reference_levels.tsv`。每次训练检查设计秩。候选个体也需提供固定效应值。
- `--alpha` 与 `--beta` 成对指定会跳过搜索。自动选择有三种方式：默认均衡随机折 `--folds 5 --repeats 2 --seed 42`、`--folds-file FILE`、`--year 2021` 或 `--ngen 3`。时间验证读取同名数值列，参考个体中小于等于截断值的用于训练，其余用于调参评分。随机参数、外部折表、时间截断互斥。`folds.tsv` 包含 repeat、fold、id，每次重复每个参考 ID 恰好一次。普通折从 1 连续编号；时间折中 0 表示训练，1 表示验证，可原样回读。
- 训练性状为 `--trait`，评分默认比较验证个体的 `u` 与该性状，可用 `--score-col` 指定另一个评分列。有表型个体的评分列须完整。Pearson 与二分类 AUC 取最大值，RMSE 取最小值。AUC 标签必须为 0/1，并列预测计半分；`u` 是随机效应预测量。调参分数使用相同可评分折的等权平均。`fold_counts.tsv` 解释仅由真值导致的不可评分折；预测恒定、求解失败等候选特有错误令整个候选失格。
- 调参先限制三层源矩阵到参考 ID，再融合。对所有已有参考群评分的合格权重按评分顺序检查全群融合，取第一个能构造有效协方差的权重，再用全部有表型个体重拟合。全群可行性检查只读取核。`search.tsv` 写入各点的参考群评分和全群检查状态，`tuning.tsv` 同时给出参考群最优、最终权重及两者的评分。覆盖在参考集中退化时可指定固定权重。独立评估请将留出个体的拟合性状填为 NA，并在预测后单独评分。预构核可含所有样本的无监督特征统计量。
- `--threads N` 默认设置 OpenBLAS 内层线程数（`--parallel blas`），权重按序评估。自动调参可选 `--parallel weights --threads N`，一个工作线程完整计算一个权重的融合核和所有训练折。主线程按原顺序归并同一轮的结果；进程级 BLAS 线程数在启动时设为 1。Slurm 示例见下。
- `--memory-mb` 默认 8192 MiB，控制密集工作集估算。外层并行会额外预留共享的全群与参考群数据、条件块、设计矩阵，以及每个并发任务私有的 K、谱分解/求解空间、线程与 BLAS 缓冲，计入输出缓冲。预算不足会减少并发数；单个候选也放不下时明确报错。`worker_memory.tsv` 给出共享量、每任务量和选定并发数。`runtime.tsv` 的 threads 来自 OpenBLAS，weight_workers 为初始网格实际执行的工作者数，包含主线程；细化轮最多使用当轮去重后的候选数。进程实际峰值 RSS 另列，Slurm 仍约束整个作业。
- `fusion.tsv` 记录覆盖、权重和扰动。`fuse` 或 `fit --write-k` 输出完整 `K_raw.tsv`、`K.tsv` 和 ID。模型文件含 Vu、Ve、lambda、边界状态；`fixed.tsv` 含各固定效应。搜索输出 `search.tsv` 与 `tuning.tsv`。若所有网格点失格，检查保留的搜索轨迹和 `failure.txt`。运行结果以目录为单位发布。
- 支持 A/G/O 同集合、A=G 且 O 为真子集，以及 O 严格包含于 G、G 严格包含于 A 的嵌套覆盖。其它情形会给出分组数量和示例 ID。输入约定、分块公式和实测边界见 [数值验收记录](VALIDATION.md)。

## Slurm 上的并行选权

下面的可重放例子在源码树 cpp 目录执行。使用独立发布包时，将 `build/fsblup` 改为 `bin/fsblup`，并从 `source/cpp/tests/nested` 读取夹具。

```bash
d=tests/nested
OPENBLAS_NUM_THREADS=1 srun -n1 -c4 --cpu-bind=cores --mem=2G build/fsblup fit \
  --A "$d/A.tsv" --G "$d/G.tsv" --O "$d/O.tsv" --pheno "$d/pheno.tsv" \
  --id ID --trait trait --folds-file "$d/folds.tsv" --metric rmse --strict-simplex \
  --pd-policy nearPD --parallel weights --threads 4 --out nested-parallel
```

本机 192 个体的嵌套计时用例从 1 个权重工作者增加到 8 个，端到端中位数由约 0.52 s 降至 0.19 s，峰值 RSS 同时增加。固定权重的大核投影可用 `--threads` 直接评估内层 BLAS 并行。原始数据构核的读写时间占比较大。[逐配置性能、调试结果与复现命令](PERFORMANCE.md)

## 融合矩阵的正定性

`fuse` 和 `fit` 接受 `--pd-policy strict|nearPD`。默认 `strict` 保留既有行为。它检查原矩阵，接受正定、合法半正定及舍入级负特征值，对实质不定矩阵报错。启用 `nearPD` 后，每个待处理块先加一次 `1e-6 I` 并尝试 Cholesky，成功即使用该块。失败时运行原生 C++ 的 `Matrix::nearPD` 协方差算法，验证收敛与 Cholesky 后交给后续计算。两种策略均适用于最终 K 及 B 模式实际参与传播的 Gss。C 模式用作回归条件的原始系谱子块仍须可做 Cholesky。

默认投影允许方差随协方差一起变化。令 S 为该块加过扰动的矩阵，P 为交给下一步的矩阵。`pd.tsv` 的每行记录块名、策略、动作、扰动、迭代与收敛状态、原始和使用矩阵的最小特征值、`normF=‖P−S‖F`、`relative_normF=normF/‖S‖F`、最大单元素变化及末次迭代相对变化。只加扰动时投影量为零，未计算的谱值和未执行的迭代状态写 NA。`K_raw.tsv` 位于最终 K 的正定处理之前；若 B 的中间 Gss 已投影，该影响已经进入 K_raw。`K.tsv` 是实际用于拟合的全群核。搜索在参考群按每组权重构核，`search.tsv` 的 nearpd_blocks、max_relative_normF 属于参考群。full_status 记录各点的全群检查状态，选中点另有 full_nearpd_blocks、full_max_relative_normF；逐块明细见全群 pd.tsv。

官方 example.zip 的完整嵌套示例可按以下方式运行。age 的 198 个表型个体都有基因型，参考群自动选权会触发覆盖检查。固定权重可以使用 1,407 个个体构核并为表型文件中的个体输出预测。

```bash
d=example-input
build/fsblup fit --A "$d/test_matA.csv" --G "$d/test_matG.csv" --O "$d/test_matO.csv" \
  --pheno "$d/test_pheno.csv" --id id --trait age --alpha .2 --beta .5 \
  --pd-policy nearPD --threads 1 --write-k --out example-nearPD
```

## 从源码构建

需要 C++17、CMake 3.18+、Armadillo 头文件、OpenSSL libcrypto 开发文件、LP64 OpenBLAS（含 LAPACK）。日常测试还需 Python 3，仅用标准库。已安装 Armadillo 的主机可省略 `-DARMADILLO_INCLUDE_DIR`。以下为本次 Slurm 主机上的完整命令，工作目录为仓库的 `cpp/`。本地头文件取自 Debian 的独立开发包。

```bash
mkdir -p .deps
curl -fL https://deb.debian.org/debian/pool/main/a/armadillo/libarmadillo-dev_11.4.2+dfsg-1_amd64.deb -o .deps/arma.deb
echo '5ca7da15ae30020a9d3e5a27c6dd14d2d73dd2ff3f81e50ecd2ff39e9a5c61a2  .deps/arma.deb' | sha256sum -c -
ar p .deps/arma.deb data.tar.xz | tar xJ -C .deps ./usr/include
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DARMADILLO_INCLUDE_DIR="$PWD/.deps/usr/include" -DBUILD_TESTING=ON
srun -n1 -c4 --mem=6G cmake --build build -j4
srun -n1 -c1 --mem=2G ctest --test-dir build --output-on-failure
build/fsblup --version
tools/package.sh build dist
```

仓库按 GPL-3.0-or-later 分发。R 包保持独立，`.Rbuildignore` 排除 cpp。发布包包含对应 C++ 源码、夹具、复验脚本及第三方许可。
