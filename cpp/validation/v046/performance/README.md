# 0.4.6 资源与数值对照

以下结果来自本次构建与 Slurm 运行。父母缓存关闭是显式的 `prepare --parent-cache-slots 0`；默认 8192，实际分配至多为个体数和请求槽数的较小值。互换双亲后，键及未命中时的浮点乘法顺序都规范化。通过源码 API 创建的 `PreparedTraitFit` 将训练顺序、训练及预测设计、限制核和全部 FitOptions 绑定在本进程的一份只读对象中。调用该对象只传入同一顺序的新响应和该次的 FitAudit。每个性状独立估参和解方程。若变更核来源或版本、权重、校准、可用组学、成员或次序、固定效应、预条件器、精度、方差估计方法或探针设置，需要重新创建对象。使用期间原 Cache 对象及文件须保持有效且内容稳定。此路径没有跨进程的持久化缓存。

### 亲缘与边界

5632 个体全同窝数据在相同输入上交替开关缓存，预热后各 3 次。原始数据来自模拟生成器，两个设置的命令均使用本轮 0.4.6 可执行文件。prepare 墙钟中位数从 4.1840 降到 1.8185 秒，5376 个请求有 1466 个命中，输出拓扑摘要完全一致。每对末代亲本只有一次配种的对照从 1.2833 到 1.2679 秒。[准备计量](pedigree-summary.tsv) · [原始重复](pedigree-samples.tsv)

另生成 268 个体、两个不连通近交家系的数据，打乱谱系与表型行，包含单亲未知、自交和双亲互换。独立稠密递推求 A，按 ID 产生 3 个 RHS 并独立求固定 λ 的 GLS。0.4.5 本轮重编及新版的 0、1、8192 个缓存槽均通过；A 乘向量的逐元素最大差为 0，u/yhat 差小于 6.35×10⁻¹²。新版三个槽数的拓扑、乘法和预测文件逐字节相同。C 模式连通分量重放中，512 活动个体的估计为 48.4375 MiB，预算 16 MiB 返回 1，96 MiB 成功；只保留一个断开个体时活动数为 511。两次拒绝都发生在稠密分量计算前。[独立递推与 GLS](parent-oracle.tsv) · [新版 C 计量](final-C.tsv) · [本轮基线 C 计量](base-C.tsv)

### 四性状固定算子

3600 个体、800 个参考、384 SNP、12 个组学特征。每个设置使用相同 4 个响应、相同 8 列设计和 rank 24 Nyström，λ=.7。1 个 BLAS 线程，预热后交替 3 次。统计包含一次 Cache 打开及完整预测输出。matvec 按物理 RHS 列计数。重新计算的基线对每个性状各调用一次 prepare 和 restrict。

| 存储 | 每性状重新构核 | 复用核和 Nyström，标量设计 RHS | 再改用 4 列设计 RHS |
|---|---:|---:|---:|
| stream 中位墙钟（秒） | 9.3714 | 9.1951 | 4.0694 |
| resident 中位墙钟（秒） | 1.4242 | 1.1730 | 1.1044 |
| stream 特征读取（B） | 639232000 | 637542400 | 238796800 |
| resident 特征读取（B） | 5068800 | 4224000 | 4224000 |
| matvec（两种存储相同） | 1216 | 1144 | 1160 |

预计算 Nyström 节省 3×24 次相同的核乘。设计面板使 stream 文件解码减少，也会改变若干 PCG 收敛路径。四性状最大 |Δu| 小于 3.75×10⁻¹³，未分面板时三种构造方式逐 ID 数值完全相同。四性状复用适用于相同训练成员和核定义，任意改变参考缺失模式的多性状服务尚待独立测量。[各组中位数与 MAD](traits-summary.tsv) · [原始资源及误差](traits-samples.tsv)

### 多权重的同预算比较

每一对都访问相同的初始 15 点、固定两折，使用相同 ID、随机种子和 CPU 掩码。uniform 用本轮从 8a66d1c 重编的程序，在所有折采用高探针数。staged 用 0.4.6，初筛每折探针减半，剩余全局额度用于复评，每折统一使用该高探针数。CV 探针上限为 15×2×每折高探针数，按各次拟合实际使用的探针前缀长度计，最终拟合单列在总费用中。`feature_B` 和 `verified_B` 是算法访问的逻辑字节；`disk_read_bytes` 是 Linux wait4 的 ru_inblock×512，包含页缓存命中的运行可能为 0。

12000 个体、800 参考、3072 SNP、15 点、两折、2 个 BLAS 线程和 768 MiB 算法预算，重复 3 对。以独立变量单位一致的 yhat 对观测表型评分，固定 MC 容差 .45、SLQ 深度 24、trace-rank 12，高精度每折 16 探针。在 CV 总上界 480 下，两者均选 (1,0)，折均 RMSE 同为 .9530681861。11200 个候选的前 112/560/1120 名完全重合，全体 u/yhat 差均为 0。中位墙钟分别为 10.3144/10.3165 秒，峰值 RSS 中位数 49748/49900 KiB，RHS 为 398/306，matvec 为 23950/22753。逻辑特征读取为 8102400/12364800 B，内核计入的磁盘读取均为 0。实际 CV 探针为 304/328。uniform 的 5 个完整点均可入选；staged 中有完整分数的 5 点只有 3 点完成高精度复评并可入选。此例未测得端到端缩短。[三对原始结果](medium-runs.tsv) · [候选名单稳定性](medium-overlap.tsv) · [中位数与离散程度](medium-summary.tsv)

另保留了相同中型数据在 u-RMSE、高精度 8 探针、18 层 SLQ、无 trace-rank 下的 3 对，两臂均在最终拟合以探针耗尽退出 1。CV 已各自输出所选权重，此设定没有最终预测和排名。作业 33997 的旧采集器读取已退出子进程的 /proc/PID/io 遇到权限拒绝；33998 在发现同一采集器问题后主动中止。改用 wait4 后，34009 记录上述六个数值失败，34015 为成功的三对。[调度结果](jobs.tsv)

原 150000 个体、120000 参考、50000 SNP 输入使用 68 GiB Slurm 申请、65536 MiB 算法预算、8 个 BLAS 线程、resident。高精度为 8 探针，CV 上界 240，观测评分量沿用 u。按交替顺序连续执行三对。每臂的命令、环境、源指纹、真实退出和完整表在 `runs/v046/paired-wide/attempt-*/work`。已落盘的成功臂在复用前核对完整参数、输入/ELF SHA-256、CPU 绑定及原始诊断。恢复测试改变其中任一设置即重新计算。[恢复测试](recovery-test.tsv)

### 复现

从 cpp 目录运行，指定全新输出目录。控制层以 Slurm 作为唯一的长任务调度者。

```bash
srun -n1 -c1 --mem=600M bash validation/v046/performance/controls.sh
srun -n1 -c1 --mem=1500M bash validation/v046/performance/traits.sh
sbatch --requeue -n1 -c4 --mem=1800M validation/v046/performance/pairs.sh medium
wide_job=$(sbatch --parsable --requeue -n1 -c16 --mem=68G validation/v046/performance/pairs.sh wide)
echo "$wide_job" >runs/v046/wide-pair-job
sbatch --dependency="afterany:$wide_job" -n1 -c1 --mem=1000M validation/v046/performance/supervise.sh "$wide_job"
OPENBLAS_NUM_THREADS=1 python3 tools/v046_perf_report.py runs/v046 validation/v046/performance --receipts
```

脚本使用 runs/v046/base/build 与 runs/v046/final/build 中的本轮构建。亲本对计时的原始输入可由 validation/v045/replay/replay_pedigree_setup.py 用 width=256、generations=16、families=96、litter=16 生成。
