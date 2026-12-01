# 0.4.7 整合发布 ELF 的复评实验

Slurm 作业 36109 在同一 CPU mask 和固定折表上运行五臂。基线 ELF SHA-256 为 `12d56785065b18fc0e1c54a7d5acf504184dad63fa1b9bf9a28a6e477f5fd2ef`，整合发布 ELF 为 `2a95ad6bfa1fe346e2ff2e1c29e89f38a3cda484678ffd7702a1c7f0ab35a6f4`。两个程序分别重新拟合并输出预测。作业 36110 用同一个整合 ELF 重跑独立小面板 oracle。

中型面板重新生成 12000 个体、800 参考、3072 SNP 数据。原始特征、表型、两份折表、独立留出真值和所有标准化数值载荷的 SHA-256 与开发批一致。sources.tsv 中原始输入的绝对路径随实验目录变化，因此两份 manifest 的字节摘要不同。逐项核验结果另附。[输入与规范化载荷](input-verification.tsv)

作业 36109 分配逻辑 CPU 21、53，BLAS 线程数为 2。36090 的开发测量使用 22、30、54、62。物理核和硬件线程映射见 [CPU 拓扑](cpu-topology.tsv)。以下统计仅使用同一作业内相同亲和性、先预热再交错的五次成功配对。固定网格 15 点，两折，probe_seed=42，fold_seed=73，CV 逻辑探针总上限 480。

| 策略 | 墙钟中位数 ± MAD（秒） | 完成评分 / 最终合格权重 | RHS / matvec | CV 逻辑探针 | 特征逻辑读 B | 峰值 RSS 中位数 KiB |
|---|---:|---:|---:|---:|---:|---:|
| competitive / prefix | 18.549 ± 0.373 | 5 / 3 | 284 / 18286 | 360 | 12480000 | 67948 |
| competitive / off | 24.571 ± 1.145 | 5 / 3 | 284 / 24184 | 360 | 12480000 | 68012 |
| rounds | 28.311 ± 0.408 | 5 / 5 | 144 / 24116 | 392 | 11212800 | 65824 |
| 原 staged | 23.953 ± 0.108 | 5 / 3 | 306 / 22753 | 328 | 12364800 | 65960 |
| uniform | 25.116 ± 0.027 | 5 / 5 | 398 / 23950 | 304 | 8102400 | 67748 |

同调度逐对计算 prefix 墙钟减 off 墙钟，中位差 -6.022 秒，差值 MAD 0.779 秒。逐对墙钟比的中位数为 0.7312。五次均选 (1,0)。与 uniform、原 staged、同调度 off 的逐 ID u/yhat 最大绝对差均为 0。三档前部名单分别重合 112/112、560/560、1120/1120。范围限于本面板、本预算和实际完成的候选。

小面板使用 240 个体、96 个参考、两份折表和两个探针种子，扫描 15 和 45 个权重的独立 SciPy 剖面/GLS。按明确的拟合退出码统计独立留出和候选顺序。

| 网格 | 组合数 | oracle 在名单外 | oracle 完成精评 | CV 选中 oracle | 最终预测成功 |
|---|---:|---:|---:|---:|---:|
| 15 | 4 | 2 | 0 | 0 | 4 |
| 45 | 4 | 4 | 0 | 0 | 1 |

名单外的原因、已入名单但精度失败、最终未通过及逐折真值均可复核。配对 logdet SE 的含义限于固定方差和共同探针，独立留出误差另外按相同个体配对。[经验漏检分项](false-negatives.tsv) · [逐配置原因](oracle-shortlist.tsv) · [独立留出损失差](external-loss.tsv) · [前部名单](all-overlap.tsv)

[每次原始成本](medium-runs.tsv) · [逐对耗时差](timing-pairs.tsv) · [中位数及离散程度](timing-differences.tsv) · [分阶段计量](stage-medians.tsv) · [开关数值一致性](reuse-by-weight.tsv)

两次作业合计 1946 份原始文件，包括命令、退出码、拟合失败日志、逐折得分和逐 ID 预测。输入由下方命令重建。小面板实验的 CPU mask 为 23、55，BLAS 使用 1 个线程。[原始输出](raw-results.tar.xz) · [SHA-256](raw-results.sha256) · [作业资源](jobs.txt)

在 cpp 目录使用同版基线和发布 ELF 运行。作业结束后，把输出路径中的作业号替换为本次新分配的号码。

```bash
export RUN_ROOT=$PWD/runs/v047/production-bench
export FSBLUP=$PWD/runs/v047/package/install/bin/fsblup
export OLD_FSBLUP=$PWD/runs/v047/base/build/fsblup
mkdir -p "$RUN_ROOT"
for panel in medium oracle; do
  sbatch -p cluster -N1 -n1 -c2 --mem=3G -o "$RUN_ROOT/$panel-%j.log" validation/v047/screening/trials.sh "$panel"
done
python3 tools/v047_integrated_review.py runs/v047/review-medium-36090 runs/v047/review-oracle-36091 \
  "$RUN_ROOT/review-medium-36109" "$RUN_ROOT/review-oracle-36110" validation/v047/screening/integrated
(cd validation/v047/screening/integrated && sha256sum -c raw-results.sha256)
```
