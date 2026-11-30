# 系谱预处理和规模验收

C++ 实现在 src/cache.cpp 的 PedigreeOperator 拓扑排序与祖先权重内积处。只缓存已经处理的无序亲本对，直接映射冲突时重算。输入 DAG、行顺序和所有亲缘值仍由原始递推决定。tests/parent_pairs.py 以另一套稠密表法验证单亲未知、重复、父母互换、近交、自交和输入打散。prepare 输出同时给出实际不同配种数与缓存替换数，二者分别统计。

从 cpp 目录运行。OLD 和 NEW 是两个 Release 可执行文件，before/setup 由本版附带的审查重放脚本生成。单独分配 8 个逻辑 CPU 的目的是从中挑选最多 4 个不同的物理核心。准备和拟合均记录每次重复的原始值。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 -c8 --mem=1G python3 tools/v045_pedigree.py "$OLD" "$NEW" before/setup pairs
srun -n1 -c4 --mem=1500M python3 tools/v045_medium.py "$NEW" medium
srun -n1 -c1 --mem=1200M bash validation/v045/setup_check.sh "$RUN_ROOT"
Rscript --vanilla tools/v045_curves.R medium/samples.tsv medium.png
sbatch -n1 -c16 --mem=68G validation/v045/wide.sh legacy "$NEW" "$WIDE_INPUTS" wide-legacy
sbatch -n1 -c16 --mem=68G validation/v045/wide.sh neighborhood "$NEW" "$WIDE_INPUTS" wide-neighborhood
```

RUN_ROOT 下的 base 和 final 各有 cpp 源码和 build 构建目录，final/pairs 存放配对计时的缓存。setup_check.sh 分别链接两版的数值核心，比较完整的 3 列系谱乘法，并检查同进程成功、失败 prepare 的资源回收。逐批检测命令如下，SHA 取各批提交。

```bash
srun -n1 -c2 --mem=2200M bash validation/v043/batch.sh "$AUDIT_DIR" "$SHA"
srun -n1 -c2 --mem=512M bash validation/v043/lifetime.sh "$AUDIT_DIR"
```

原始数据和结果见验证归档。时间和 RSS 适用于实测 Slurm 节点与具体配种结构，低重复率的收益较小。选种模拟的遗传真值仅供终评，真实猪群的跨代预测仍需独立数据。

[prepare 和 fit 的配对计量](../pedigree.tsv) · [中型曲线](../medium.tsv) · [两折宽计算](../wide.md) · [检测器结果](../detectors.md)
