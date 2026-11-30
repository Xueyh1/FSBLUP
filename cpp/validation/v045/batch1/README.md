# 两个方差端点与内部峰

从 cpp 目录用同一份审查脚本运行两个 Release。固定 OPENBLAS_NUM_THREADS=1、OMP_NUM_THREADS=1。

```bash
python3 validation/v045/replay/hidden_reml.py "$OLD" before-hidden
python3 validation/v045/replay/hidden_reml.py "$NEW" after-hidden
python3 validation/v045/replay/certify_fast.py
python3 validation/v045/replay/identifiability_size.py "$NEW" founder-size
ctest --test-dir "$BUILD" --output-on-failure
```

12 个训练个体的严格 SPD 核上，两个随机估计器从较差残差零的 7.68867038 恢复到内部峰 8.80504417。直接剖面、精确 AI/EM 和候选预测见同目录 cli.tsv。小核使用两张互为倒数的方差比坐标图覆盖两个端点。程序按区间端点约束剖面斜率，逐次排除不能改善当前似然的区间，再精化内部驻点。超过 64 个训练个体时使用受限的算子比较；少数 Ritz 值不能证明全局最优。纯创始者系谱或已经持有的对角标量矩阵可直接证明不可识别。

第二个严格正定反例具有两个内部峰。直接在较低驻点初始化时，旧普通收敛出口接受 ℓ=−4.849935936，更高的峰位于 Ve/Vu=.00009688362。现有精确谱同样用于普通收敛出口，避免重复试探上的 SE=0 掩盖遗漏的比率。本例用以下命令独立重算对比谱、全部检测到的驻点以及两个候选的 GLS。

```bash
python3 tools/v045_rival.py "$OLD" "$NEW" rival
```
