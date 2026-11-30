# 模式 B 和前向验证

以下命令在 cpp 目录运行。before 是原 0.4.4 的完整重放输出，NEW 是本批 Release 二进制。C++ 在 B 的 Gss 正定处置后进行校准，match-moments 让 sO+t11′ 的全矩阵均值和对角均值同时匹配 Gss。调参、全群认证和最终拟合使用同一策略。融合前的 build/prepare 文件可以供两种策略复用。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 tools/v045_calibration.py "$NEW" before calibration
python3 tools/v045_selection.py "$NEW" before selection
python3 tests/prospective.py "$NEW"
```

训练期全测、验证期未测时，每折在完整系谱/基因型群体上重构 B，只允许训练个体参与组学校准。通用特征在被保留的行内重新标准化，FPKM 还需要重新过滤。已建外部 O 核按 ID 截取。预构核的原始特征标准化由输入的生成者确定。菜单表每行给出 alpha、beta、lambda。B 内 beta=0 时 alpha 不可识别，等效的显式配置按首次出现归并。原 R 口径、默认评分量和默认覆盖退化诊断继续可用。

三种子、两个环境、两种部署条件分别比较每个模型 15 个配置，使用第 4 代验证和第 5 代候选。逐点逐 ID 原始对照、运行成本和环境分量敏感性另见完整验证归档。
