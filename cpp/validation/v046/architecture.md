# 0.4.6 分批审查

| 提交 | 责任与入口 | 本轮验证 |
|---|---|---|
| 3cbc9f5 | 搜索新增 shortlist 复评，按固定探针前缀比较同折损失。设计矩阵可按列面板进入独立 PCG 递推。 | 第一批 Release 31 项，包含新 staged_search CLI 回归。 |
| eefb2bc | 把 CLI 数值选项、训练折数据、并发预算、搜索编排及调参 TSV 写出从 commands.cpp 移出。 | 重构前后都运行 31 项 CTest，固定 15 点搜索的模型、预测及折表 SHA 完全相同。 |
| a9b3836 | 复评预算计入保留的 logdet 样本和高精度工作区。比较器排除已拒绝的全群候选，在最终方差处计量误差。限制核与 Nyström 可在同一多性状计划中复用。亲本缓存可关闭。 | 最终 Release 32 项。独立稠密矩阵对数、核乘/GLS、折重标及三组等预算搜索分别验证。 |
| f0dc946 | 独立 SciPy 剖面、跨代/跨场模拟、公开 CLI 全群追加精度，以及相应的逐 ID 结果。 | 16 次 CV 选择及 420 组部署配置均保留逐行数据。 |

## 源码定位

| 入口 | 边界 |
|---|---|
| [fit_options.cpp](../../src/fit_options.cpp)、[fold_data.cpp](../../src/fold_data.cpp) | 读取估参及复评配置，构造训练/验证成员、可评分真值、折内训练组学块及可用内存。 |
| [search.cpp](../../src/search.cpp)、[retry.cpp](../../src/retry.cpp)、[screen.cpp](../../src/screen.cpp) | 原权重几何及停止、按折额度调度、精评分配及配对统计分别可调用。 |
| [tune.cpp](../../src/tune.cpp)、[cv_workspace.cpp](../../src/cv_workspace.cpp)、[result_writer.cpp](../../src/result_writer.cpp) | 组合稠密/算子评估，使用每工作者预算，保留原 TSV 列并输出新的认证和统计覆盖字段。 |
| [likelihood.hpp](../../src/likelihood.hpp)、[stochastic.cpp](../../src/stochastic.cpp)、[reml.cpp](../../src/reml.cpp) | 共同探针的有限精度比较、真实 PCG 复核及精确对比谱各自保留证据。 |
| [linear.hpp](../../src/linear.hpp)、[solver.cpp](../../src/solver.cpp)、[mixed.cpp](../../src/mixed.cpp)、[trait_plan.hpp](../../src/trait_plan.hpp) | 单 RHS 与面板 PCG 核验真实残差。跨性状对象拥有固定设计、限制算子及预条件因子，调用时重新分配求解审计及响应工作区。 |
| [b_calibration.hpp](../../src/b_calibration.hpp)、[cache.cpp](../../src/cache.cpp) | 稠密与算子共用 B 校准。缓存解码仍与存储布局紧密关联，按 v1/v2/v3 原有清单和 ID 校验加载。 |

逐个体浮点和输出次序的兼容性用同一程序入口检验。最终版本将文件列数校正和诊断内容显式列入新列，耗时字段按本轮实际计量。[四个构建的兼容性校验和](compatibility/final-checksums) · [探针和计数语义](methods.md)
