# FSBLUP 0.4.6 复现实验

从本版仓库的 cpp 目录运行。实际调用的脚本保存在 executed 及证据包内。以下命令可在新目录重建 Release、独立 R 对照和部署实验。Linux 构建使用 C++17、CMake、Armadillo、OpenBLAS、OpenSSL 和仓库固定的 spdlog/fmt。数值脚本使用 Python、NumPy、SciPy 和 pandas。隔离测试使用 bubblewrap，构建主机与 UBI 9 的 glibc 为 2.34。

## 冻结源码并重新编译

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
RUN="$PWD/runs/replay046"; mkdir -p "$RUN"
OLD_SHA=8a66d1cbd2e2d824301e24cbb4cbd9538e200f23
NEW_SHA=$(git rev-parse HEAD)
srun -n1 -c4 --mem=4500M bash validation/v046/reproduction/build-at.sh "$OLD_SHA" "$RUN/base"
srun -n1 -c4 --mem=4500M bash validation/v046/reproduction/build-at.sh "$NEW_SHA" "$RUN/final"
OLD="$RUN/base/build/fsblup"
NEW="$RUN/final/build/fsblup"
~~~

build-at.sh 在新目录展开提交，保存编译日志、CTest、hidden_peak、prospective 和 parent_pairs 的单独执行日志及退出码。ARMADILLO_INCLUDE_DIR 可以指定本地头文件目录。基线和本版的拟合、搜索及输出分别重新运行。

## 官方输入、独立 R 和无 R 验收

证据包包含本次使用的官方原始压缩文件。R 开发环境需要能编译 Matrix 1.7-0 和 rrBLUP 4.6.3。安装及执行记录在 downloads、reference-inputs.sha256 和 R-reference/session.txt。

~~~bash
mkdir -p "$RUN/official" "$RUN/ubi"
curl -fLsS --retry 2 https://github.com/Xueyh1/FSBLUP/releases/download/example/example.zip -o "$RUN/official/example.zip"
echo "c43dde9f91297b346928865e1d88fbdc731e623542b03b2e0f25e8b0a0bdafd6  $RUN/official/example.zip" | sha256sum -c -
unzip -q "$RUN/official/example.zip" -d "$RUN/official"
layer=42dd82cfea990337e85629f4800f64d42e5fca052db254cd3386d99051476958
curl -fLsS --retry 2 "https://registry.access.redhat.com/v2/ubi9/ubi-minimal/blobs/sha256:$layer" -o "$RUN/ubi.tar.gz"
echo "$layer  $RUN/ubi.tar.gz" | sha256sum -c -
tar -xzf "$RUN/ubi.tar.gz" -C "$RUN/ubi" --no-same-owner --exclude='dev/*'
srun -n1 -c2 --mem=3200M bash validation/v046/reproduction/official.sh "$RUN" "$RUN/official" "$RUN/ubi"
~~~

独立 R 程序从 A/G/O 重建 K，遮蔽 20 个 age 后写出 masked.tsv。fresh-R.json 用新运行的 R 和两版 C++ 输出逐 ID 比较。本次基线烟雾测试先用了既有遮蔽输入，随后完成独立 R 重建和比较。烟雾日志与独立参考均已保留。

## 数值、跨代和资源实验

~~~bash
srun -n1 -c4 --mem=4200M python3 tools/v046_benchmark.py "$OLD" "$NEW" "$RUN/bench-small" --size 420 --snps 96 --reference 220 --oracle
srun -n1 -c4 --mem=4200M python3 tools/v046_benchmark.py "$OLD" "$NEW" "$RUN/bench-medium" --size 3600 --snps 1024 --reference 520
srun -n1 -c4 --mem=4200M python3 tools/v046_benchmark.py "$OLD" "$NEW" "$RUN/bench-large" --size 12000 --snps 3072 --reference 800
srun -n1 -c2 --mem=2200M python3 tools/v046_selection.py "$NEW" "$RUN/deployment"
srun -n1 -c1 --mem=600M python3 tools/v046_selection_stress.py "$NEW" "$RUN/stress" --require-flags
srun -n1 -c1 --mem=950M python3 tools/v046_selection_report.py "$RUN/deployment" "$RUN/stress" "$RUN/selection-report"
srun -n1 -c1 --mem=1500M python3 tools/v046_profile_audit.py "$NEW" "$RUN/oracle"
srun -n1 -c1 --mem=1500M python3 tools/v046_refit_budget.py "$NEW" "$RUN/oracle" "$RUN/refit"
~~~

1.2 万规模的同预算三组配对使用已生成的 bench-large 输入，每条子进程命令、进程 I/O、RSS、退出码、预测和每折评分均在 work 目录。

~~~bash
srun -n1 -c4 --cpu-bind=cores --mem=4200M python3 tools/v046_pair_search.py "$OLD" "$NEW" \
  "$RUN/bench-large/cache" "$RUN/bench-large/y" "$RUN/bench-large/fold-73" "$RUN/paired-medium" \
  --threads 2 --memory-mb 768 --probes 16 --mc-tol .45 --slq-depth 24 --trace-rank 12 \
  --slq-tol .005 --score-prediction yhat --repeats 3 --resume
~~~

15 万个体的 12 万参考、5 万 SNP 作业均使用同一缓存、表型和折表。每个 attempt 的 inputs.tsv 和证据包 external-inputs/wide-cache 保留指纹。原始 SNP 文本约 14 GiB。重建可调用同一固定种子生成器。重新生成到不同路径时，源路径或缓存格式会改变 manifest 摘要，应分项核对源文件、表型和折表的 SHA-256。

~~~bash
WIDE="$RUN/A-150000-50000-9"
srun -n1 -c1 --mem=4G env PYTHONPATH="$PWD/tools" python3 -c 'from pathlib import Path; from pcg_scale import generate; import sys; generate(Path(sys.argv[1]),150000,50000,9,False)' "$WIDE"
srun -n1 -c2 --mem=8G "$OLD" prepare --ped "$WIDE/ped.tsv" --snp "$WIDE/snp.tsv" --omics "$WIDE/omics.tsv" --snp-format 2bit --out "$WIDE/cache"
srun -n1 -c16 --cpu-bind=cores --mem=68G python3 tools/v046_pair_search.py "$OLD" "$NEW" \
  "$WIDE/cache" "$WIDE/large.tsv" "$WIDE/large-folds.tsv" "$RUN/paired-wide" \
  --threads 8 --memory-mb 65536 --probes 8 --mc-tol .025 --repeats 3 --resume
~~~

亲本缓存、独立 3 列系谱核乘、多性状预条件器及批量 RHS 的编译运行见 [性能脚本](../performance/traits.sh)。可恢复配对作业的资源及参数见 [调度脚本](../performance/pairs.sh)。归档保留各次真实 attempt 的数据，包括失败尝试。

## 检测器、寿命和证据包

每批分别使用新构建目录。将 NEW_SHA 设为各批提交并更换 AUDIT 输出目录，可逐批复现。使用 Clang、独立 TSan、可用的 LSan 和 Valgrind。

~~~bash
AUDIT="$RUN/audit-final"
srun -n1 -c2 --mem=2200M bash validation/v043/batch.sh "$AUDIT" "$NEW_SHA"
srun -n1 -c2 --mem=1200M bash validation/v043/lifetime.sh "$AUDIT"
~~~

本机完整运行树为 runs/v046。base 是 0.4.5 新编译基线，p1、p2 分别为功能批和重构批，final 为终版，audit-1/2/3 为逐批检测。EVIDENCE/state.json 记录封包时间和采样到的终态。snapshot 可在宽作业进行时封包，每个正在写入的文件仅取打开时已有的字节。final 要求中等与宽作业各六个臂的退出记录、完整检测器日志、独立 R、部署和寿命记录。非零退出码原样保留。

~~~bash
python3 tools/v046_archive.py create runs/v046 dist/fsblup-0.4.6-validation-snapshot.tar.gz --mode snapshot
python3 tools/v046_archive.py verify dist/fsblup-0.4.6-validation-snapshot.tar.gz
python3 tools/v046_archive.py create runs/v046 dist/fsblup-0.4.6-validation.tar.gz --mode final
python3 tools/v046_archive.py verify dist/fsblup-0.4.6-validation.tar.gz
tar -xOzf dist/fsblup-0.4.6-validation.tar.gz EVIDENCE/state.json
~~~

EVIDENCE/manifest.tsv 给出每个成员的路径、字节数、SHA-256 和首份载荷。相同内容和权限的文件用标准 tar 硬链接去重，完整解包后仍可按各自路径读取。verify 解码整个 tar 并校验全部载荷和硬链接。排除项见 EVIDENCE/omissions.tsv。保留实际原始输入、参考/候选 ID、命令、输出、折分数、预算、PCG、诊断及缓存清单。构建树对象、安装好的 R 库和可由同批原始输入重建的特征缓存二进制省略。
