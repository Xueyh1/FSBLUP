# 0.4.7 检测器与同进程寿命实测

生产代码提交为 `eff8bbadc0559bbe2ca37503d9907795eaf2da48`。第一次完整运行时，Release、ASan+UBSan、独立 TSan 和独立 LSan 各通过 35/35。Valgrind Memcheck 通过 34/35，唯一失败项为 `trait_groups`。修订资源采样测试后，五种模式各重新通过 35/35。复测只重编 `trait_group_test`，每种模式的 fsblup ELF 均与各自首次运行时逐字节一致。suites.tsv 的 source 列为对应应用的代码提交，test_source 列为夹具提交。复测夹具取自 `8313ee0c588e960cec92003374631cdac46fa3d2`。[原始状态与二进制摘要](original-suites.tsv) · [复测结果](suites.tsv) · [编译器、库和编译参数](toolchains.tsv)

| 模式 | 首次作业 | 首次通过 | 首次 CTest 秒 | 全量复测作业 | 复测通过 | 复测 CTest 秒 | 复测 CLI 子进程 / 非零退出 |
|---|---:|---:|---:|---:|---:|---:|---:|
| release | 36094 | 35/35 | 5.48 | 36433 | 35/35 | 10.09 | 305 / 60 |
| asan | 36095 | 35/35 | 19.98 | 36435 | 35/35 | 37.45 | 305 / 60 |
| tsan | 36096 | 35/35 | 32.81 | 36434 | 35/35 | 48.11 | 305 / 60 |
| lsan | 36097 | 35/35 | 12.14 | 36436 | 35/35 | 25.57 | 305 / 60 |
| memcheck | 36098 | 34/35 | 3348.41 | 36432 | 35/35 | 592.60 | 305 / 60 |

首次作业各分配 4 个逻辑 CPU 和 8 GiB。全量复测为 4 GiB，Memcheck 用 4 个逻辑 CPU，其余各用 2 个。OpenBLAS 和 OMP 均设为一线程。表中的秒数取自 CTest，包括完整的测试用例和进程启动。编译与作业总墙钟另见会计记录。各模式使用的 CPU 亲和性及 Slurm 参数保存在对应目录的 slurm.log 中。[复测逐项用时](cases.tsv) · [Slurm 会计记录](slurm.txt)

## 首次失败与定位

作业 36098 中，原生测试程序 trait_group_test 以 1 退出，CTest 以 8 退出，其 Python 包装器以 1 退出。最后一条计量显示第 0 轮为 11 个文件描述符、1 个线程。第 2 轮报 `trait batch resource leak`，没有打印失败字段或终值。Valgrind 的子进程错误标记未触发。导致该次计数不符的具体对象无法由原日志追溯。[原始 CTest](original-failure/ctest.log.gz) · [逐项完整输出](original-failure/LastTest.log.gz) · [失败退出码](original-failure/failure.tsv)

原测试二进制随后连续 3 次在相同 Memcheck 包装器下通过。单独实验观察到已 join 线程的 TID 短时保留在 /proc/self/task 中。原生 20,000 次有 18 次，Memcheck 2,000 次有 1 次，后者在 436 微秒内消失。该行为可以触发原先的一次性计数断言。修订夹具仍立即核对 FD，并在任务条目未回落时最多观察 100 ms，记录即刻值与终值。阳性对照要求持续打开的文件和活动线程均可被检出。[隔离复现、原始测量与控制](../traits/resource-check/README.md)

生产程序故意拒绝的输入包括 PCG 迭代超限、探针不足、缓存损坏、无法认证的核、短写及日志失败。五套 CTest 对这些场景都核验了预期退出。Python 驱动的每个 fsblup 子进程记录了参数与退出码，非零时保留夹具捕获的 stderr。其余原生 CTest 直接在各检测器下运行。Memcheck 对子进程使用独立错误码 99 和持久错误标记，可在夹具本身只检查非零退出时识别检测器报错。[各夹具 CLI 退出计数](cli-exits.tsv) · [非零退出原因](nonzero-children.tsv)

## 生命周期

Release 在 6 轮通用预热和一次真实部署预热后执行 1000 轮。每轮覆盖成功构核、失败及重试、共享性状算子、训练掩码、缓存对象和真实部署恢复。固定种子样例在全群 8 个初始探针耗尽后以 16 个探针完成预测。程序每 10 轮读取 /proc/self/task、/proc/self/fd、smaps_rollup 和 mallinfo2，共 101 条采样。

| 项目 | 预热后 | 第 1000 轮 | 采样峰值 | 最后 200 轮最小 / 最大 |
|---|---:|---:|---:|---:|
| allocated_bytes | 433904 | 447760 | 447760 | 447760 / 447760 |
| rss_KiB | 21492 | 25940 | 26016 | 25928 / 26016 |
| pss_KiB | 10429 | 15050 | 16191 | 15032 / 15530 |
| fds | 4 | 4 | 4 | 4 / 4 |
| threads | 1 | 1 | 1 | 1 / 1 |

allocated_bytes 取 glibc 的 uordblks+hblkhd，最后 200 轮稳定。RSS/PSS 受分配器保留页、共享库与内核记账影响。Release 寿命测试与独立 Memcheck 的专用临时目录退出后均为空。[全部采样](lifetime.tsv) · [末段范围](lifetime-range.tsv) · [临时目录检查](temporary-directories.tsv)

独立寿命进程在 Slurm step 36107.2 下接受 Memcheck 检查，预热后重复两轮相同的真实部署与跨性状操作。起末均为 4 个 FD、1 个线程。实际退出码 0，墙钟 59 秒，步骤峰值 RSS 为 274640 KiB。Memcheck 报告 0 错误，直接、间接、可能丢失及 suppressed 均为 0。进程退出时仍可达 165818 字节，共 3248 块。全部 713 条可达记录的栈包含 libcrypto.so。另一份相同用途的作业 36108 在启动前撤销。[退出堆分类](heap-at-exit.tsv) · [分配栈统计](reachable-stacks.tsv) · [完整原始日志](independent-memcheck.log.gz) · [起末样本](independent-lifetime.tsv)

本轮对照作业为 36065。单独 ASan、UBSan、LSan 及组合 sanitizer、TSan、Memcheck 均检测到相应越界、溢出、泄漏或竞争。阴性均返回 0，阳性均以非零退出并匹配预期错误签名。泄漏对照分配了 79 字节。[逐个对照及退出码](controls.tsv) · [对照原始记录](../controls)

## 复现

从 cpp/ 目录运行。AUDIT、REPLAY、CONTROLS 应指向新的输出路径。两轮作业的编号会分别写入相应目录的 jobs 文件。首次 Memcheck 的计数异常具有间歇性。

```bash
export AUDIT=$PWD/runs/v047/new-first REPLAY=$PWD/runs/v047/new-retest CONTROLS=$PWD/runs/v047/new-controls
export ARMADILLO_INCLUDE_DIR=/storage2/xueyh/TempWork/20261126_fsblup_cpp/FSBLUP/cpp/.deps/include
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
app=eff8bbadc0559bbe2ca37503d9907795eaf2da48
fixture=8313ee0c588e960cec92003374631cdac46fa3d2
mkdir -p "$AUDIT" "$REPLAY"
echo "$app" > "$AUDIT/revision"
echo "$fixture" > "$REPLAY/revision"
for mode in release asan tsan lsan memcheck; do
  job=$(sbatch --parsable -n1 -c4 --mem=8G validation/v047/reproduction/debug.sh "$app" "$mode" "$AUDIT/$mode")
  echo "$mode ${job%%;*}" >> "$AUDIT/jobs"
done
srun -n1 -c2 --mem=2G bash validation/v047/reproduction/controls.sh "$CONTROLS"
wait_for_jobs() {
  ids=$(awk '{print $2}' "$1" | paste -sd,)
  while squeue -h -j "$ids" | read -r active; do sleep 15; done
}
wait_for_jobs "$AUDIT/jobs"
```

```bash
export DEBUGINFOD_URLS=''
for mode in release asan tsan lsan memcheck; do
  cpus=2; if [ "$mode" = memcheck ]; then cpus=4; fi
  job=$(sbatch --parsable -n1 -c"$cpus" --mem=4G --wrap="python3 validation/v047/reproduction/retest.py '$AUDIT/$mode' '$REPLAY/$mode' '$fixture' '$mode'")
  echo "$mode ${job%%;*}" >> "$REPLAY/jobs"
done
mkdir "$AUDIT/memcheck/vg-step-tmp"
TMPDIR="$AUDIT/memcheck/vg-step-tmp" srun -n1 -c1 --mem=1G valgrind --tool=memcheck --leak-check=full --show-leak-kinds=all --errors-for-leak-kinds=definite,indirect --error-exitcode=99 "$AUDIT/memcheck/build/repeat_test" 2 "$AUDIT/release/lifecycle-input" > "$AUDIT/memcheck/independent-lifetime.tsv" 2> "$AUDIT/memcheck/independent-memcheck.log"
wait_for_jobs "$REPLAY/jobs"
python3 tools/v047_debug_report.py "$REPLAY" new-debug-report --prior-audit "$AUDIT" --lifecycle-dir "$AUDIT/release" --independent-memcheck "$AUDIT/memcheck" --controls "$CONTROLS"
```

本次独立 Memcheck 实际使用 runs/v047/p0-old 的固定种子中型输入，首次 Release 在其 lifecycle-input 中另生成输入。两个目录的原始系谱、SNP、组学、表型、真值、两份折表、缓存 G/O 数组与拓扑文件均逐字节相同。复现命令复用后一目录，原命令的绝对路径保留在完整 Memcheck 日志。首次五套的原 CTest、CLI、配置及编译缓存逐字节压缩保存于 original/，复测的原始 CLI JSON 行及测试重新编译命令在各模式子目录。汇总器还可使用 --original-executables 接受复测前留存的独立摘要进行比对。[首次摘要](original-executables.tsv) · [首次原始文件](original) · [检测器脚本](../reproduction)
