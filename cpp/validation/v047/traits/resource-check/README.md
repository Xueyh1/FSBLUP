# Resource sampler replay

Memcheck job 36098 returned application exit 1 from the two-cycle trait fixture. Its last resource row reported 11 descriptors and one task at cycle 0. The generic assertion at cycle 2 printed neither the current FD count nor the current task count. Its message cannot distinguish an open file, a live worker or a transient Linux task entry.

Three additional runs of the original executable with the original Memcheck wrapper and flags completed (36429). Three independently logged runs (36428) observed FD=10 and tasks=1 both immediately and after delays of 1, 5, 25 and 100 ms. Counts depend on inherited descriptors. A four-CPU job with the original counting method inspected every cycle for 180 cycles and observed no discrepancy (36430). Memcheck reported zero definite or indirect losses and zero errors for this run.

Job 36431 measured Linux task retirement separately from model code. The calling thread was pinned to CPU 23 and the spawned worker to CPU 57. The caller joined the worker, then checked its recorded TID under its own process in procfs. Of 20,000 native joins, 18 left a briefly visible task entry. Memcheck observed one such entry among 2,000 joins and it disappeared within 436 microseconds of the first observation. No task persisted to the 100 ms deadline. These data establish that the old immediate assertion can give a false positive. The actual failing field in 36098 was never recorded.

Commit `8313ee0` changes only the fixture. It establishes the thread baseline after a known joined thread has retired and sanitizer services have started. Its FD sampler explicitly excludes the descriptor of its own directory enumeration. It checks every sampled FD count immediately. If task count differs, it rechecks within a 100 ms deadline and records first and final counts separately. A deliberately held descriptor and worker must remain visible to the sampler throughout this deadline. Resource mismatches now report the cycle, both observed counts and both expected counts.

Run each fixture against its matching instrumented `libfsblup_core.a`, built from the production snapshot. The shell script hashes the library, release executable and new fixture source, compiles the fixture separately and runs 2 and 1,000 cycles.

```sh
for mode in release asan tsan lsan memcheck; do
    sbatch validation/v047/traits/check_resources.sh "$mode" runs/v047/audit-final "NEW/$mode" 8313ee0
done
c++ -O2 -std=c++17 -pthread validation/v047/traits/resource-check/join.cpp -o /tmp/fsblup-proc-join
srun -n1 -c4 /tmp/fsblup-proc-join 20000
srun -n1 -c4 valgrind --error-exitcode=99 /tmp/fsblup-proc-join 2000
```

ASan reported RSS 150,324 KiB after warm-up and 385,188 KiB at 1,000 cycles (36438). A separate run (36443) reused that exact ASan+UBSan executable and kept leak detection enabled. Disabling its freed-allocation quarantine changed the corresponding readings to 43,700 and 46,212 KiB. Both configurations returned nine FDs, one task and exit zero. Under the sanitizer allocators `mallinfo2` reported zero, so the recorded zero is not an estimate of live heap. The Release fixture recorded 464,432 live allocator bytes at warm-up and 464,480 at the final sample.

All five separately compiled fixtures completed the short case and the 1,000-cycle case with exit zero. Every checkpoint had nine FDs. TSan had two established tasks and all other builds had one. Among 205 checkpoints in the long runs, the initial counts already matched the expected values in every case. The extended Memcheck run took 685.35 seconds. It reported zero errors and zero bytes classified as definitely, indirectly or possibly lost. At exit it classified 165,818 bytes as still reachable. [Per-build lifetimes](lifetimes.tsv) · [107 verified raw test files](raw.tar.xz)
