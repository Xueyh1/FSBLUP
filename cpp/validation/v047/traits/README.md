# Shared operators for independent traits

The C++ entry point `fit_trait_groups(population, ids, design, responses, options, workers)` fits each column of the response matrix as a separate single-trait model. Rows are in target-ID order, and a NaN marks an unobserved response. The result preserves the input column and ID order. Each distinct ordered reference set gets a restricted training and cross operator, a balanced fixed-effect design and, when requested, its own Nyström basis. Only traits with the same reference set share these objects. Each trait independently estimates variance components and solves its mixed model. A failed member raises an exception to the caller after outstanding workers are joined.

A prepared cache-backed fit owns the backing file descriptors, metadata and atomic I/O counters. Renaming or replacing the cache directory leaves the old plan attached to the verified inodes. An in-place payload modification fails an inode size/time check. This Linux implementation opens independent file positions using `/proc/self/fd`. A custom user-supplied kernel must own its captures. User-supplied event and accounting callbacks must remain valid and support concurrent calls when the caller requests concurrent trait fits. Response-specific CV checkpoints are discarded before a trait plan is retained.

The existing CLI accepts `--design-panel auto` for PCG. The default remains one RHS. At 32 or more training rows the automatic policy tries up to 16 design columns for explicit stream storage and up to twice the measured BLAS width (maximum 16) for explicit resident storage. It caps the selected power of two using the available workspace and number of design columns. When storage itself is auto, the solver starts with the resident preference and the feature planner resolves retention separately. A grouped call caps worker count by the number of traits in the group, solver and feature workspace, and CPU affinity divided by the configured BLAS width. The caller configures OpenBLAS once before the operation. A call uses one active reference group at a time.

## Numerical and resource measurements

The cache-backed test retained a population across destruction of its opening cache, replaced its directory, triggered an in-place payload error, and compared asynchronous fits with separate per-trait solves on two reference masks. In Slurm job 36105, 1,000 four-response batches, each including an intentional damaged-cache rejection, returned to 10 file descriptors, one thread and 456,000 live allocator bytes at every recorded checkpoint. RSS stayed at 19,292 KiB. PSS ranged from 7,796 to 8,706 KiB. The complete series is in [lifecycle.tsv](lifecycle.tsv).

The panel grid uses 480 founders, 512 two-bit SNPs, 32 numeric omics features, 16 design columns and four responses. Each of the two reference sets has 120 rows. The sets overlap on 119 rows. Weights are (.25,.5), the variance ratio is fixed at .7, the per-call budget is 128 MiB, and the Nyström rank is 12. The two independent numerical references are a fresh 0.4.6 scalar-PCG run and a NumPy reconstruction from the raw SNP and omics tables. The latter constructs the full regularized K, solves dense generalized least squares, estimates Vu and Ve at the fixed ratio and predicts all 480 IDs. Every configuration checks all four outputs for every ID against both references.

Wall time covers cache authentication, kernel and preconditioner setup, training and prediction. Per-ID TSV serialization follows the measured interval. Feature bytes are logical payload reads and can be served from the page cache. Read and decode seconds are summed across active workers and can overlap in wall time. RSS is the process high-water mark. The true residual ratio is the maximum across accepted PCG solves of the recomputed residual norm divided by the requested stopping tolerance. Nominal width 0 in the tables means auto. All runs share the eight physical cores named in the environment log. Each configuration has one warm-up followed by five timed, seeded, interleaved repetitions.

### Fixed-ratio panel grid

Job 5702564 completed all 444 runs on cnode1015 (Intel Xeon Gold 6348, cores 28–35), including 74 warm-ups. The computed u and yhat differed from scalar 0.4.6 by at most 3.33e-16 and 4.44e-16. Vu and Ve matched exactly. Against the independent full-matrix GLS the maxima for u, yhat, Vu and Ve were 8.97e-12, 9.83e-12, 3.65e-14 and 2.55e-14. The largest accepted true-residual ratio was 0.988185. Process peak RSS ranged from 19,132 to 20,364 KiB. The 444 SHA-256 receipts resolved to three distinct per-ID prediction payloads. All three digests were verified after collection. For each of the four traits, the order of its 360 unphenotyped candidates matched the independent GLS throughout, including every member in the top 4, 18 and 36. [Candidate ranking comparisons](rankings.tsv)

The table gives median wall seconds at one BLAS thread. Each row fits four responses and solves 68 RHS. In the independent and operator-only rows Nyström is rebuilt for every response. Sharing its factor reduces operator columns from 1,374 to 1,350. On resident data that step alone took 0.2051 s compared with 0.2005 s using just the shared restricted operator. The reduction in operator columns did not produce a resident time saving at this size.

| Configuration | Stream s | Resident s |
|---|---:|---:|
| 0.4.6 independent, scalar | 28.7370 | 0.2463 |
| 0.4.7 rebuild population per trait, scalar | 0.7316 | 0.2069 |
| 0.4.7 one population, independent restrictions, scalar | 0.7323 | 0.1986 |
| Reuse restricted operators per mask, scalar | 0.7234 | 0.2005 |
| Also reuse Nyström per mask, scalar | 0.7174 | 0.2051 |
| Shared Nyström, panel 4 | 0.3477 | 0.1510 |
| Shared Nyström, auto, one worker | 0.2578 | 0.1824 |
| Shared Nyström, auto, two workers | 0.1954 | 0.1615 |

Streamed scalar, panel 4 and automatic width 16 read 123,310,080, 41,840,640 and 21,381,120 logical feature bytes. At one worker the corresponding median two-bit decode times were 0.4276, 0.1515 and 0.0695 s. On resident data sharing restrictions reduced feature reads from 737,280 to 645,120 bytes. Increasing BLAS threads did not consistently improve wall time. With two requested outer workers, the stream auto medians at 1/2/4/8 BLAS threads were 0.1954/0.2628/0.2807/0.3857 s. Resident medians were 0.1615/0.1767/0.1379/0.3081 s. The eight-thread setting used a single worker. The complete medians, median absolute deviations, ranges, RSS and numerical errors are in [panel-summary.tsv](panel-summary.tsv). Individual measurements, including warm-up, are in [panel-runs.tsv.gz](panel-runs.tsv.gz).

File-system behavior accounted for much of the cross-version scalar difference on this cluster. In a separate instrumented comparison on cnode1015 (5702719), both versions made 5,348 payload reads totalling 123,494,400 bytes. The 0.4.6 file opens and closes consumed 4.492 and 3.980 s in 5,397 and 5,379 calls. In 0.4.7 these operations consumed 0.057 and 0.039 s in 5,400 and 5,382 calls. Reopening the pinned inode via procfs avoided repeated resolution through the shared file-system pathname. The instrumented wall times were 9.386 and 0.687 s. These separate traced timings are excluded from the five-run medians. The magnitude of the cross-version improvement depends on the file system. [Syscall totals](file-syscalls.tsv)

### Independent variance estimates

The 24-ID cache fixture supplied two 16-reference masks for four responses. With a 200-update and 128-probe stochastic budget, each of the four exact AI/EM × Jacobi/Nyström configurations completed all responses. Hutchinson completed two independent responses per configuration. An inseparable four-response result raised the original numerical failure when another member failed. An additional 20,000-update cap on the original responses (5702579, 21 min 13 s) still left the same two Hutchinson traits unscored. EM with Nyström spent 7,971,834 kernel columns on trait 0 and 1,461,334 on trait 3 before exhausting 128 probes. Increasing the iteration limit alone did not recover these fits. A second case used the two individually successful responses in both units, with separately scaled copies sharing their respective reference masks. Exact and stochastic AI/EM completed every combination with genetic-zero estimates.

On the positive genetic-variance endpoint, Jacobi completed all four traits under exact and Hutchinson AI/EM. For the first trait, exact AI gave Vu=0.38058144940037814, Ve=0. The stochastic AI estimate was 0.38058144940037808, Ve=0. Within each configuration, shared and independent solves had exactly equal u, yhat, Vu, Ve and restricted log-likelihood. Nyström at the same endpoint failed in independent and grouped runs with nonpositive PCG curvature or an iteration limit for X0.

An additional interior-peak case assigned each orthogonal error contrast squared amplitude λᵢ+0.5, where λᵢ is its restricted kernel eigenvalue. This yields the exact maximum at Vu=1, Ve=0.5 for either reference mask. Both exact estimators recovered those values. At 128 probes Hutchinson AI exhausted the precision budget and Hutchinson EM reached the 200-update limit. Successful grouped comparisons and empty comparisons appear separately in [variance-pairs.tsv](variance-pairs.tsv). The raw states contain all failure reasons and work counters. [Model states](variance-states.tsv) · [Per-ID estimates](variance-predictions.tsv.gz)

## Reproduction

From the `cpp` directory, configure and build both revisions in Release mode. Each snapshot has the checked-out C++ in `SNAPSHOT/cpp` and its CMake build in `SNAPSHOT/build`. The prior snapshot is `19425fed5b7e069e181cfd3b49436c3ba983adb5` and the measured release is `eff8bbadc0559bbe2ca37503d9907795eaf2da48`.

```sh
sbatch -o panel-%j.log validation/v047/traits/run.sh PRIOR RELEASE NEW_OUTPUT
sbatch -o variance-%j.log validation/v047/traits/variance.sh RELEASE NEW_VARIANCE
python3 validation/v047/traits/summarize.py NEW_OUTPUT/grid/results.tsv NEW_OUTPUT/summary.tsv
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RELEASE/build/trait_group_test RELEASE/cpp/tests/data 1000
```

The [compressed raw results](raw-results.tar.xz) retain measured data, commands, decoded prediction objects, all subprocess and allocation statuses, file traces and row-level variance results. Its 1,064 file checksums were verified after packaging. An early launcher (5702573) changed the working directory during hash verification, then could not open its redirected model log. Its nonzero exit and available files are included. The corrected launcher completed as 5702579.

The cross-host run used [remote.slurm](remote.slurm) with the locally built benchmark executables and the pinned runtime used for the release experiment. The driver writes the precise affinity, BLAS width and argv for every invocation. A content-addressed gzip object stores each distinct prediction table once, and a SHA-256 receipt in each run directory identifies the lossless payload.
