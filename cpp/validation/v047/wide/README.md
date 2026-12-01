# 150,000-individual Slurm comparison

9 of 9 arms published complete verified predictions for 120,000 references and 30,000 candidates. The raw phenotype file, two-fold table, 50,000-SNP cache, seed 42, eight BLAS threads and 65,536 MiB CLI budget were held fixed. Wall time includes a fresh CLI process, its own cache integrity verification, CV, final estimation, prediction and file output. The external input/library/binary SHA checks and any time waiting for installation occur outside that measurement.

| Job | Node | CPU mask | Arm | Wall s | Peak RSS GiB | Scored at any precision / target precision / eligible | α, β | RMSE |
|---|---|---|---|---:|---:|---:|---|---:|
| attempt-5701098-0 | cnode1010 | 0-7 | uniform | 7767.97 | 45.81 | 8 / 8 / 8 | 0.5, 0.25 | 1.509343671 |
| attempt-5701098-0 | cnode1010 | 0-7 | legacy | 10289.51 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |
| attempt-5701098-0 | cnode1010 | 0-7 | optimized | 9275.87 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |
| attempt-5701099-0 | cnode1010 | 8-15 | uniform | 7616.67 | 45.81 | 8 / 8 / 8 | 0.5, 0.25 | 1.509343671 |
| attempt-5701099-0 | cnode1010 | 8-15 | legacy | 10132.73 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |
| attempt-5701099-0 | cnode1010 | 8-15 | optimized | 9286.50 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |
| attempt-5701100-0 | cnode1010 | 16-23 | uniform | 7737.68 | 45.81 | 8 / 8 / 8 | 0.5, 0.25 | 1.509343671 |
| attempt-5701100-0 | cnode1010 | 16-23 | legacy | 10182.44 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |
| attempt-5701100-0 | cnode1010 | 16-23 | optimized | 9366.80 | 45.83 | 8 / 4 / 4 | 0.5, 0.25 | 1.509343671 |

| Arm | Complete triplets | Wall median ± MAD, s | Median RHS | Median matvec | Median logical feature GiB |
|---|---:|---:|---:|---:|---:|
| uniform | 3 | 7737.68 ± 30.29 | 238 | 14640 | 25.61 |
| legacy | 3 | 10182.44 ± 49.71 | 286 | 17428 | 37.56 |
| optimized | 3 | 9286.50 ± 10.63 | 286 | 15468 | 38.26 |

[Per-job costs](cost.tsv) · [Terminal status](status.tsv) · [Stage and I/O counters](stages.tsv) · [All paired ID and ranking comparisons](predictions.tsv) · [Within-arm repeatability](repeatability.tsv)

Uniform and legacy staged use the 0.4.6 ELF. Competitive staged uses the installed 0.4.7 ELF, including its cache and refit changes. The same-version medium experiment measures the incremental effect of prefix reuse. Each wide allocation retained its CPU mask across arms. All comparisons use this single cache, fold realization and probe seed. Concurrent replicates on the same physical host can share memory bandwidth and the filesystem page cache. The arm orders were uniform–legacy–optimized, legacy–optimized–uniform, and uniform–optimized–legacy. The optimized arm never ran first. The cv_probes column counts logical prefix entries across attempted fits; reused and newly needed entries have separate columns. Measured operator work appears in RHS and matvec columns.

For uniform versus legacy, the maximum absolute difference over every matched pair and ID was 0 for u and 0 for yhat. Minimum observed shared top-1%, 5%, 10% counts were 300, 1500, 3000 out of 300, 1500, 3000 respectively.

For uniform versus optimized, the maximum absolute difference over every matched pair and ID was 0 for u and 0 for yhat. Minimum observed shared top-1%, 5%, 10% counts were 300, 1500, 3000 out of 300, 1500, 3000 respectively.

For 3 matched optimized versus uniform runs, median paired wall-time difference was +1629.12 s (MAD 40.71 s). The median within-job time ratio was 1.2105. 3 of those pairs had exactly equal per-ID u and yhat. [Paired wall times](paired-wall.tsv)

For 3 matched optimized versus legacy runs, median paired wall-time difference was -846.23 s (MAD 30.59 s). The median within-job time ratio was 0.9165. 3 of those pairs had exactly equal per-ID u and yhat. [Paired wall times](paired-wall.tsv)

## Receipt verification

Remote Slurm jobs 5701098, 5701099 and 5701100 each exited 0:0. The initial local collector (36107) copied only the first job: SSH consumed subsequent job IDs on the loop's standard input. Its three-arm export was retained under the run directory. Import 36511 iterated over arrays of job and attempt IDs and required the exact requested inventory. The three-arm negative control then failed with the six missing arms listed. All nine accepted measurements, 36 output hashes, raw paired ID deltas and derived tables were checked against a second collection. Every arm's predictions.tsv has the same SHA-256.
