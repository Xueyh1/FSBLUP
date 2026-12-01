# Reproducing the 0.4.7 experiments

The implementation under test is commit `eff8bba`. The baseline is `19425fed5b7e069e181cfd3b49436c3ba983adb5`. Subsequent commits add evidence and experiment drivers. Invoke the commands below from the reporting checkout's `cpp` directory. Use a new absolute experiment directory. Record `sacct` terminal states alongside the output directories.

```bash
r=/absolute/path/to/fresh-experiment
mkdir -p "$r"
export ARMADILLO_INCLUDE_DIR=/path/to/include-containing-armadillo
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sbatch -c6 --mem=10G validation/v047/reproduction/baseline.sh "$r/base"
for mode in release asan tsan lsan memcheck; do
  sbatch -c4 --mem=8G validation/v047/reproduction/debug.sh eff8bba "$mode" "$r/$mode"
done
sbatch -c1 --mem=2G validation/v047/reproduction/controls.sh "$r/controls"
```

The Release debug job generates the deployment input using the tested CLI, then executes 1,000 iterations in the same process. The native test accepts an optional directory containing the 192-individual cache and phenotype. Its output includes warm heap allocation, RSS, PSS, file descriptors and thread count.

After both builds complete, the numerical experiment regenerates the 16 baseline searches from the independent SciPy profile and reconstructs the per-ID reference. The fixed-weight sweep isolates the effect of changing the initial prefix from that of changing the maximum.

```bash
old="$r/base/build/fsblup"; new="$r/release/build/fsblup"
python3 tools/v046_profile_audit.py "$old" "$r/oracle-input"
python3 tools/v046_refit_budget.py "$old" "$r/oracle-input" "$r/fixed-prefix-old"
python3 tools/v047_final_audit.py "$new" "$r/oracle-input" "$r/deployment"
python3 tools/v046_refit_budget.py "$new" "$r/oracle-input" "$r/fixed-prefix-new"
bash validation/v047/reproduction/covariance.sh "$old" "$new" "$r/BC"
```

For the official example, provide the extracted A/G/O and phenotype tables in `OFFICIAL`, a UBI 9 minimal root in `UBI9`, and an R library containing Matrix 1.7-0 and rrBLUP 4.6.3. The packaging job checks the installed ELF byte-for-byte against the archive member, runs it in the clean root without R, and compares the official run with the independent R and GLS outputs.

```bash
bash validation/v047/reproduction/official.sh "$old" "$OFFICIAL" "$r/official-base"
bash validation/v047/reproduction/package.sh "$r/release" "$UBI9" "$OFFICIAL" "$r/official-base/R" "$r/package"
```

Each wide Slurm job runs all arms on its own fixed CPU mask in the same allocation. The public launcher accepts a fresh remote destination, the cache plus phenotype and folds, and both verified binaries. It transfers the runtime libraries used by these binaries. The reporting tool verifies every successful arm's exported hashes, 120,000 reference IDs, 30,000 candidate IDs and per-ID predictions before computing top-k overlaps. A failed arm contributes its exit code to the status table.

```bash
bash validation/v047/reproduction/wide-stage.sh "$SSH_ALIAS" "$REMOTE_DIR" "$WIDE_INPUTS" "$old" "$r/package/install/bin/fsblup" | tee "$r/wide-jobs.txt"
# After all three jobs reach terminal states
rsync -a "$SSH_ALIAS:$REMOTE_DIR/attempt-*" "$r/wide-results/"
python3 tools/v047_wide_report.py "$r/wide-results" "$r/wide-report" --completed-jobs "$r/wide-jobs.txt"
```

To regenerate the 150,000-row synthetic cohort, run the following in an allocation with sufficient disk space for the roughly 14 GiB uncompressed SNP text, starting with a new `WIDE_INPUTS` directory. The generator uses seed 274. Compare the phenotype, folds, G/O payloads, IDs and feature statistics against the recorded hashes. Rebuilding in a different directory or at a different time changes the input path strings and execution-time metadata in the cache receipts.

```bash
srun -n1 -c1 --mem=4G env OPENBLAS_NUM_THREADS=1 PYTHONPATH="$PWD/tools" python3 -c 'from pathlib import Path; from pcg_scale import generate; import sys; generate(Path(sys.argv[1]),150000,50000,9,False)' "$WIDE_INPUTS"
srun -n1 -c2 --mem=8G "$old" prepare --ped "$WIDE_INPUTS/ped.tsv" --snp "$WIDE_INPUTS/snp.tsv" --omics "$WIDE_INPUTS/omics.tsv" --snp-format 2bit --out "$WIDE_INPUTS/cache"
```

The original 15×2-fold schedule uses the shipped eight-thread policy, seed 42, 65,536 MiB and a CV ceiling of 240 logical probe prefixes. The full data and fold fingerprints are in [the baseline manifest](baseline/wide-inputs.sha256). The private loader used for the second cluster's comparison is separate from the distributed glibc 2.34 package.

[Baseline build](baseline) · [Full-population REML and budgets](deployment/README.md) · [Covariance and assay sensitivity](covariance/README.md) · [Detector controls](controls) · [Official package check](package)

[Verified nine-arm wide report](wide/README.md) · [All instrumented suites and the original failure](debug/README.md) · [Mask-specific independent trait fits](traits/README.md)
