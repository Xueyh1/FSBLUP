# Calibration, projection and prospective prediction

Slurm jobs 36061 and 36062 built the diagnostic change (9f37179, 33/33 CTest) and compared it with the freshly built 19425fe baseline. Each fit used one BLAS thread. From `cpp`, run the following with a new result directory.

```bash
sbatch -c2 --mem=3G validation/v047/reproduction/covariance.sh "$BASE" "$NEW" "$OUTPUT"
```

The synthetic family has 512 individuals, 48 genotypes and 16 omics assays. Alternate IDs among the first 64 provide 32 training records and 32 candidates. Both independent GLS solves use an intercept, the same trait and λ=4. Cholesky of the training marginal matrix succeeded in both calculations. The raw kernel is indefinite. The raw GLS calculation quantifies sensitivity, and only the corrected fit supplies model predictions.

| Pedigree, (α, β) | nearPD change relative to jittered K | Total change relative to raw K | Largest change in u / yhat | Candidates shared at top 1 / 2 / 4 |
|---|---:|---:|---:|---:|
| Unrelated, (2, −1) | 0.1701602072 | 0.1701604018 | 1.41559 / 1.41181 | 1 / 1 / 2 |
| Connected, (.2, .4) | 0.0287532343 | 0.0287532516 | 0.03536 / 0.04241 | 0 / 2 / 3 |

The often cited 17% result refers to the signed-weight, unrelated-pedigree case. In both examples the operator and dense results agree with independent GLS on the deployed kernel to 6×10⁻¹². Top counts use ceil and stable input order for exact ties. The 16 MiB request failed before the dense certificate in both cases. The 96 MiB operator request completed. See the paired `sensitivity.tsv`, `exits.tsv` and per-ID tables in `old` and `new`.

In mode B, rescaling O by 1.2 under match-moments changed neither the matrix nor predictions beyond roundoff. A negative fitted slope (−4.91838) passed strict Cholesky on this fixture. A separate indefinite O failed strict certification and needed a 40.8351% projection under nearPD. The new dimensionless moment gaps diagnose sensitivity to cancellation and weak genomic contrast independently of the units of the slope. Gss and K have separate correction records.

The forward fold exported both u and yhat, their physically training-only external counterparts, and the RMSE computed from each scoring target. The G-only endpoint was tested on the same missing-assay candidates. The FPKM example additionally changes the retain/drop decision for a rare feature when masking validation assays. Full inputs, negative-case stderr, commands and original output files are retained under `runs/v047/science/paired`.
