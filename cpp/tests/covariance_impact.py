"""Check dimensionless calibration warnings and the raw/jitter baselines without NumPy."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()


def matrix(path, names, off, increment):
    with path.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["ID", *names])
        for i, name in enumerate(names):
            w.writerow([name, *(off + increment * (i == j) for j in range(len(names)))])


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    ids = ["a", "b", "c", "d", "e", "f"]
    matrix(d / "A", ids, 0, 1)
    (d / "Y").write_text("ID\ty\n" + "".join(
        f"{name}\t{j if j < 4 else 'NA'}\n" for j, name in enumerate(ids)))
    for tag, g, o, expected in [
        ("negative", (0, 1), (1, -0.3), "negative slope"),
        ("small-denominator", (0, 1), (1, 1e-9), "small dimensionless omics"),
        ("small-numerator", (1e5, 1e-5), (0, 1), "small dimensionless genomic"),
        ("constant", (0, 1), (1, 0), "indistinguishable"),
    ]:
        matrix(d / "G", ids, *g)
        matrix(d / "O", ids[:3], *o)
        out = d / tag
        cmd = [exe, "fit", "--A", d/"A", "--G", d/"G", "--O", d/"O",
               "--pheno", d/"Y", "--trait", "y", "--alpha", ".5", "--beta", ".5",
               "--varcomp", "fixed", "--lambda", "1", "--b-calibration", "match-moments",
               "--write-k", "--pd-policy", "nearPD", "--log-level", "warn", "--out", out]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        assert expected in proc.stderr, (tag, proc.stderr)
        if tag == "constant":
            assert proc.returncode and not (out / "predictions.tsv").exists()
            continue
        assert proc.returncode == 0, proc.stderr
        diag = rows(out / "b_calibration.tsv")[0]
        for case, key in [("negative", "negative_slope"),
                          ("small-denominator", "ill_conditioned_denominator"),
                          ("small-numerator", "near_zero_genomic_contrast")]:
            assert int(diag[key]) == (tag == case), (tag, key)
        raw = [float(row[i]) for row in rows(out/"K_raw.tsv") for i in ids]
        used = [float(row[i]) for row in rows(out/"K.tsv") for i in ids]
        change = math.sqrt(sum((u-r)**2 for u, r in zip(used, raw)))
        relative = change / math.sqrt(sum(r*r for r in raw))
        m = rows(out/"model.tsv")[0]
        assert math.isclose(float(m["k_used_minus_raw_normF"]), change, rel_tol=1e-12)
        assert math.isclose(float(m["k_used_minus_raw_relative_normF"]), relative, rel_tol=1e-12)
        assert float(m["k_projection_relative_normF"]) == 0
