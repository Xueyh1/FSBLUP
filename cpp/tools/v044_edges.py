import argparse, subprocess
from pathlib import Path
import numpy as np
from v044_selection import table, read

p = argparse.ArgumentParser()
p.add_argument("exe", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
d = a.out
d.mkdir()
data = Path(__file__).resolve().parents[1] / "tests/data"
ids = [r["ID"] for r in read(data / "ped.tsv")]
n = len(ids)
assert n == 24
# 50% missing, integer and fractional imputation; monomorphic retained,
# all missing and more-than-half missing filtered.
x = np.full((n, 5), -9)
x[:12, 0] = [0, 1, 2] * 4
x[:12, 1] = [0] * 8 + [1] * 2 + [2] * 2
x[:, 2] = 2
x[:11, 4] = 1
table(
    d / "snp",
    ["ID", "integer", "fractional", "mono", "empty", "filtered"],
    ([k, *row] for k, row in zip(ids, x)),
)
opt = [
    "--ped",
    data / "ped.tsv",
    "--snp",
    d / "snp",
    "--omics",
    data / "omics.tsv",
    "--grm-method",
    "vanraden-observed",
]


def call(cmd, ok=True):
    r = subprocess.run(list(map(str, [a.exe, *cmd])), capture_output=True, text=True)
    assert (r.returncode == 0) == ok, r.stderr
    return r.stderr


call(["prepare", *opt, "--snp-format", "2bit", "--out", d / "cache"])
t = read(d / "cache/G.stats.tsv")
assert [int(r["keep"]) for r in t] == [1, 1, 1, 0, 0]
assert [float(r["impute"]) for r in t[:3]] == [1, 0.5, 2]
mat = read(d / "cache/sources.tsv")
assert all(r["grm_method"] == "vanraden-observed" for r in mat)
msg = call(
    [
        "fit",
        "--cache",
        d / "cache",
        "--grm-method",
        "legacy-aghmatrix",
        "--pheno",
        data / "pheno.tsv",
        "--trait",
        "trait",
        "--alpha",
        0,
        "--beta",
        1,
        "--out",
        d / "mismatch",
    ],
    False,
)
assert "differs from cache" in msg
table(d / "zero", ["ID", "mono"], ((k, 2) for k in ids))
for command in ("prepare", "build"):
    err = call(
        [
            command,
            "--ped",
            data / "ped.tsv",
            "--snp",
            d / "zero",
            "--omics",
            data / "omics.tsv",
            "--grm-method",
            "vanraden-observed",
            "--out",
            d / command,
        ],
        False,
    )
    assert "no usable" in err
