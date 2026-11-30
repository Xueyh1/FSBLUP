"""Pack raw review and validation outputs, excluding build trees and the large input cache."""

import argparse, hashlib, tarfile
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("run", type=Path)
p.add_argument("dest", type=Path)
args = p.parse_args()
r = args.run
names = [
    "review",
    "before",
    "start.txt",
    "baseline-job.log",
    "base/ctest.log",
    "base/configure.log",
    "base/build.log",
    "prototype/configure.log",
    "prototype/build.log",
    "first/ctest.log",
    "first/hidden",
    "first/founders",
    "b2/ctest.log",
    "b2/selection",
    "b2/calibration",
    "final/ctest.log",
    "final/elf.sha256",
    "final/build.log",
    "final/official.json",
    "final/clean/smoke.log",
    "final/numeric",
    "final/solver-delta",
    "label-baseline",
    "first/rival",
    "final/rival",
    "pilot-wide",
    "rival-probe",
    "revisions",
    "pilot-attempt.tsv",
    "progress.tsv",
    "basincheck.py",
    "debug-jobs",
    "science-jobs",
    "final/peak-cost",
    "final/medium",
    "final/pairs",
    "final/assays",
    "final/selection",
    "final/calibration",
    "final/reassignment",
    "final/previous",
    "final/feature60000",
    "final/regression",
    "final/fold-labels",
    "final/stochastic-128",
    "final/large-floor",
    "final/singular.tsv",
    "final/connected",
    "wide-legacy",
    "wide-neighborhood",
    "wide-jobs",
    "third-tree",
    "b1-final-tests.log",
    "small-error.log",
    "pedigree.log",
    "official-input/example.zip",
]
for pattern in (
    "wide-neighborhood-nodefail-*",
    "wide-interrupted-*",
    "nodefail.tsv",
    "node-recovery.txt",
    "ubi-recovery.sha256",
    "retry-*.tsv",
):
    names.extend(p.relative_to(r) for p in sorted(r.glob(pattern)))
for path in sorted((r / "final/setup-check").iterdir()):
    if path.suffix in [".tsv", ".log"]:
        names.append(path.relative_to(r))
for path in sorted(r.glob("*.sh")):
    names.append(path.name)
for path in sorted(r.glob("*.log")):
    if path.name not in names:
        names.append(path.name)
for n in (1, 2, 3):
    sub = r / f"audit-{n}"
    for pat in [
        "*.log",
        "*.tsv",
        "controls/*.log",
        "controls/*.tsv",
        "valgrind/Testing/Temporary/LastTest.log",
    ]:
        names.extend(path.relative_to(r) for path in sorted(sub.glob(pat)))
for path in (r / "final/clean/official").glob("*.tsv"):
    if path.name not in ["K.tsv", "K_raw.tsv"]:
        names.append(path.relative_to(r))
args.dest.parent.mkdir(exist_ok=True, parents=True)
with tarfile.open(args.dest, "w:gz", compresslevel=3, dereference=True) as out:
    for name in names:
        out.add(r / name, arcname=str(name))
with args.dest.open("rb") as f:
    dig = hashlib.sha256()
    for b in iter(lambda: f.read(1048576), b""):
        dig.update(b)
args.dest.with_name(args.dest.name + ".sha256").write_text(
    f"{dig.hexdigest()}  {args.dest.name}\n"
)
