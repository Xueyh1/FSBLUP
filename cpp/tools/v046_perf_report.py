"""Assemble paired Slurm measurements and retain each successful arm's receipt."""

import argparse
import itertools
from pathlib import Path
import shutil
import statistics
import subprocess
from v044_selection import read
from v046_pair_search import arm_receipt, atomic_table


def grouped(samples, keys, fields):
    def key(row):
        return tuple(row[k] for k in keys)

    for group, rows in itertools.groupby(sorted(samples, key=key), key):
        rows = list(rows)
        result = dict(zip(keys, group))
        result["repetitions"] = len(rows)
        for field in fields:
            values = [float(row[field]) for row in rows]
            median = statistics.median(values)
            result[field] = median
            result[field + "_MAD"] = statistics.median(abs(v - median) for v in values)
        yield result


def save(path, rows):
    rows = list(rows)
    if rows:
        atomic_table(path, list(rows[0]), (r.values() for r in rows))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--receipts", action="store_true")
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    perf = a.run / "final/performance"
    for source, dest, keys, fields in [
        (
            "pedigree",
            "pedigree",
            ["case", "slots"],
            ["wall_s", "rss", "queries", "hits", "computed", "evictions", "bytes"],
        ),
        (
            "multi_traits",
            "traits",
            ["storage", "mode", "panel"],
            [
                "wall_s",
                "peak_RSS_KiB",
                "feature_bytes",
                "verified_bytes",
                "matvec",
                "rhs",
                "max_du",
                "max_dyhat",
                "max_true_residual_over_tolerance",
            ],
        ),
    ]:
        if (perf / (source + ".tsv")).exists():
            rows = read(perf / (source + ".tsv"))
            save(a.out / (dest + "-samples.tsv"), rows)
            save(
                a.out / (dest + "-summary.tsv"),
                grouped((x for x in rows if x["rep"] != "0"), keys, fields),
            )
    for src, name in [
        ("final/parent-oracle/summary.tsv", "parent-oracle.tsv"),
        ("base/c-component/observed.tsv", "base-C.tsv"),
        ("final/c-component/observed.tsv", "final-C.tsv"),
    ]:
        if (a.run / src).exists():
            shutil.copyfile(a.run / src, a.out / name)
    for tag in ["medium", "wide"]:
        directory = a.run / f"paired-{tag}"
        if not directory.is_dir():
            continue
        found = []
        overlaps = []
        for trial in sorted(directory.glob("attempt-*/work")):
            path = trial / "runs.tsv"
            if not path.is_file() or not path.read_bytes().endswith(b"\n"):
                continue
            rows = read(path)
            for row in rows:
                if a.receipts and row["exit"] == "0":
                    receipt = trial / f"{row['pair']}-{row['arm']}" / "receipt.json"
                    if not receipt.is_file():
                        arm_receipt(trial, row)
                found.append(dict(attempt=trial.parent.name, **row))
            if (trial / "overlap.tsv").is_file():
                overlaps.extend(
                    dict(attempt=trial.parent.name, **row)
                    for row in read(trial / "overlap.tsv")
                )
        save(a.out / (tag + "-runs.tsv"), found)
        save(
            a.out / (tag + "-summary.tsv"),
            grouped(
                found,
                ["attempt", "arm", "exit"],
                [
                    "wall_s",
                    "rss",
                    "cv_budget",
                    "cv_probes_used",
                    "rhs",
                    "matvec",
                    "feature_B",
                    "disk_read_bytes",
                    "disk_write_bytes",
                    "compare_s",
                    "max_residual",
                    "eligible",
                ],
            ),
        )
        save(a.out / (tag + "-overlap.tsv"), overlaps)
    jobs = set()
    for p in (a.run / "paired-medium", a.run / "paired-wide"):
        if p.exists():
            jobs.update(x.name.split("-")[1] for x in p.glob("attempt-*-*"))
    for name in ["trait-job", "p4-controls-job", "wide-pair-job", "medium-pair-job"]:
        p = a.run / name
        if p.exists():
            jobs.add(p.read_text().strip())
    if jobs:
        r = subprocess.run(
            [
                "sacct",
                "-nXP",
                "-j",
                ",".join(sorted(jobs)),
                "--format=JobID,JobName,State,Elapsed,ExitCode,AllocCPUS,ReqMem",
            ],
            capture_output=True,
            text=True,
        )
        if r.returncode == 0:
            atomic_table(
                a.out / "jobs.tsv",
                [
                    "id",
                    "job",
                    "state",
                    "scheduler_elapsed",
                    "exit_code",
                    "allocated_cpus",
                    "requested_memory",
                ],
                (line.split("|") for line in r.stdout.splitlines()),
            )


if __name__ == "__main__":
    main()
