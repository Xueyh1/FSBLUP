"""Interleave two-cache, 24-panel/BLAS combinations and independent prior fits."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import subprocess
from pathlib import Path

import numpy as np

from v043_panel import inputs


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_predictions(path):
    with path.open() as f:
        data = list(csv.reader(f, delimiter="\t"))[1:]
    return [(s[0], s[1]) for s in data], np.array([s[2:] for s in data], dtype=float)


def dense_gls(inputs, target):
    def features(name):
        with (inputs / name).open() as f:
            table = list(csv.reader(f, delimiter="\t"))
        return [r[0] for r in table[1:]], np.array([r[1:] for r in table[1:]], dtype=float)
    ids, snp = features("snp")
    ids_o, omics = features("omics")
    assert ids == ids_o
    n = len(ids)
    nt, p = n // 4, 16
    allele = snp.mean(axis=0) / 2
    centered = snp - 2 * allele
    g = (centered @ centered.T) / (2 * allele * (1 - allele)).sum()
    z = (omics - omics.mean(axis=0)) / omics.std(axis=0, ddof=1)
    k = .5 * g + .25 * ((z @ z.T) / z.shape[1]) + (.25 + 1e-6) * np.eye(n)
    i = np.arange(n)
    x = np.ones((n, p))
    for j in range(1, p):
        x[:, j] = np.sin((i + .4) * (j + .327))
    with target.open("w") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(("trait", "id", "u", "yhat", "Vu", "Ve"))
        for t in range(4):
            rows = np.arange(t % 2, t % 2 + nt)
            y = (np.cos((t + .52) * (i + 1)) + .113 * x[:, 3])[rows]
            xt = x[rows, :]
            v = k[np.ix_(rows, rows)] + .7 * np.eye(nt)
            solved = np.linalg.solve(v, np.column_stack((xt, y)))
            b = np.linalg.solve(xt.T @ solved[:, :-1], xt.T @ solved[:, -1])
            r = np.linalg.solve(v, y - xt @ b)
            u = k[:, rows] @ r
            vu = np.dot(y - xt @ b, r) / (nt - p)
            for name, a, h in zip(ids, u, x @ b + u):
                out.writerow((t, name, a, h, vu, .7 * vu))


def physical_cpus():
    found = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topo = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        key = tuple((topo / f).read_text().strip() for f in ["physical_package_id", "core_id"])
        found.setdefault(key, cpu)
    assert len(found) >= 8, "allocation needs eight distinct physical cores"
    return list(found.values())[:8]


def main():
    cli = argparse.ArgumentParser()
    for name in ("prior", "current", "fsblup", "out"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    out = opt.out.resolve()
    out.mkdir()
    cores = physical_cpus()
    os.sched_setaffinity(0, cores)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    with (out / "commands.jsonl").open("w", buffering=1) as log:
        def run(command, threads=1):
            cmd = [str(x) for x in command]
            if os.getenv("FSBLUP_LOADER"):
                cmd = [os.environ["FSBLUP_LOADER"], "--library-path", os.environ["FSBLUP_LIBDIR"], *cmd]
            log.write(json.dumps({"argv": cmd, "cores": cores, "blas": threads}) + "\n")
            subprocess.run(cmd, env=dict(env, OPENBLAS_NUM_THREADS=str(threads)), check=True)
        inputs(out / "input", 480, 512, 32)
        cache = out / "cache"
        run([opt.fsblup, "prepare", "--ped", out/"input/ped", "--snp", out/"input/snp",
             "--omics", out/"input/omics", "--snp-format", "2bit", "--memory-mb", 128,
             "--out", cache])
        with (out/"input.sha256").open("w") as f:
            for p in [opt.current, opt.prior, opt.fsblup, *sorted(cache.glob("*")), *sorted((out/"input").glob("*"))]:
                if p.is_file():
                    f.write(f"{sha(p)}  {p}\n")
        refdir = out / "oracle"
        run([opt.prior, cache, refdir, "resident", 1, 1, "independent"])
        refids, ref = load_predictions(refdir / "predictions.tsv")
        dense_gls(out / "input", out / "dense_reference.tsv")
        dense_ids, direct = load_predictions(out / "dense_reference.tsv")
        assert dense_ids == refids
        configs = []
        for storage in ("resident", "stream"):
            for stage in ("rebuild", "independent", "operator", "group"):
                configs.append((stage, storage, 1, 1, 1))
            configs.append(("group", storage, 4, 1, 1))
            for threads in (1, 2, 4, 8):
                for width in (1, 2, 4, 8, 16, 0):
                    configs.append(("group", storage, width, threads, 2))
                configs.extend([("base", storage, 1, threads, 1), ("group", storage, 0, threads, 1)])
        with (out/"results.tsv").open("w", buffering=1) as f:
            writer = None
            for repeat in range(6):
                random.Random(6419 + repeat).shuffle(configs)
                for mode, storage, width, threads, workers in configs:
                    target = out/f"r{repeat}-{mode}-{storage}-{width}-{threads}-{workers}"
                    old = mode == "base"
                    run([opt.prior if old else opt.current, cache, target, storage, width, workers,
                         "independent" if old else mode], threads)
                    keys, pred = load_predictions(target/"predictions.tsv")
                    assert keys == refids
                    diff = np.max(np.abs(ref-pred), axis=0)
                    row = dict(repeat=repeat, mode=mode, storage=storage, width=width, threads=threads,
                               requested_workers=workers, warmup=int(repeat == 0), **rows(target/"cost.tsv")[0])
                    assert int(row["workers"])*int(row["blas_threads"]) <= len(cores)
                    assert int(row["blas_threads"]) == threads and (mode != "group" or int(row["masks"]) == 2)
                    metrics = ("du", "dyhat", "dVu", "dVe")
                    row.update(dict(zip(("max_" + k for k in metrics), diff)))
                    dense_diff = np.max(np.abs(direct - pred), axis=0)
                    row.update(dict(zip(("gls_" + k for k in metrics), dense_diff)))
                    assert np.isfinite(dense_diff).all() and dense_diff.max() < 1e-8, row
                    if writer is None:
                        writer = csv.DictWriter(f, row, delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    assert np.isfinite(diff).all() and diff.max() < 1e-8, row
                    # Retain lossless per-ID values once per distinct payload.
                    p = target/"predictions.tsv"
                    digest = sha(p)
                    object_dir = out/"prediction_objects"
                    object_dir.mkdir(exist_ok=True)
                    dest = object_dir/(digest+".tsv.gz")
                    if not dest.exists():
                        with gzip.GzipFile(filename=str(dest), mode="wb", mtime=0) as gz:
                            gz.write(p.read_bytes())
                    (target/"predictions.sha256").write_text(digest+"\n")
                    p.unlink()
                print(f"round {repeat}: {len(configs)} measured configurations", flush=True)


if __name__ == "__main__":
    main()
