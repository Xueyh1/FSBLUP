"""Time same-input, same-affinity parent-cache and multi-response operator runs."""

import argparse, hashlib, os, subprocess, time
from pathlib import Path

from v044_selection import read, table


def run(cmd, log):
    start = time.monotonic()
    with log.open("w") as f:
        p = subprocess.run([str(v) for v in cmd], stdout=f, stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f"command failed: {cmd!r} (see {log})")
    return time.monotonic() - start


def save_rows(p, rows):
    table(p, list(rows[0]), (r.values() for r in rows))


def main():
    ap = argparse.ArgumentParser()
    for k in ["exe", "driver", "setup", "cache", "out"]:
        ap.add_argument(k, type=Path)
    a = ap.parse_args()
    a.out.mkdir()
    (a.out / "affinity.txt").write_text(str(sorted(os.sched_getaffinity(0))) + "\n")
    ped = []
    for case in ["full-litters", "one-per-pair", "founder-control"]:
        digest = None
        for rep in range(4):
            for slots in [8192, 0] if rep % 2 == 0 else [0, 8192]:
                dest = a.out / f"ped-{case}-{rep}-{slots}"
                wall = run(
                    [
                        a.exe,
                        "prepare",
                        "--ped",
                        a.setup / f"P-{case}",
                        "--snp",
                        a.setup / "S",
                        "--omics",
                        a.setup / "O",
                        "--snp-format",
                        "2bit",
                        "--parent-cache-slots",
                        slots,
                        "--out",
                        dest,
                    ],
                    dest.with_suffix(".log"),
                )
                sha = hashlib.sha256((dest / "topology.tsv").read_bytes()).hexdigest()
                if digest is None:
                    digest = sha
                assert sha == digest
                r = read(dest / "pedigree_setup.tsv")[0]
                ped.append(
                    dict(
                        case=case,
                        rep=rep,
                        slots=slots,
                        wall_s=wall,
                        rss=read(dest / "runtime.tsv")[0]["peak_rss_kib"],
                        sha=sha,
                        queries=r["pair_queries"],
                        hits=r["cache_hits"],
                        computed=r["computed"],
                        evictions=r["evictions"],
                        bytes=r["cache_bytes"],
                    )
                )
    save_rows(a.out / "pedigree.tsv", ped)
    traits = []
    for storage in ["stream", "resident"]:
        ref = None
        for rep in range(4):
            order = [("rebuild", 1), ("operator", 1), ("nystrom", 1), ("nystrom", 4)]
            for mode, panel in order if rep % 2 == 0 else reversed(order):
                dest = a.out / f"{storage}-{rep}-{mode}-{panel}"
                run(
                    [a.driver, a.cache, dest, mode, storage, panel],
                    dest.with_suffix(".log"),
                )
                if ref is None:
                    ref = dest
                du = dy = 0.0
                for trait in range(4):
                    x, y = read(ref / f"{trait}.tsv"), read(dest / f"{trait}.tsv")
                    assert [z["id"] for z in x] == [z["id"] for z in y]
                    du = max(
                        du,
                        max(abs(float(s["u"]) - float(t["u"])) for s, t in zip(x, y)),
                    )
                    dy = max(
                        dy,
                        max(
                            abs(float(s["yhat"]) - float(t["yhat"]))
                            for s, t in zip(x, y)
                        ),
                    )
                assert max(du, dy) < 1e-8
                traits.append(
                    dict(
                        storage=storage,
                        mode=mode,
                        panel=panel,
                        rep=rep,
                        max_du=du,
                        max_dyhat=dy,
                        **read(dest / "cost.tsv")[0],
                    )
                )
    save_rows(a.out / "multi_traits.tsv", traits)


if __name__ == "__main__":
    main()
