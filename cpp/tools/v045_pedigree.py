"""Pair prepare and pedigree-only forecasts at fixed affinity on identical pedigrees."""

import argparse, os, hashlib, subprocess, time
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v043_panel import save


def pin(nt, allowed):
    keys = set()
    use = []
    for cpu in allowed:
        top = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        ident = tuple(
            (top / k).read_text().strip() for k in ("physical_package_id", "core_id")
        )
        if ident not in keys:
            keys.add(ident)
            use.append(cpu)
    assert len(use) >= nt
    os.sched_setaffinity(0, use[:nt])
    return ",".join(map(str, use[:nt]))


def run(exe, cmd, out, nt):
    start = time.monotonic()
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(nt), OMP_NUM_THREADS="1")
    p = subprocess.run(
        list(map(str, [exe, *cmd, "--threads", nt, "--out", out])),
        capture_output=True,
        text=True,
        env=env,
    )
    (out.parent / (out.name + ".log")).write_text(p.stderr)
    assert not p.returncode, p.stderr
    return time.monotonic() - start


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ["old", "exe", "setup", "out"]:
        p.add_argument(k, type=Path)
    args = p.parse_args()
    o = args.out
    o.mkdir()
    orig = read(args.setup / "P-full-litters")
    h = list(orig[0])
    rng = np.random.default_rng(7891)
    changed = [r.copy() for r in orig]
    for j, r in enumerate(changed):
        if j % 2:
            r["Sire"], r["Dam"] = r["Dam"], r["Sire"]
    rng.shuffle(changed)
    table(o / "P-shuffled", h, (r.values() for r in changed))
    allowed = sorted(os.sched_getaffinity(0))
    # 608, 1920 and 5632 share the same input generator.
    sources = {
        n: args.setup
        for n in ["full-litters", "one-per-pair", "founder-control", "shuffled"]
    }
    for tag, w, g, f, b in [("small", 64, 8, 24, 4), ("medium", 128, 12, 48, 8)]:
        src = o / tag
        sources[tag] = src
        script = (
            Path(__file__).resolve().parents[1]
            / "validation/v045/replay/replay_pedigree_setup.py"
        )
        subprocess.run(
            [
                "python3",
                script,
                args.exe,
                src,
                "--width",
                str(w),
                "--generations",
                str(g),
                "--families",
                str(f),
                "--litter",
                str(b),
                "--repeats",
                "1",
            ],
            check=True,
            capture_output=True,
        )
    records = []
    for case, src in sources.items():
        file = (
            o / "P-shuffled"
            if case == "shuffled"
            else src / ("P-" + (case if src == args.setup else "full-litters"))
        )
        peds = read(file)
        pairs = {
            tuple(sorted((r["Sire"], r["Dam"])))
            for r in peds
            if "0" not in (r["Sire"], r["Dam"])
        }
        sz = 1536 if src == args.setup else (96 if case == "small" else 384)
        ids = [r["ID"] for r in read(src / "P-full-litters")[-sz:]]
        ph = o / f"Y-{case}"
        table(
            ph,
            ["ID", "y"],
            (
                (k, float(np.sin(i * 1.95)) if i % 2 == 0 else "NA")
                for i, k in enumerate(ids)
            ),
        )
        topology = preds = None
        for nt in (1, 2, 4) if case == "full-litters" else (1,):
            affinity = pin(nt, allowed)
            for rep in range(6):
                for name, exe in (
                    [("old", args.old), ("new", args.exe)]
                    if rep % 2 == 0
                    else [("new", args.exe), ("old", args.old)]
                ):
                    dest = o / f"{case}-{nt}-{rep}-{name}"
                    wall = run(
                        exe,
                        [
                            "prepare",
                            "--ped",
                            file,
                            "--snp",
                            src / "S",
                            "--omics",
                            src / "O",
                            "--snp-format",
                            "2bit",
                        ],
                        dest,
                        nt,
                    )
                    state = digest(dest / "topology.tsv")
                    if topology is None:
                        topology = state
                    assert state == topology, (case, nt, rep)
                    audit = (
                        read(dest / "pedigree_setup.tsv")[0] if name == "new" else {}
                    )
                    if audit:
                        assert int(audit["distinct_pairs"]) == len(pairs)
                    rt = read(dest / "runtime.tsv")[0]
                    fit = o / (dest.name + "-fit")
                    fitwall = run(
                        exe,
                        [
                            "fit",
                            "--cache",
                            dest,
                            "--cache-backend",
                            "operator",
                            "--pheno",
                            ph,
                            "--trait",
                            "y",
                            "--alpha",
                            0,
                            "--beta",
                            0,
                            "--varcomp",
                            "fixed",
                            "--lambda",
                            1,
                        ],
                        fit,
                        nt,
                    )
                    v = read(fit / "predictions.tsv")
                    assert [r["id"] for r in v] == ids
                    pred = np.array([[float(r["u"]), float(r["yhat"])] for r in v])
                    if preds is None:
                        preds = pred
                    du, dy = np.max(abs(preds - pred), axis=0)
                    assert max(du, dy) < 1e-9
                    ft = read(fit / "runtime.tsv")[0]
                    cost = read(fit / "pcg_summary.tsv")[0]
                    records.append(
                        dict(
                            case=case,
                            N=len(peds),
                            targets=sz,
                            pairs=len(pairs),
                            version=name,
                            threads=nt,
                            affinity=affinity,
                            rep=rep,
                            warmup=int(rep == 0),
                            prepare_wall=wall,
                            prepare_rss=rt["peak_rss_kib"],
                            fit_wall=fitwall,
                            fit_rss=ft["peak_rss_kib"],
                            RHS=cost["rhs"],
                            matvec=cost["matvec"],
                            max_du=du,
                            max_dyhat=dy,
                            topology_sha=state,
                            prediction_sha=digest(fit / "predictions.tsv"),
                            **audit,
                        )
                    )
        save(o / "samples.tsv", records)


if __name__ == "__main__":
    main()
