"""Round-robin review policies with a common grid, folds and prefix ceiling."""

import argparse, json, os
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v046_benchmark import cohort
from v046_pair_search import cost, run, fingerprint
from v046_profile_audit import matrices, make_oracle


def save(path, rows):
    if rows:
        header = list(dict.fromkeys(k for r in rows for k in r))
        table(path, header, ([r.get(k, "NA") for k in header] for r in rows))


def compare(root, first, other, i, rows):
    def fits(arm):
        path = root / f"{i}-{arm}" / "fit" / "predictions.tsv"
        return read(path) if path.is_file() else []

    a, b = fits(first), fits(other)
    if not a or not b:
        return
    assert [(r["id"], r["role"]) for r in a] == [(r["id"], r["role"]) for r in b]
    ranked = [
        sorted(
            [row for row in pred if row["role"] == "candidate"],
            key=lambda x: -float(x["u"]),
        )
        for pred in (a, b)
    ]
    du = max(abs(float(x["u"]) - float(y["u"])) for x, y in zip(a, b))
    dy = max(abs(float(x["yhat"]) - float(y["yhat"])) for x, y in zip(a, b))
    for percent in (1, 5, 10):
        n = (len(ranked[0]) * percent + 99) // 100
        rows.append(
            dict(
                panel=root.name,
                repeat=i,
                reference=first,
                comparison=other,
                k=n,
                percent=percent,
                overlap=len(
                    {r["id"] for r in ranked[0][:n]} & {r["id"] for r in ranked[1][:n]}
                ),
                max_du=du,
                max_dyhat=dy,
            )
        )


def common(a, src, split, seed, div):
    return [
        "fit",
        "--cache",
        src / "cache",
        "--cache-backend",
        "operator",
        "--cache-storage",
        a.storage,
        "--pheno",
        src / "y",
        "--trait",
        "trait",
        "--folds-file",
        src / f"fold-{split}",
        "--threads",
        a.threads,
        "--search-policy",
        "grid",
        "--strict-simplex",
        "--score-prediction",
        "yhat",
        "--metric",
        "rmse",
        "--memory-mb",
        768,
        "--trace",
        "hutchinson",
        "--probe-solver",
        a.probe_backend,
        "--slq-depth",
        a.depth,
        "--slq-tol",
        a.slq_tol,
        *(
            ["--slq-reorth", "local", "--slq-batch", 4]
            if a.probe_backend == "lanczos"
            else ["--reml-tol", "1e-7"]
        ),
        "--trace-rank",
        a.rank,
        "--probe-seed",
        seed,
        "--mc-tol",
        a.mc_tol,
        "--preconditioner",
        a.preconditioner,
        *(["--grid-divisions", div] if div != 4 else []),
    ]


def options(arm, lo, hi, budget, backend):
    if arm == "uniform":
        return ["--probes", hi, "--max-probes", hi]
    opts = ["--probes", lo, "--max-probes", lo]
    if arm == "rounds":
        return [*opts, "--retry-policy", "rounds", "--retry-probes", budget]
    opts += [
        "--refine-probes",
        hi,
        "--refine-top",
        3,
        "--refine-gap",
        ".01",
        "--refine-budget",
        budget,
        *(["--likelihood-compare", "screened"] if backend == "lanczos" else []),
    ]
    if arm != "staged":
        opts += [
            "--review-policy",
            "competitive",
            "--review-reuse",
            "prefix" if arm == "optimized" else "off",
        ]
    return opts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("old", "new", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--oracle", action="store_true")
    p.add_argument("--inputs", type=Path)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--storage", default="resident")
    p.add_argument("--prefix", type=int, default=8)
    p.add_argument("--probe-backend", choices=["pcg", "lanczos"], default="lanczos")
    p.add_argument("--preconditioner", choices=["jacobi", "nystrom"], default="nystrom")
    p.add_argument("--depth", type=int, default=24)
    p.add_argument("--slq-tol", type=float, default=0.005)
    p.add_argument("--mc-tol", type=float, default=0.45)
    p.add_argument("--rank", type=int, default=12)
    p.add_argument("--repeats", type=int, default=5)
    a = p.parse_args()
    out = a.out.resolve()
    out.mkdir()
    data = a.inputs.resolve() if a.inputs else out / "inputs"
    if not a.inputs:
        cohort(
            a.new.resolve(), data, *((240, 128, 96) if a.oracle else (12000, 3072, 800))
        )
    files = [
        a.old,
        a.new,
        data / "y",
        data / "cache/manifest",
        data / "fold-73",
        data / "fold-91",
    ]
    table(
        out / "fingerprints.tsv",
        ["path", "sha256"],
        ([str(f.resolve()), fingerprint(f)] for f in files),
    )
    (out / "environment.json").write_text(
        json.dumps(
            dict(
                affinity=sorted(os.sched_getaffinity(0)),
                job=os.environ.get("SLURM_JOB_ID"),
                threads=a.threads,
            ),
            indent=2,
        )
    )
    obs = read(data / "y")
    truth = (
        read(data / "truth.tsv")
        if (data / "truth.tsv").exists()
        else read(data / "truth")
    )
    by_id = {r["ID"]: r for r in truth}
    refs = np.array([i for i, r in enumerate(obs) if r["trait"] != "NA"])
    y = (
        np.array([float(r["trait"]) if r["trait"] != "NA" else np.nan for r in obs])
        if a.oracle
        else None
    )
    summary = []
    agreement = []
    selections = []
    external = []
    scores = []
    cohort_ids = [r["ID"] for r in obs]
    splits = [73, 91] if a.oracle else [73]
    seeds = [19, 42] if a.oracle else [42]
    grm, omic = matrices(data) if a.oracle else (None, None)
    for div in [4, 8] if a.oracle else [4]:
        weights = [
            (i / div, j / div) for i in range(div + 1) for j in range(div + 1 - i)
        ]
        for split in splits:
            if a.oracle:
                fold_dict = {
                    r["id"]: int(r["fold"]) for r in read(data / f"fold-{split}")
                }
                target, _, _ = make_oracle(
                    data,
                    weights,
                    grm,
                    omic,
                    refs,
                    np.array([fold_dict[cohort_ids[i]] for i in refs]),
                    y,
                )
                oracle = min(target, key=lambda r: r[-1])
                minimum = oracle[-1]
                best = tuple(oracle[:2])
                for a0, b, l1, l2, avg in target:
                    scores.append(
                        dict(
                            divisions=div,
                            split=split,
                            alpha=a0,
                            beta=b,
                            fold1=l1,
                            fold2=l2,
                            mean=avg,
                        )
                    )
            for seed in seeds:
                root = out / f"d{div}-fold{split}-seed{seed}"
                root.mkdir()
                arms = ["uniform", "staged", "rebuild", "optimized", "rounds"]
                hi = 2 * a.prefix
                budget = len(weights) * 2 * a.prefix
                cmd = common(a, data, split, seed, div)
                for rep in range(1) if a.oracle else range(-1, a.repeats):
                    shift = (rep + 1) % len(arms)
                    order = arms[shift:] + arms[:shift]
                    if rep % 2:
                        order = list(reversed(order))
                    for arm in order:
                        dest = root / f"{rep}-{arm}"
                        exe = (
                            a.old
                            if div == 4 and arm in ["uniform", "staged", "rounds"]
                            else a.new
                        )
                        env = dict(
                            os.environ,
                            OPENBLAS_NUM_THREADS=str(a.threads),
                            OMP_NUM_THREADS="1",
                        )
                        rc, wall, disk, write = run(
                            exe.resolve(),
                            [
                                *cmd,
                                *options(arm, a.prefix, hi, budget, a.probe_backend),
                            ],
                            dest,
                            env,
                        )
                        c = cost(dest / "fit")
                        c.update(
                            divisions=div,
                            split=split,
                            seed=seed,
                            rep=rep,
                            arm=arm,
                            exit=rc,
                            wall_s=wall,
                            disk_read_bytes=disk,
                            disk_write_bytes=write,
                            cv_budget=budget * 2,
                        )
                        assert int(c["cv_probes_used"]) <= 2 * budget, c
                        summary.append(c)
                        if (dest / "fit/tuning.tsv").exists() and a.oracle:
                            t = read(dest / "fit/tuning.tsv")[0]
                            ss = read(dest / "fit/search.tsv")
                            reviewed = {
                                (float(r["alpha"]), float(r["beta"]))
                                for r in ss
                                if r.get("review_attempted") == "1"
                            }
                            eligible = {
                                (float(r["alpha"]), float(r["beta"]))
                                for r in ss
                                if r["valid"] == "1"
                                and r.get("eligible_for_selection", "1") == "1"
                            }
                            key = (
                                float(t["selected_alpha"]),
                                float(t["selected_beta"]),
                            )
                            selections.append(
                                dict(
                                    divisions=div,
                                    split=split,
                                    seed=seed,
                                    arm=arm,
                                    exit=rc,
                                    oracle_alpha=best[0],
                                    oracle_beta=best[1],
                                    oracle_score=minimum,
                                    visited_oracle=int(
                                        best
                                        in {
                                            (float(r["alpha"]), float(r["beta"]))
                                            for r in ss
                                        }
                                    ),
                                    reviewed_oracle=int(best in reviewed)
                                    if "refine"
                                    in " ".join(
                                        map(
                                            str,
                                            options(
                                                arm,
                                                a.prefix,
                                                hi,
                                                budget,
                                                a.probe_backend,
                                            ),
                                        )
                                    )
                                    else "NA",
                                    eligible_oracle=int(best in eligible),
                                    selected_oracle=int(key == best),
                                    selected_alpha=key[0],
                                    selected_beta=key[1],
                                    selected_exact_loss=next(
                                        (r[-1] for r in target if tuple(r[:2]) == key),
                                        np.nan,
                                    ),
                                )
                            )
                        if rc == 0:
                            pred = read(dest / "fit/predictions.tsv")
                            rr = [r for r in pred if r["role"] == "candidate"]
                            yy = np.array(
                                [float(by_id[r["id"]]["phenotype"]) for r in rr]
                            )
                            uv = np.array([float(r["yhat"]) for r in rr])
                            bv = np.array(
                                [float(by_id[r["id"]]["genetic"]) for r in rr]
                            )
                            u = np.array([float(r["u"]) for r in rr])
                            external.append(
                                dict(
                                    divisions=div,
                                    split=split,
                                    seed=seed,
                                    rep=rep,
                                    arm=arm,
                                    holdout=len(rr),
                                    RMSE=np.sqrt(np.mean((yy - uv) ** 2)),
                                    latent_correlation=np.corrcoef(u, bv)[0, 1]
                                    if u.std() > 0
                                    else "NA",
                                )
                            )
                    for arm in arms:
                        if arm != "optimized":
                            compare(root, arm, "optimized", rep, agreement)
                    save(out / "runs.tsv", summary)
                    save(out / "overlap.tsv", agreement)
                    save(out / "oracle-selection.tsv", selections)
                    save(out / "external.tsv", external)
        if a.oracle:
            save(out / "oracle-grid.tsv", scores)


if __name__ == "__main__":
    main()
