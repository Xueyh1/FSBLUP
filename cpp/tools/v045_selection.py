"""Verify the deployed forecast against external fixed-weight fits; evaluate generation five separately."""

import argparse, csv, subprocess
from pathlib import Path
import numpy as np
from v044_selection import table, read, metrics


def run(exe, opts, out):
    p = subprocess.run(
        [str(x) for x in (exe, *opts, "--out", out)], capture_output=True, text=True
    )
    out.with_suffix(".log").write_text(p.stderr)
    if p.returncode:
        raise RuntimeError(p.stderr)


def fixed_predictions(path):
    return {
        r["id"]: np.array([float(r["u"]), float(r["yhat"])])
        for r in read(path)
        if r.get("role", "candidate") == "candidate"
    }


def compare(left, right):
    assert left.keys() == right.keys()
    return np.max([abs(left[i] - right[i]) for i in left], axis=0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["exe", "before", "out"]:
        p.add_argument(key, type=Path)
    p.add_argument("--seed", nargs="+", type=int, default=[19, 42, 71])
    p.add_argument("--setting", nargs="+", default=["genetic", "environment"])
    args = p.parse_args()
    args.out.mkdir()
    scores = []
    checks = []
    work = []
    pairs = []
    full = [
        (a, b, lam)
        for a, b in [
            (0.125, 0.25),
            (0.25, 0.25),
            (0.25, 0.5),
            (0.5, 0.25),
            (0.625, 0.25),
        ]
        for lam in [0.125, 1.0, 8.0]
    ]
    menus = {
        "original15": full,
        "includeG15": [
            (0, 1, l) if (a, b) == (0.25, 0.25) else (a, b, l) for a, b, l in full
        ],
        "G-only": [(0, 1, l) for l in np.geomspace(0.125, 8, 15)],
        "A-only": [(0, 0, l) for l in np.geomspace(0.125, 8, 15)],
    }
    for seed in args.seed:
        for setting in args.setting:
            cohort = args.before / f"availability-{seed}-{setting}"
            case = args.out / f"{seed}-{setting}"
            case.mkdir()
            ph = read(cohort / "final")
            table(
                case / "Y",
                ["ID", "y", "ngen"],
                ([r["ID"], r["y"], int(r["ID"].split("-")[0][1:])] for r in ph),
            )
            for arm, policy, length in [
                ("all-assayed", "as-observed", 600),
                ("historical-assays", "mask-validation-omics", 480),
            ]:
                for name, choices in menus.items():
                    menu = case / (name + ".tsv")
                    table(menu, ["alpha", "beta", "lambda"], choices)
                    out = case / f"{arm}-{name}"
                    run(
                        args.exe,
                        [
                            "fit",
                            "--cache",
                            cohort / f"cache{length}",
                            "--cache-backend",
                            "operator",
                            "--pheno",
                            case / "Y",
                            "--trait",
                            "y",
                            "--ngen",
                            2,
                            "--score-prediction",
                            "yhat",
                            "--metric",
                            "rmse",
                            "--varcomp",
                            "fixed",
                            "--weight-menu",
                            menu,
                            "--omics-availability",
                            policy,
                            "--write-cv-predictions",
                            "--strict-simplex",
                            "--threads",
                            1,
                        ],
                        out,
                    )
                    tuning = read(out / "tuning.tsv")[0]
                    assert (
                        int(tuning["candidates_scored"]) == 15
                        and tuning["scored_records_per_point"] == "120"
                    ), tuning
                    for j, (w, r) in enumerate(zip(choices, read(out / "search.tsv"))):
                        a, b, l = w
                        assert (
                            tuple(
                                map(float, [r[k] for k in ["alpha", "beta", "lambda"]])
                            )
                            == w
                        )
                        predictions = fixed_predictions(
                            out
                            / "cv_predictions"
                            / f"{a:.17g}_{b:.17g}_{l:.17g}_r1f1.tsv"
                        )
                        errors = ["NA", "NA"]
                        if name != "A-only":
                            if a == 0:
                                tag = "G-only"
                                idx = int(
                                    np.argmin(abs(np.geomspace(0.125, 8, 15) - l))
                                )
                            else:
                                tag = "fusion"
                                idx = full.index(w)
                            ext = fixed_predictions(
                                cohort / f"{arm}-inner-{tag}-{idx}" / "predictions.tsv"
                            )
                            errors = compare(predictions, ext)
                            assert max(errors) < 2e-6, (arm, name, w, errors)
                        checks.append(
                            [seed, setting, arm, name, *w, r["mean"], *errors]
                        )
                    chosen = next(
                        r
                        for r in read(out / "search.tsv")
                        if r["full_status"] == "selected"
                    )
                    pred = fixed_predictions(out / "predictions.tsv")
                    ext = None
                    if name in ("includeG15", "original15"):
                        ext = (
                            args.before
                            / f"menu-{seed}-{setting}"
                            / f"{arm}-{name}"
                            / "predictions.tsv"
                        )
                    elif name == "G-only":
                        ext = cohort / f"{arm}-final-G-only" / "predictions.tsv"
                    external = fixed_predictions(ext) if ext else {}
                    if external:
                        errors = compare(pred, external)
                        assert max(errors) < 2e-6, errors
                    # First use of held-out truth. It never appears in a CLI input.
                    truth = {r["ID"]: r for r in read(cohort / "truth.tsv")}
                    ids = list(pred)
                    assert len(ids) == 120 and all(truth[i]["gen"] == "4" for i in ids)
                    for i in ids:
                        delta = pred[i] - external[i] if external else ("NA", "NA")
                        pairs.append([seed, setting, arm, name, i, *pred[i], *delta])
                    for target, col in [
                        ("additive_BV", 0),
                        ("total_latent", 1),
                        ("phenotype", 1),
                    ]:
                        values = [float(truth[i][target]) for i in ids]
                        scores.append(
                            [
                                seed,
                                setting,
                                arm,
                                name,
                                target,
                                chosen["alpha"],
                                chosen["beta"],
                                chosen["lambda"],
                                chosen["mean"],
                                *metrics(
                                    np.array([pred[i][col] for i in ids]),
                                    np.array(values),
                                ),
                            ]
                        )
                    rt = read(out / "runtime.tsv")[0]
                    cost = read(out / "cache_usage.tsv")[0]
                    work.append(
                        [
                            seed,
                            setting,
                            arm,
                            name,
                            tuning["candidates_scored"],
                            rt["wall_seconds"],
                            rt["peak_rss_kib"],
                            cost["feature_bytes"],
                        ]
                    )
    head = [
        "seed",
        "setting",
        "assays",
        "menu",
        "target",
        "alpha",
        "beta",
        "lambda",
        "inner_RMSE",
        "cor",
        "RMSE",
        "cal_slope",
        "cal_intercept",
        "hits1",
        "k1",
        "hits5",
        "k5",
        "hits10",
        "k10",
    ]
    table(args.out / "metrics.tsv", head, scores)
    summary = []
    for key in sorted(set(tuple(r[1:5]) for r in scores)):
        m = np.array([r[9:] for r in scores if tuple(r[1:5]) == key], float)
        summary.append(
            [
                *key,
                len(m),
                *np.column_stack(
                    (
                        m.mean(0),
                        m.std(0, ddof=1) if len(m) > 1 else np.zeros(m.shape[1]),
                    )
                ).ravel(),
            ]
        )
    table(
        args.out / "replicates.tsv",
        [*head[1:5], "seeds", *[k + t for k in head[9:] for t in ("_mean", "_sd")]],
        summary,
    )
    table(
        args.out / "folds.tsv",
        [
            "seed",
            "setting",
            "assays",
            "menu",
            "alpha",
            "beta",
            "lambda",
            "RMSE",
            "max_external_du",
            "max_external_dyhat",
        ],
        checks,
    )
    table(
        args.out / "costs.tsv",
        [
            "seed",
            "setting",
            "assays",
            "menu",
            "scored",
            "wall_s",
            "peak_RSS_KiB",
            "feature_bytes",
        ],
        work,
    )
    table(
        args.out / "per_id.tsv",
        [
            "seed",
            "setting",
            "assays",
            "menu",
            "id",
            "u",
            "yhat",
            "du_vs_external",
            "dyhat_vs_external",
        ],
        pairs,
    )


if __name__ == "__main__":
    main()
