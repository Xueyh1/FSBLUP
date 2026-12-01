"""Blocked, equal-budget validation with deployment-time pedigree/SNP/omics coverage."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import numpy as np

from v044_selection import generate, metrics, read, table

LAMBDA = np.geomspace(0.125, 8, 15)
FUSION = [
    (a, b, l)
    for a, b in ((0, 1), (0.125, 0.25), (0.25, 0.5), (0.5, 0.25), (0.625, 0.25))
    for l in (0.125, 1, 8)
]
KEYS = ["seed", "setting", "n_per_gen", "availability", "split", "cohort", "model"]
TARGETS = ["direct_SNP", "omics_genetic", "additive_BV", "total_latent", "phenotype"]
METRICS = [
    "cor",
    "RMSE",
    "calibration_slope",
    "calibration_intercept",
    "hit1",
    "k1",
    "hit5",
    "k5",
    "hit10",
    "k10",
    "rate1",
    "rate5",
    "rate10",
]


def run(exe, opts, out):
    cmd = [str(x) for x in (exe, *opts, "--threads", 1, "--out", out)]
    prefix = out.parent / (out.name + ".command.json")
    prefix.write_text(json.dumps(cmd) + "\n")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    out.parent.joinpath(out.name + ".stderr").write_text(proc.stderr)
    out.parent.joinpath(out.name + ".stdout").write_text(proc.stdout)
    out.parent.joinpath(out.name + ".exit").write_text(str(proc.returncode) + "\n")
    if proc.returncode:
        raise RuntimeError(f"{prefix}: {proc.stderr}")


def coverage(gen, farm, scenario, seed, cutoff):
    g = np.ones(gen.size, bool)
    if scenario == "all":
        o = g.copy()
    elif scenario == "unassayed":
        o = gen < cutoff
    elif scenario == "random":
        o = np.random.default_rng(401 + seed).random(gen.size) < 0.65
    elif scenario == "batch":
        o = (gen < 2) | (farm != 1)
    elif scenario == "generations":
        o = (gen == 0) | (gen == 2)
    else:
        g = (farm != 0) | (gen < 2)
        o = g & ((gen < 2) | (farm == 2))
    return g, o


def population(gen, farm, cutoff, split):
    if split == "generation":
        return gen < cutoff, gen == cutoff
    # Farm 2 supplies a new-farm validation cohort. Farm 1 is excluded from
    # inner fit/validation entirely and provides the final independent test.
    seen = farm == 0 if cutoff == 3 else farm != 1
    return (gen < cutoff) & seen, (gen == cutoff) & (farm == (2 if cutoff == 3 else 1))


def copy_rows(path, source, mask):
    table(path, list(source[0]), (source[i].values() for i in np.flatnonzero(mask)))


def layer_paths(exe, src, feature, ids, gen, cutoff, seen, held, gi, oi):
    src.mkdir()
    available = seen | held
    copy_rows(src / "P", feature["P"], gen <= cutoff)
    copy_rows(src / "S", feature["S"], available & gi)
    copy_rows(src / "O", feature["O"], available & oi)
    dest = src / "build"
    run(
        exe,
        [
            "build",
            "--ped",
            src / "P",
            "--snp",
            src / "S",
            "--omics",
            src / "O",
            "--grm-method",
            "vanraden-observed",
        ],
        dest,
    )
    # The entire pedigree up to the date gives the ancestry; only records from
    # the allowed farms and generations enter either feature standardization.
    full = read(dest / "A.tsv")
    by_id = {r["ID"]: r for r in full}
    subset = list(ids[available])
    table(
        src / "A.tsv",
        ["ID", *subset],
        ([i, *[by_id[i][j] for j in subset]] for i in subset),
    )
    return [src / "A.tsv", dest / "G.tsv", dest / "O.tsv"]


def configurations(scenario, cohort):
    yield "A-only", [(0, 0, l) for l in LAMBDA], "legacy-bb000"
    if scenario != "C" or cohort == "typed":
        yield "G-only", [(0, 1, l) for l in LAMBDA], "legacy-bb000"
    if scenario == "C":
        yield (
            "C",
            [
                (a, b, l)
                for a, b in (
                    (0.125, 0.25),
                    (0.25, 0.25),
                    (0.25, 0.5),
                    (0.5, 0.25),
                    (0.625, 0.25),
                )
                for l in (0.125, 1, 8)
            ],
            "legacy-bb000",
        )
    else:
        for cal in (
            ["legacy-bb000"] if scenario == "all" else ["legacy-bb000", "match-moments"]
        ):
            yield "fusion-" + cal, FUSION, cal


def fit(exe, directory, layers, model, calib, pheno, extra):
    files = layers
    if model == "G-only":
        files = [layers[1]] * 3
    elif model == "A-only":
        files = [layers[0]] * 3
    run(
        exe,
        [
            "fit",
            *[v for key, path in zip("AGO", files) for v in ("--" + key, path)],
            "--pheno",
            pheno,
            "--trait",
            "y",
            "--varcomp",
            "fixed",
            "--pd-policy",
            "nearPD",
            "--strict-simplex",
            "--b-calibration",
            calib,
            *extra,
        ],
        directory,
    )


def episode(exe, d, seed, strength, n, trials, predictions, scores):
    d.mkdir()
    ids, gen, _, _, y = generate(d, seed, strength, n=n)
    ids = np.asarray(ids)
    truth = read(d / "truth.tsv")
    farm = np.array([int(r["batch"]) % 3 for r in truth])
    shift = np.array([-0.6, 0.15, 0.6])[farm]
    y = y + shift
    truth_values = np.array([[float(r[k]) for k in TARGETS] for r in truth])
    truth_values[:, -2] += shift
    truth_values[:, -1] = y
    table(
        d / "evaluation_truth.tsv",
        ["ID", "ngen", "farm", *TARGETS],
        ([i, g, f, *vals] for i, g, f, vals in zip(ids, gen, farm, truth_values)),
    )
    raw = {k: read(d / k) for k in "PSO"}
    idx = {key: i for i, key in enumerate(ids)}
    for scenario in ("all", "unassayed", "random", "batch", "generations", "C"):
        for split in (
            ["generation", "farm"]
            if scenario in ("all", "unassayed", "batch")
            else ["generation"]
        ):
            root = d / f"{scenario}-{split}"
            root.mkdir()
            stages = {}
            for cutoff in (3, 4):
                seen, held = population(gen, farm, cutoff, split)
                gi, oi = coverage(gen, farm, scenario, seed, cutoff)
                if scenario == "batch" and split == "farm":
                    # The target site lacks contemporary assays in production.
                    # Use the same embargo for the surrogate new validation site.
                    oi[held] = False
                layers = layer_paths(
                    exe, root / f"g{cutoff}", raw, ids, gen, cutoff, seen, held, gi, oi
                )
                stages[cutoff] = (seen, held, gi, oi, layers)
            for cohort in ["all", "typed"] if scenario == "C" else ["all"]:
                phenos = {}
                for cutoff, (seen, held, gi, oi, layers) in stages.items():
                    eligible = gi if cohort == "typed" else np.ones(gi.shape, bool)
                    used = eligible & (seen | held)
                    path = root / f"{cohort}-g{cutoff}-Y.tsv"
                    table(
                        path,
                        ["ID", "y", "ngen"],
                        (
                            (ids[i], y[i] if seen[i] or cutoff == 3 else "NA", gen[i])
                            for i in np.flatnonzero(used)
                        ),
                    )
                    phenos[cutoff] = path
                for model, weights, calib in configurations(scenario, cohort):
                    name = f"{cohort}-{model}"
                    menu = root / f"{name}.menu"
                    table(menu, ["alpha", "beta", "lambda"], weights)
                    cv_dir = root / (name + "-cv")
                    mask = scenario == "unassayed" and model.startswith("fusion")
                    fit(
                        exe,
                        cv_dir,
                        stages[3][-1],
                        model,
                        calib,
                        phenos[3],
                        [
                            "--ngen",
                            2,
                            "--weight-menu",
                            menu,
                            "--score-prediction",
                            "yhat",
                            "--metric",
                            "rmse",
                            "--omics-availability",
                            "mask-validation-omics" if mask else "as-observed",
                        ],
                    )
                    tune = read(cv_dir / "tuning.tsv")[0]
                    folds = read(cv_dir / "fold_counts.tsv")[0]
                    assert tune["candidates_visited"] == "15"
                    dest = root / name
                    fit(
                        exe,
                        dest,
                        stages[4][-1],
                        model,
                        calib,
                        phenos[4],
                        [
                            "--alpha",
                            tune["selected_alpha"],
                            "--beta",
                            tune["selected_beta"],
                            "--lambda",
                            tune["selected_lambda"],
                        ],
                    )
                    pred = read(dest / "predictions.tsv")
                    heldrows = [r for r in pred if r["role"] == "candidate"]
                    ix = np.array([idx[r["id"]] for r in heldrows])
                    seen, held, gi, oi, _ = stages[4]
                    assert np.array_equal(
                        ix, np.flatnonzero(held & (gi if cohort == "typed" else True))
                    )
                    assert all(gen[ix] == 4)
                    cv_train, cv_valid, cv_g, cv_o, _ = stages[3]
                    if cohort == "typed":
                        cv_train = cv_train & cv_g
                        cv_valid = cv_valid & cv_g
                    assert all(gen[cv_train] < 3) and all(gen[cv_valid] == 3)
                    assert int(folds["training"]) == cv_train.sum()
                    assert int(folds["validation"]) == cv_valid.sum()
                    if split == "farm":
                        assert set(farm[cv_train]) == {0} and set(farm[cv_valid]) == {2}
                        assert set(farm[seen]).isdisjoint({1})
                    if split == "farm":
                        assert set(farm[ix]) == {1}
                    if scenario == "unassayed":
                        assert not oi[ix].any()
                    prefix = [seed, strength, n, scenario, split, cohort, model]
                    pd = read(dest / "pd.tsv")
                    stat = (
                        read(dest / "b_calibration.tsv")[0]
                        if (dest / "b_calibration.tsv").exists()
                        else {}
                    )
                    trials.append(
                        [
                            *prefix,
                            int(sum(seen | held)),
                            int(sum((seen | held) & gi)),
                            int(sum((seen | held) & oi)),
                            len(pred) - len(ix),
                            len(ix),
                            int(sum(oi[ix])),
                            int(folds["training"]),
                            int(folds["validation"]),
                            int(sum(cv_train & cv_g)),
                            int(sum(cv_valid & cv_g)),
                            int(sum(cv_train & cv_o)),
                            int(sum(cv_valid & cv_o)),
                            tune["candidates_scored"],
                            tune["selected_alpha"],
                            tune["selected_beta"],
                            tune["selected_lambda"],
                            tune["selection_score"],
                            stat.get("slope", "NA"),
                            max(float(r["relative_normF"]) for r in pd),
                            sum(r["action"] == "nearPD" for r in pd),
                        ]
                    )
                    u = np.array([float(r["u"]) for r in heldrows])
                    yh = np.array([float(r["yhat"]) for r in heldrows])
                    predictions.extend(
                        [*prefix, i, uv, yv] for i, uv, yv in zip(ids[ix], u, yh)
                    )
                    for j, t in enumerate(TARGETS):
                        vals = metrics(u if j < 3 else yh, truth_values[ix, j])
                        scores.append(
                            [
                                *prefix,
                                t,
                                len(ix),
                                *vals,
                                *[vals[k] / vals[k + 1] for k in (4, 6, 8)],
                            ]
                        )


def write_tables(out, trials, predictions, scores):
    table(
        out / "trials.tsv",
        KEYS
        + [
            "n_A",
            "n_G",
            "n_O",
            "reference",
            "holdout",
            "holdout_assayed",
            "cv_train",
            "cv_valid",
            "cv_training_G",
            "cv_validation_G",
            "cv_training_O",
            "cv_validation_O",
            "fully_scored",
            "alpha",
            "beta",
            "lambda",
            "cv_rmse",
            "slope",
            "max_PD_norm",
            "projected_blocks",
        ],
        trials,
    )
    table(out / "per_id.tsv", KEYS + ["ID", "u", "yhat"], predictions)
    table(out / "metrics.tsv", KEYS + ["target", "holdout"] + METRICS, scores)
    result = []
    for key, group in itertools.groupby(
        sorted(scores, key=lambda r: tuple(r[1:8])), lambda r: tuple(r[1:8])
    ):
        arr = np.array([row[9:] for row in group], float)
        vals = []
        for col in arr.T:
            x = col[np.isfinite(col)]
            if not len(x):
                vals.extend([np.nan] * 3)
                continue
            means = (
                np.mean(np.array(list(itertools.product(x, repeat=len(x)))), axis=1)
                if len(x) <= 5
                else np.random.default_rng(739).choice(x, size=(5000, len(x))).mean(1)
            )
            vals.extend([np.mean(x), *np.quantile(means, [0.025, 0.975])])
        result.append([*key, len(arr), *vals])
    table(
        out / "summary.tsv",
        KEYS[1:]
        + ["target", "seeds"]
        + [
            m + "_" + q
            for m in METRICS
            for q in ("mean", "bootstrap025", "bootstrap975")
        ],
        result,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--seeds", type=int, nargs="+", default=[19, 42, 71])
    p.add_argument("--sizes", type=int, nargs="+", default=[64, 104])
    p.add_argument(
        "--settings",
        nargs="+",
        choices=["environment", "genetic"],
        default=["environment", "genetic"],
    )
    a = p.parse_args()
    a.out.mkdir()
    (a.out / "executable.sha256").write_text(
        hashlib.sha256(a.exe.read_bytes()).hexdigest() + "\n"
    )
    trials = []
    predictions = []
    scores = []
    for setting, n, seed in itertools.product(a.settings, a.sizes, a.seeds):
        episode(
            a.exe.resolve(),
            a.out / f"{setting}-{n}-{seed}",
            seed,
            setting,
            n,
            trials,
            predictions,
            scores,
        )
        write_tables(a.out, trials, predictions, scores)


if __name__ == "__main__":
    main()
