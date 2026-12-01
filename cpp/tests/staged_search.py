"""Exercise the real shortlist, paired rows and resource ledger with deterministic folds."""

import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def table(path, header, rows):
    with path.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    ids = [f"i{i:02d}" for i in range(36)]
    for offset, layer in enumerate("AGO"):
        table(
            d / layer,
            ["id", *ids],
            (
                [
                    key,
                    *[
                        (0.4 + 0.19 * ((i + offset * 3) % 13)) if i == j else 0
                        for j in range(len(ids))
                    ],
                ]
                for i, key in enumerate(ids)
            ),
        )
    y = [
        (name, math.sin(i * 1.79) + 0.15 * math.cos(i))
        for i, name in enumerate(ids[:30])
    ]
    y += [(name, "NA") for name in ids[30:]]
    table(d / "y", ["id", "trait"], y)
    table(d / "y-permuted", ["id", "trait"], reversed(y))
    table(
        d / "folds",
        ["repeat", "fold", "id"],
        ((1, 1 + i % 2, key) for i, key in enumerate(ids[:30])),
    )
    table(
        d / "renamed",
        ["repeat", "fold", "id"],
        ((1, 42 - i % 2, key) for i, key in enumerate(ids[:30])),
    )
    base = [
        sys.argv[1],
        "fit",
        *[str(v) for layer in "AGO" for v in ("--" + layer, d / layer)],
        "--id",
        "id",
        "--trait",
        "trait",
        "--metric",
        "rmse",
        "--score-prediction",
        "yhat",
        "--search-policy",
        "grid",
        "--strict-simplex",
        "--trace",
        "hutchinson",
        "--probes",
        "4",
        "--refine-probes",
        "8",
        "--refine-top",
        "3",
        "--refine-gap",
        "0",
        "--slq-depth",
        "18",
        "--mc-tol",
        ".5",
        "--slq-tol",
        "1e-4",
    ]
    outcomes = []
    for j, (yfile, folds, threads, cap) in enumerate(
        [("y", "folds", 1, 64), ("y-permuted", "renamed", 2, 64), ("y", "folds", 1, 1)]
    ):
        out = d / f"fit{j}"
        p = subprocess.run(
            [
                *base,
                "--pheno",
                str(d / yfile),
                "--folds-file",
                str(d / folds),
                "--parallel",
                "weights",
                "--threads",
                str(threads),
                "--refine-budget",
                str(cap),
                "--out",
                str(out),
            ],
            capture_output=True,
            text=True,
        )
        if cap == 1:
            assert (
                p.returncode != 0
                and "no candidate completed high-precision review" in p.stderr
            ), p.stderr
        else:
            assert p.returncode == 0, p.stderr
        sheet = read(out / "screening.tsv")
        assert len(sheet) == 15
        assert (
            sum(int(x["actual_probes"]) for x in sheet)
            <= sum(int(x["reserved_probes"]) for x in sheet)
            <= cap
        )
        valid = [row for row in sheet if math.isfinite(float(row["coarse_score"]))]
        if valid:
            winner = min(valid, key=lambda row: float(row["coarse_score"]))
            radii = [
                max(abs(float(row[k]) - float(winner[k])) for k in ("alpha", "beta"))
                for row in sheet
            ]
            ring = min(r for r in radii if r > 0)
            assert [row["nearest_visited_neighbor"] == "1" for row in sheet] == [
                r == ring for r in radii
            ]
            assert all(
                row["review_status"] != "screened_out"
                for row in valid
                if row["nearest_visited_neighbor"] == "1"
            )
        tun = read(out / "tuning.tsv")[0]
        assert int(tun["unresolved_challengers"]) > 0
        if cap > 1:
            paired = read(out / "paired_cv.tsv")
            assert len(paired) == 2 and all(x["shared_prefix"] == "8" for x in paired)
            for row in paired:
                assert row["uncertainty_status"] == "conditional_paired_logdet"
                assert abs(float(row["paired_logdet_se"])) < 1e-10
            diff = sum(float(x["competitor_minus_selected"]) for x in paired) / 2
            assert abs(diff - float(tun["paired_difference"])) < 1e-12
            outcomes.append(
                (
                    [(x["alpha"], x["beta"], x["review_status"]) for x in sheet],
                    (tun["selected_alpha"], tun["selected_beta"]),
                    {x["id"]: float(x["yhat"]) for x in read(out / "predictions.tsv")},
                )
            )
    assert outcomes[0][:2] == outcomes[1][:2]
    assert (
        max(abs(v - outcomes[1][2][key]) for key, v in outcomes[0][2].items()) < 1e-10
    )

    def competitive(tag, reuse, folds, threads, seed=42, depth=18):
        destination = d / tag
        opts = list(base)
        opts[opts.index("--slq-depth") + 1] = str(depth)
        args = [
            *opts,
            "--pheno",
            str(d / "y"),
            "--folds-file",
            str(d / folds),
            "--parallel",
            "weights",
            "--threads",
            str(threads),
            "--refine-budget",
            "64",
            "--review-policy",
            "competitive",
            "--review-reuse",
            reuse,
            "--probe-seed",
            str(seed),
            "--refine-reml-maxiter",
            "224",
            "--refine-slq-tol",
            "1e-5",
            "--out",
            str(destination),
        ]
        proc = subprocess.run(args, capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        return destination

    cached = competitive("prefix", "prefix", "folds", 1)
    rebuilt = competitive("rebuild", "off", "folds", 1)
    renamed = competitive("renumbered", "prefix", "renamed", 2)

    def reviewed(folder):
        return [
            (r["alpha"], r["beta"], r["review_status"], r["review_score"])
            for r in read(folder / "screening.tsv")
        ]

    assert reviewed(cached) == reviewed(rebuilt) == reviewed(renamed)
    assert (cached / "predictions.tsv").read_bytes() == (
        rebuilt / "predictions.tsv"
    ).read_bytes()
    entries = read(cached / "cv_reuse.tsv")
    reviews = [
        x for x in entries if x["stage"] == "review" and int(x["reused_prefix"]) > 0
    ]
    assert reviews and all(x["reused_prefix"] == "4" for x in reviews)
    assert all(
        any(
            c["stage"] == "screen"
            and c["context"] == x["context"]
            and c["key_sha256"] == x["key_sha256"]
            for c in entries
        )
        for x in reviews
    )
    assert all(x["reused_prefix"] == "0" for x in read(rebuilt / "cv_reuse.tsv"))
    audit = read(cached / "screening.tsv")
    assert (
        sum(int(x["reserved_probes"]) - int(x["returned_probes"]) for x in audit)
        == sum(int(x["actual_probes"]) for x in audit)
        <= 64
    )
    old_keys = {r["key_sha256"] for r in reviews}
    for tag, seed, depth in [("seed", 19, 18), ("depth", 42, 19)]:
        alt = competitive(tag, "prefix", "folds", 1, seed, depth)
        keys = {
            r["key_sha256"]
            for r in read(alt / "cv_reuse.tsv")
            if int(r["reused_prefix"])
        }
        assert keys and old_keys.isdisjoint(keys)
    settings = read(cached / "cv_precision.tsv")
    assert (
        settings[1]["max_reml_iterations"] == "224"
        and float(settings[1]["slq_tolerance"]) == 1e-5
    )
