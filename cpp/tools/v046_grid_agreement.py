"""Align high-prefix scores by physical grid point in each completed experimental pair."""

import argparse
from pathlib import Path
from v044_selection import read, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("work", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
rows = []
summary = []
for k in range(3):
    baseline = a.work / f"{k}-uniform/fit"
    staged = a.work / f"{k}-staged/fit"
    if (
        not (baseline / "search.tsv").exists()
        or not (staged / "screening.tsv").exists()
    ):
        continue

    def points(path):
        return {(float(r["alpha"]), float(r["beta"])): r for r in read(path)}

    coarse = points(staged / "screening.tsv")
    fine = points(staged / "search.tsv")
    ref = points(baseline / "search.tsv")
    assert ref.keys() == coarse.keys() == fine.keys() and len(ref) == 15
    t = read(baseline / "tuning.tsv")[0]
    key = (float(t["selected_alpha"]), float(t["selected_beta"]))
    diffs = []
    for w, old in ref.items():
        sc = coarse[w]
        review = sc["review_status"] == "reviewed"
        delta = "NA"
        if review and old["valid"] == "1":
            delta = float(sc["review_score"]) - float(old["mean"])
            diffs.append(abs(delta))
        rows.append(
            [
                k,
                *w,
                old["valid"],
                old["mean"],
                sc["coarse_score"],
                sc["review_status"],
                sc["review_score"],
                delta,
                old["reason"],
                sc["review_reason"] or "NA",
            ]
        )
    f = read(staged / "tuning.tsv")[0]
    summary.append(
        [
            k,
            *key,
            *[f[x] for x in ("selected_alpha", "selected_beta")],
            coarse[key]["review_status"] if key in coarse else "no_selected_weight",
            len(diffs),
            max(diffs, default="NA"),
        ]
    )
a.out.mkdir(exist_ok=True, parents=True)
table(
    a.out / "common-weights.tsv",
    [
        "pair",
        "alpha",
        "beta",
        "uniform_valid",
        "uniform_score",
        "coarse_score",
        "review_status",
        "fine_score",
        "fine_minus_uniform",
        "uniform_reason",
        "review_reason",
    ],
    rows,
)
table(
    a.out / "common-weights-summary.tsv",
    [
        "pair",
        "uniform_alpha",
        "uniform_beta",
        "staged_alpha",
        "staged_beta",
        "uniform_winner_review",
        "common_high_scores",
        "max_difference_at_same_weight",
    ],
    summary,
)
