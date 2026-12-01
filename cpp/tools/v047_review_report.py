"""Summarize review experiments without refitting or imputing missing fold/subject predictions."""

import argparse, itertools, json, shutil, statistics
from pathlib import Path
import numpy as np
from v044_selection import read
from v047_review_trials import save


def medians(rows, groups, fields):
    key = lambda x: tuple(x[k] for k in groups)
    for group, values in itertools.groupby(sorted(rows, key=key), key=key):
        values = list(values)
        row = dict(zip(groups, group))
        row["n"] = len(values)
        for k in fields:
            numbers = [float(x[k]) for x in values if x[k] not in ("NA", "nan", "")]
            if numbers:
                m = statistics.median(numbers)
                row[k] = m
                row[k + "_MAD"] = statistics.median(abs(n - m) for n in numbers)
        yield row


def main():
    p = argparse.ArgumentParser()
    p.add_argument("medium", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("oracles", nargs="+", type=Path)
    args = p.parse_args()
    v = args.out
    v.mkdir(exist_ok=True, parents=True)
    t = read(args.medium / "runs.tsv")
    observed = [r for r in t if int(r["rep"]) >= 0]
    assert len(observed) == 25 and all(x["exit"] == "0" for x in observed)
    metrics = [
        "wall_s",
        "rss",
        "disk_read_bytes",
        "feature_B",
        "rhs",
        "matvec",
        "cv_probes_used",
        "eligible",
        "rmse",
    ]
    rows = list(medians(observed, ["arm"], metrics))
    save(v / "medium-summary.tsv", rows)
    for n in ("runs", "overlap", "fingerprints"):
        shutil.copyfile(args.medium / (n + ".tsv"), v / ("medium-" + n + ".tsv"))
    measured = read(args.medium / "external.tsv")
    for row in measured:
        if "BV_correlation" in row:
            row["latent_correlation"] = row.pop("BV_correlation")
    save(v / "medium-external.tsv", measured)
    stage = []
    checks = []
    gaps = []
    regrets = []
    external = []
    overlaps = []
    for d in [args.medium, *args.oracles]:
        label = d.name
        if (d / "oracle-grid.tsv").exists():
            for row in read(d / "oracle-grid.tsv"):
                row["panel"] = label
                gaps.append(row)
        for row in read(d / "overlap.tsv"):
            if int(row["repeat"]) >= 0:
                row["input"] = label
                overlaps.append(row)
        for line in read(d / "runs.tsv"):
            i = int(line["rep"])
            arm = line["arm"]
            if i < 0:
                continue
            group = f"d{line['divisions']}-fold{line['split']}-seed{line['seed']}"
            path = d / group / f"{i}-{arm}" / "fit"
            if not path.is_dir():
                continue
            if d == args.medium:
                if (path / "cv_stage_cost.tsv").exists():
                    for st in read(path / "cv_stage_cost.tsv"):
                        stage.append(dict(arm=arm, rep=i, **st))
                if arm == "optimized":
                    other = d / group / f"{i}-rebuild" / "fit"

                    def detail(key):
                        return {
                            (r["alpha"], r["beta"]): r for r in read(key / "search.tsv")
                        }

                    left, right = detail(path), detail(other)
                    assert left.keys() == right.keys()
                    for weight in left:
                        a, b = left[weight], right[weight]
                        assert a["candidate_status"] == b["candidate_status"]
                        for k in [c for c in a if c.startswith("r1f") or c == "mean"]:
                            x, y = float(a[k]), float(b[k])
                            assert (np.isnan(x) and np.isnan(y)) or abs(x - y) < 1e-11
                        checks.append(
                            dict(
                                rep=i,
                                alpha=weight[0],
                                beta=weight[1],
                                cached_score=a["mean"],
                                recomputed=b["mean"],
                                status=a["candidate_status"],
                            )
                        )
            if (d / "oracle-selection.tsv").exists() and arm in (
                "optimized",
                "staged",
                "rebuild",
            ):
                info = next(
                    r
                    for r in read(d / "oracle-selection.tsv")
                    if r["arm"] == arm
                    and r["divisions"] == line["divisions"]
                    and r["split"] == line["split"]
                    and r["seed"] == line["seed"]
                )
                found = next(
                    r
                    for r in read(path / "screening.tsv")
                    if float(r["alpha"]) == float(info["oracle_alpha"])
                    and float(r["beta"]) == float(info["oracle_beta"])
                )
                state = found["review_status"]
                outside = state in ("screened_out", "ineligible")
                regrets.append(
                    dict(
                        input=label,
                        **info,
                        oracle_status=state,
                        coarse_status=found["coarse_status"],
                        coarse_reason=found["coarse_reason"],
                        outside_shortlist=int(outside),
                        in_list_untried=int(
                            not outside and info["reviewed_oracle"] == "0"
                        ),
                        review_failed=int(
                            info["reviewed_oracle"] == "1"
                            and info["eligible_oracle"] == "0"
                        ),
                    )
                )
        for record in read(d / "external.tsv"):
            if int(record["rep"]) < 0 or record["arm"] != "optimized":
                continue
            group = f"d{record['divisions']}-fold{record['split']}-seed{record['seed']}"
            rep = record["rep"]
            actual = read(d / group / f"{rep}-optimized/fit/predictions.tsv")
            invocation = json.loads(
                (d / group / f"{rep}-optimized/command.json").read_text()
            )
            source = Path(invocation[invocation.index("--pheno") + 1]).parent
            truth = {r["ID"]: float(r["phenotype"]) for r in read(source / "truth.tsv")}
            a = {r["id"]: float(r["yhat"]) for r in actual if r["role"] == "candidate"}
            for rival in ("uniform", "staged", "rebuild", "rounds"):
                comparison = d / group / f"{rep}-{rival}/fit/predictions.tsv"
                if not comparison.exists():
                    continue
                b = {
                    r["id"]: float(r["yhat"])
                    for r in read(comparison)
                    if r["role"] == "candidate"
                }
                assert a.keys() == b.keys()
                err_a = np.array([truth[k] - a[k] for k in a])
                err_b = np.array([truth[k] - b[k] for k in a])
                loss = np.square(err_b) - np.square(err_a)
                external.append(
                    dict(
                        input=label,
                        split=record["split"],
                        seed=record["seed"],
                        divisions=record["divisions"],
                        rep=rep,
                        competitor=rival,
                        individuals=len(a),
                        competitor_minus_optimized_MSE=float(np.mean(loss)),
                        competitor_minus_optimized_RMSE=float(
                            np.sqrt(np.mean(err_b**2)) - np.sqrt(np.mean(err_a**2))
                        ),
                        mean_abs_individual_squared_loss_difference=float(
                            np.mean(abs(loss))
                        ),
                    )
                )
    fields = [
        "wall_s",
        "process_cpu_s",
        "process_peak_rss_kib",
        "logical_feature_bytes",
        "train_preload_bytes",
        "training_bytes",
        "cross_bytes",
        "physical_read_bytes",
        "verified_bytes",
        "points",
        "complete",
        "fold_attempts",
        "rhs",
        "matvec",
        "logical_probes",
        "reused_prefix",
        "avoided_slq_matvec",
    ]
    save(v / "stage-costs.tsv", stage)
    save(v / "stage-medians.tsv", list(medians(stage, ["arm", "phase"], fields)))
    save(v / "reuse-by-weight.tsv", checks)
    save(v / "oracle-grid.tsv", gaps)
    save(v / "oracle-shortlist.tsv", regrets)
    save(v / "external-loss.tsv", external)
    save(v / "all-overlap.tsv", overlaps)
    summary = []
    key = lambda r: (r["input"], r["divisions"], r["arm"])
    for g, rr in itertools.groupby(sorted(regrets, key=key), key):
        rr = list(rr)
        summary.append(
            dict(
                input=g[0],
                divisions=g[1],
                policy=g[2],
                trials=len(rr),
                outside_list=sum(r["outside_shortlist"] for r in rr),
                coarse_ineligible=sum(r["oracle_status"] == "ineligible" for r in rr),
                screened_out=sum(r["oracle_status"] == "screened_out" for r in rr),
                outside_rate=np.mean([r["outside_shortlist"] for r in rr]),
                in_list_untried=sum(r["in_list_untried"] for r in rr),
                reviewed_but_failed=sum(r["review_failed"] for r in rr),
                oracle_eligible=sum(int(r["eligible_oracle"]) for r in rr),
                cv_chose_oracle=sum(int(r["selected_oracle"]) for r in rr),
                valid_predictions=sum(r["exit"] == "0" for r in rr),
            )
        )
    save(v / "false-negatives.tsv", summary)


if __name__ == "__main__":
    main()
