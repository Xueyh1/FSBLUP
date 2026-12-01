"""Audit terminal Slurm arms, compare per-ID deployment and retain incomplete states."""
import argparse
from array import array
import csv
import gzip
import hashlib
import math
from pathlib import Path
import re
import statistics


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def first(path):
    return next(rows(path))


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for buf in iter(lambda: f.read(1 << 20), b""):
            h.update(buf)
        return h.hexdigest()


def table(path, header, records):
    with path.open("x") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(records)


def finished(arm, n, nref):
    fit = arm/"fit"
    receipts = (arm/"outputs.sha256").read_text().splitlines()
    assert sorted(Path(line.split(maxsplit=1)[1]).name for line in receipts) == [
        "model.tsv","predictions.tsv","search.tsv","tuning.tsv"], arm
    for line in receipts:
        checksum, source = line.split(maxsplit=1)
        assert digest(fit/Path(source).name) == checksum, (arm, source)
    model = first(fit/"model.tsv")
    assert (int(model["reference"]), int(model["candidate"])) == (nref, n-nref)
    p = list(rows(fit/"predictions.tsv"))
    ids = [v["id"] for v in p]
    assert len(p) == len(set(ids)) == n
    assert sum(v["role"] == "reference" for v in p) == nref
    assert sum(v["role"] == "candidate" for v in p) == n-nref
    for v in p:
        for k in ("u", "yhat"):
            v[k] = float(v[k])
            assert math.isfinite(v[k])
    cv = list(rows(fit/"cv_pcg_summary.tsv"))
    final = list(rows(fit/"pcg_summary.tsv"))
    assert len(final) == 1 and float(final[0]["max_true_residual_over_tolerance"]) <= 1.
    for key in ("Vu", "Ve"):
        assert math.isfinite(float(model[key])) and float(model[key]) >= 0
    audit = cv + final
    rhs = sum(int(v["rhs"]) for v in audit)
    products = sum(int(v["matvec"]) for v in audit)
    cross = sum(int(v["cross_rhs"]) for v in audit)
    rt = first(fit/"runtime.tsv")
    t = first(fit/"tuning.tsv")
    if (fit/"deployment.tsv").exists():
        dep = first(fit/"deployment.tsv")
        assert dep["prediction_validated"] == "1"
        attempts = list(rows(fit/"final_attempts.tsv"))
        assert len(attempts) == int(dep["attempts"])
        cross = sum(int(v["cross_rhs"]) for v in cv) + sum(int(v["cross_RHS"]) for v in attempts)
        rhs = int(dep["total_RHS"])
        products = int(dep["total_matvec_including_cross"])-cross
    resource = (arm/"resources.tsv").read_text().strip().split()
    assert int(resource[-1]) == 0
    assert int(rt["threads"]) == 8
    logical_prefix = sum(int(v["probes"]) for v in cv)
    reuse_file = fit/"cv_reuse.tsv"
    reused_prefix = sum(int(v["reused_prefix"]) for v in rows(reuse_file)) if reuse_file.is_file() else 0
    assert 0 <= reused_prefix <= logical_prefix
    cost = [*resource[:6], t["selected_alpha"], t["selected_beta"],
            t["selection_score"], t["candidates_fully_scored"],
            logical_prefix, rhs, products, model["Vu"], model["Ve"],
            max(float(v["max_true_residual_over_tolerance"]) for v in audit),
            digest(fit/"predictions.tsv"),t.get("approved_scoring_points",t["candidates_scored"]),
            first(fit/"cache_usage.tsv")["feature_bytes"],cross,products+cross,t["candidates_scored"],reused_prefix,logical_prefix-reused_prefix]
    return p, cost


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--completed-jobs",type=Path,
                   help="file of expected Slurm job IDs; require all three completed arms per job")
    a = p.parse_args()
    a.out.mkdir()
    status, costs, comparison, stages, repeated = [], [], [], [], []
    first_arm = {}
    for job in sorted(a.root.glob("attempt-*")):
        env = (job/"environment.txt").read_text()
        host = env.splitlines()[0]
        assert host != "cnode1001"
        mask = re.search(r"current affinity list: ([\d,-]+)", env).group(1)
        prediction = {}
        for name in ("uniform", "legacy", "optimized"):
            arm = job/name
            if not (arm/"exit").exists():
                status.append([job.name, host, mask, name, "no_exit_receipt" if arm.exists() else "no_arm_directory", ""])
                continue
            rc = int((arm/"exit").read_text())
            status.append([job.name, host, mask, name, "failed" if rc else "complete", rc])
            if rc:
                continue
            preds, cost = finished(arm, 150000, 120000)
            # Keep compact numerical references across replicates. A length prefix
            # preserves ID boundaries even for TSV-quoted names.
            identity = hashlib.sha256()
            for row in preds:
                key = row["id"].encode()
                identity.update(len(key).to_bytes(8,"little")+key+row["role"].encode())
            order = sorted((row for row in preds if row["role"]=="candidate"),key=lambda row:-row["u"])
            selected = {q:{row["id"] for row in order[:(len(order)*q+99)//100]} for q in (1,5,10)}
            if name in first_arm:
                source, keys, u, y, original = first_arm[name]
                assert keys == identity.digest(), (job,name,"ID order changed")
                du=max(abs(value-row["u"]) for value,row in zip(u,preds))
                dy=max(abs(value-row["yhat"]) for value,row in zip(y,preds))
                for q in selected:
                    repeated.append([source,job.name,name,du,dy,q,len(selected[q]),len(selected[q]&original[q])])
            else:
                first_arm[name]=(job.name,identity.digest(),array("d",(row["u"] for row in preds)),
                                 array("d",(row["yhat"] for row in preds)),selected)
            prediction[name] = preds
            costs.append([job.name, host, mask, name, *cost])
            for source in ("timing", "cache_usage", "cv_stage_cost", "deployment",
                           "final_attempts"):
                file = arm/"fit"/(source+".tsv")
                if file.is_file():
                    for index, row in enumerate(rows(file)):
                        label = row.get("phase", row.get("stage", str(index)))
                        stages.extend((job.name, name, source, label, field, value)
                                      for field, value in row.items())
        for left, right in (("uniform","legacy"), ("uniform","optimized"), ("legacy","optimized")):
            if left not in prediction or right not in prediction:
                continue
            x,y = prediction[left], prediction[right]
            assert [(v["id"],v["role"]) for v in x] == [(v["id"],v["role"]) for v in y]
            ranks = [[v["id"] for v in sorted((v for v in pop if v["role"]=="candidate"),
                                               key=lambda v: -v["u"])] for pop in (x,y)]
            with gzip.open(a.out/f"{job.name}-{left}-{right}-ids.tsv.gz","xt") as f:
                w = csv.writer(f,delimiter="\t",lineterminator="\n")
                w.writerow(["id","role","du_right_minus_left","dyhat_right_minus_left"])
                w.writerows([i["id"],i["role"],j["u"]-i["u"],j["yhat"]-i["yhat"]] for i,j in zip(x,y))
            delta = [max(abs(i[k]-j[k]) for i,j in zip(x,y)) for k in ("u","yhat")]
            for pct in (1,5,10):
                k = (len(ranks[0])*pct+99)//100
                comparison.append([job.name,left,right,*delta,pct,k,len(set(ranks[0][:k]) & set(ranks[1][:k]))])
    if a.completed_jobs:
        ids = a.completed_jobs.read_text().split()
        expected = {(job, arm) for job in ids for arm in ("uniform","legacy","optimized")}
        observed = {(r[0].split("-")[1], r[3]) for r in status if r[4] == "complete"}
        if not ids or len(ids) != len(set(ids)) or len(status) != len(expected) or observed != expected:
            raise ValueError(f"terminal receipt inventory differs: missing {sorted(expected-observed)}, "
                             f"unexpected {sorted(observed-expected)}")
    table(a.out/"status.tsv",["job","host","affinity","arm","state","exit"],status)
    table(a.out/"cost.tsv",["job","host","affinity","arm","wall_s","user_s","system_s",
          "peak_rss_kib","fs_inputs","fs_outputs","alpha","beta","rmse","cv_complete",
          "cv_probes","total_rhs","total_matvec","Vu","Ve","max_residual_ratio","prediction_sha256","eligible","logical_feature_bytes","cross_rhs","total_matvec_including_cross","cv_scored_any_precision",
          "cv_reused_prefix_entries","cv_new_prefix_entries"],costs)
    cost_index = {(row[0], row[3]): row for row in costs}
    wall_pairs = []
    for job, left, right, du, dy, percent, _, _ in comparison:
        if percent != 1:
            continue
        a_cost, b_cost = cost_index[job,left], cost_index[job,right]
        a_wall, b_wall = float(a_cost[4]), float(b_cost[4])
        wall_pairs.append([job,left,right,a_wall,b_wall,b_wall-a_wall,b_wall/a_wall,
                           int(a_cost[10:12]==b_cost[10:12]),int(du==dy==0)])
    table(a.out/"paired-wall.tsv",["job","left","right","left_wall_s","right_wall_s",
          "right_minus_left_s","right_over_left","same_weights","identical_predictions"],wall_pairs)
    table(a.out/"repeatability.tsv", ["reference_job","job","arm","max_du","max_dyhat",
          "percent","k","overlap"],repeated)
    table(a.out/"stages.tsv", ["job","arm","source","stage","field","value"], stages)
    common = {r[0] for r in comparison if r[1:3] == ["uniform", "optimized"]}
    # Only complete matched three-arm replicates enter this summary.
    triplets = {job for job in common if sum(r[0] == job for r in costs) == 3}
    summary = []
    for name in ("uniform", "legacy", "optimized"):
        selected = [row for row in costs if row[0] in triplets and row[3] == name]
        for column, metric in ((4,"wall_s"),(5,"user_s"),(6,"system_s"),
                               (7,"peak_rss_kib"),(13,"cv_complete"),
                               (14,"cv_probes"),(15,"rhs"),(16,"matvec"),(21,"eligible"),
                               (22,"logical_feature_bytes"),(25,"cv_scored_any_precision"),
                               (26,"cv_reused_prefix_entries"),(27,"cv_new_prefix_entries")):
            values = [float(row[column]) for row in selected]
            if values:
                med = statistics.median(values)
                summary.append((name, metric, len(values), med,
                                statistics.median(abs(x-med) for x in values),
                                min(values), max(values)))
    table(a.out/"matched-costs.tsv",["arm","metric","completed_triplets","median","MAD","min","max"],summary)
    table(a.out/"predictions.tsv",["job","left","right","max_du","max_dyhat","percent","k","overlap"],comparison)


if __name__ == "__main__":
    main()
