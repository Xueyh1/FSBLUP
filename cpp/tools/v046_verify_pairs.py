"""Independent post-fit audit of numerical, ranking and accounting evidence in a paired block."""

import argparse, csv, hashlib, json, math
from pathlib import Path


def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, records):
    if not records:
        return
    records = list(records)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as f:
        w = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    tmp.replace(path)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--expected-pairs", type=int)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    root = a.work
    for source in tsv(root / "inputs.tsv"):
        assert sha(Path(source["source"])) == source["sha256"], source["source"]
    config = json.loads((root / "config.json").read_text())
    runs = tsv(root / "runs.tsv")
    if a.expected_pairs is not None:
        assert len(runs) == 2 * a.expected_pairs
    arms = []
    rank_rows = []
    stage_rows = []
    values = {}
    for rec in runs:
        pair = int(rec["pair"])
        arm = rec["arm"]
        work = root / f"{pair}-{arm}"
        fit = work / "fit"
        opts = json.loads((work / "command.json").read_text())
        pheno = Path(opts[opts.index("--pheno") + 1])
        score_mode = opts[opts.index("--score-prediction") + 1]
        nf = 2
        assert len(config["affinity"]) >= int(opts[opts.index("--threads") + 1])
        io = json.loads((work / "process-io.json").read_text())
        assert int(rec["disk_read_bytes"]) == io["input_blocks_512B"] * 512
        assert int(rec["disk_write_bytes"]) == io["output_blocks_512B"] * 512
        code = int((work / "exit").read_text())
        assert code == int(rec["exit"])
        audit = (
            tsv(fit / "cv_pcg_summary.tsv")
            if (fit / "cv_pcg_summary.tsv").exists()
            else []
        )
        final = (
            tsv(fit / "pcg_summary.tsv") if (fit / "pcg_summary.tsv").exists() else []
        )
        for label, fits in (
            ("uniform_cv", [f for f in audit if f.get("stage", "fit") == "fit"]),
            ("screen", [f for f in audit if f.get("stage") == "screen"]),
            ("review", [f for f in audit if f.get("stage") == "review"]),
            ("final", final),
        ):
            if not fits:
                continue
            stage = dict(pair=pair, arm=arm, stage=label, fits=len(fits))
            for key in ("probes", "rhs", "matvec"):
                stage[key] = sum(int(f[key]) for f in fits)
            # Operator time is nested within the fitting timers.
            for key in (
                "operator_s",
                "prec_seconds",
                "estimation_s",
                "gls_s",
                "predict_s",
                "likelihood_comparison_s",
            ):
                stage[key] = sum(float(f[key]) for f in fits)
            stage_rows.append(stage)
        prefix = sum(int(x["probes"]) for x in audit)
        assert prefix == int(rec["cv_probes_used"]) <= int(rec["cv_budget"])
        for k in ("rhs", "matvec", "probes"):
            assert sum(int(x[k]) for x in audit + final) == int(rec[k])
        ftab = tsv(fit / "search.tsv") if (fit / "search.tsv").exists() else []
        chosen = next((x for x in ftab if x["full_status"] == "selected"), {})
        counts = sum(int(x["valid"]) for x in ftab)
        rev = 0
        if arm == "staged" and ftab:
            screening = tsv(fit / "screening.tsv")
            lim = int(opts[opts.index("--refine-budget") + 1])
            capped = sum(int(x["reserved_probes"]) for x in screening)
            used = sum(int(x["actual_probes"]) for x in screening)
            assert used <= capped <= lim and used == sum(
                int(x["probes"]) for x in audit if x["stage"] == "review"
            )
            rev = sum(x["review_status"] == "reviewed" for x in screening)
            assert rev == int(rec["eligible"])
            if chosen:
                assert (
                    chosen["review_attempted"]
                    == chosen["eligible_for_selection"]
                    == "1"
                )
        if ftab:
            assert (
                counts == int(rec["complete"])
                and len(ftab) == int(rec["visited"]) == 15
            )
        failure = ""
        if code:
            message = fit / "failure.txt"
            failure = (
                message.read_text().strip()
                if message.is_file()
                else (work / "stderr").read_text(errors="replace").splitlines()[-1]
            )
        checksum = "NA"
        pcg_residual = max(
            (float(r["max_true_residual_over_tolerance"]) for r in final), default=None
        )
        receipt = work / "receipt.json"
        if not code and (receipt.is_file() or a.expected_pairs is not None):
            proof = json.loads(receipt.read_text())
            for filename, digest in proof["sha256"].items():
                assert sha(root / filename) == digest, (
                    filename,
                    "data differ from checkpoint",
                )
            assert proof["measurement"] == rec
        if not code:
            assert 0 <= pcg_residual <= 1.0000000001 and chosen
            observed = tsv(pheno)
            pred = tsv(fit / "predictions.tsv")
            col = opts[opts.index("--trait") + 1]
            assert (
                len(pred) == config["n"]
                and all(r["ID"] == y["id"] for r, y in zip(observed, pred))
                and len({x["id"] for x in pred}) == len(pred)
            )
            assert all(
                (r[col] == "NA") == (y["role"] == "candidate")
                for r, y in zip(observed, pred)
            )
            assert sum(x["role"] == "reference" for x in pred) == config["n_ref"]
            assert all(math.isfinite(float(x[k])) for x in pred for k in ("u", "yhat"))
            t = tsv(fit / "tuning.tsv")[0]
            assert t["score_prediction"] == score_mode and all(
                t["selected_" + w] == chosen[w] for w in ("alpha", "beta")
            )
            fscore = [
                float(v)
                for key, v in chosen.items()
                if key.startswith("r1f") and key.split("f")[-1].isdigit()
            ]
            assert (
                len(fscore) == nf
                and abs(sum(fscore) / nf - float(t["selection_score"])) < 1e-10
            )
            if (fit / "paired_cv.tsv").is_file():
                paired = tsv(fit / "paired_cv.tsv")
                assert (
                    len(paired) == nf
                    and abs(
                        sum(float(x["competitor_minus_selected"]) for x in paired) / nf
                        - float(t["paired_difference"])
                    )
                    < 1e-12
                )
            # Retain only the current pair in memory.
            values[pair, arm] = [
                (x["id"], x["role"], float(x["u"]), float(x["yhat"])) for x in pred
            ]
            checksum = sha(fit / "predictions.tsv")
        arms.append(
            dict(
                pair=pair,
                arm=arm,
                exit=code,
                eligible=rec["eligible"],
                scored=counts,
                actual_cv_prefixes=prefix,
                reviewed=rev,
                disk_read_B=rec["disk_read_bytes"],
                rhs=rec["rhs"],
                matvec=rec["matvec"],
                residual=pcg_residual,
                alpha=chosen.get("alpha", "NA"),
                beta=chosen.get("beta", "NA"),
                predictions_sha256=checksum,
                failure=failure,
            )
        )
        if (pair, "uniform") in values and (pair, "staged") in values:
            left, right = values.pop((pair, "uniform")), values.pop((pair, "staged"))
            assert all(x[:2] == y[:2] for x, y in zip(left, right))
            q = [
                [
                    r[0]
                    for r in sorted(
                        [row for row in rows if row[1] == "candidate"],
                        key=lambda row: -row[2],
                    )
                ]
                for rows in (left, right)
            ]
            n = len(q[0])
            du = max(abs(x[2] - y[2]) for x, y in zip(left, right))
            dy = max(abs(x[3] - y[3]) for x, y in zip(left, right))
            reported = (
                tsv(root / "overlap.tsv") if (root / "overlap.tsv").exists() else []
            )
            for f in [1, 5, 10]:
                k = (n * f + 99) // 100
                hits = len(set(q[0][:k]).intersection(q[1][:k]))
                v = next(
                    (
                        x
                        for x in reported
                        if (int(x["pair"]), int(x["percent"])) == (pair, f)
                    ),
                    None,
                )
                if v is not None:
                    assert (
                        hits == int(v["hit"])
                        and du == float(v["max_du"])
                        and dy == float(v["max_dyhat"])
                    )
                rank_rows.append(
                    dict(
                        pair=pair,
                        percent=f,
                        candidates=n,
                        k=k,
                        overlap=hits,
                        max_du=du,
                        max_dyhat=dy,
                    )
                )
    write(a.out / "arms.tsv", arms)
    write(a.out / "ranking.tsv", rank_rows)
    write(a.out / "stage-costs.tsv", stage_rows)


if __name__ == "__main__":
    main()
