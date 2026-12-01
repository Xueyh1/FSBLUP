"""Interleaved same-budget CV runs on one immutable cache and fixed CPU mask."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import shutil
import time

import numpy as np

from v044_selection import read, table


def fingerprint(file):
    digest = hashlib.sha256()
    with file.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(exe, cmd, dest, env):
    dest.mkdir()
    invocation = [str(v) for v in (exe, *cmd, "--out", dest / "fit")]
    (dest / "command.json").write_text(json.dumps(invocation, indent=2) + "\n")
    start = time.monotonic()
    with (dest / "stdout").open("w") as stdout, (dest / "stderr").open("w") as stderr:
        with subprocess.Popen(
            invocation, env=env, stdout=stdout, stderr=stderr
        ) as proc:
            pid, status, usage = os.wait4(proc.pid, 0)
            assert pid == proc.pid
            proc.returncode = os.waitstatus_to_exitcode(status)
    # Linux ru_inblock/ru_oublock count 512-byte units charged by the kernel.
    # Logical FSBLUP feature reads are reported separately; page-cache hits
    # need not incur a block input operation.
    counters = {
        "input_blocks_512B": usage.ru_inblock,
        "output_blocks_512B": usage.ru_oublock,
    }
    (dest / "process-io.json").write_text(json.dumps(counters, indent=2) + "\n")
    seconds = time.monotonic() - start
    (dest / "exit").write_text(f"{proc.returncode}\n")
    return proc.returncode, seconds, usage.ru_inblock * 512, usage.ru_oublock * 512


def first(dest, name):
    path = dest / (name + ".tsv")
    return read(path)[0] if path.exists() else {}


def cost(dest):
    ft = first(dest, "runtime")
    ci = first(dest, "cache_usage")
    cv = first(dest, "tuning")
    logs = []
    for fname in ("cv_pcg_summary.tsv", "pcg_summary.tsv"):
        if (dest / fname).is_file():
            logs.extend(read(dest / fname))
    cv_audits = (
        read(dest / "cv_pcg_summary.tsv")
        if (dest / "cv_pcg_summary.tsv").is_file()
        else []
    )
    rows = dict(
        cv_probes_used=sum(int(l["probes"]) for l in cv_audits),
        rss=ft.get("peak_rss_kib", "NA"),
        blas_threads=ft.get("threads", "NA"),
        domain=cv.get("pd_coverage", "NA"),
        visited=cv.get("candidates_visited", "NA"),
        complete=cv.get("candidates_scored", "NA"),
        eligible=cv.get("approved_scoring_points", cv.get("candidates_scored", "NA")),
        alpha=cv.get("selected_alpha", "NA"),
        beta=cv.get("selected_beta", "NA"),
        rmse=cv.get("selection_score", "NA"),
        feature_B=ci.get("feature_bytes", "NA"),
        verified_B=ci.get("verified_cache_bytes", "NA"),
        attempts=cv.get("fold_attempts", "NA"),
        rhs=sum(int(l["rhs"]) for l in logs),
        matvec=sum(int(l["matvec"]) for l in logs),
        probes=sum(int(l["probes"]) for l in logs),
        compare_s=sum(float(l["likelihood_comparison_s"]) for l in logs),
        max_residual=max(
            (float(l["max_true_residual_over_tolerance"]) for l in logs), default=0
        ),
    )
    return rows


def compare(root, pair):
    left = root / f"{pair}-uniform/fit/predictions.tsv"
    right = root / f"{pair}-staged/fit/predictions.tsv"
    if not left.exists() or not right.exists():
        return []
    l, r = read(left), read(right)
    assert [(x["id"], x["role"]) for x in l] == [(x["id"], x["role"]) for x in r]
    du = np.array([float(b["u"]) - float(a["u"]) for a, b in zip(l, r)])
    dy = np.array([float(b["yhat"]) - float(a["yhat"]) for a, b in zip(l, r)])
    # Export all signed differences in phenotype order. Exact ties keep that order.
    table(
        root / f"delta-{pair}.tsv",
        ["id", "role", "du", "dyhat"],
        ([a["id"], a["role"], u, y] for a, u, y in zip(l, du, dy)),
    )
    ranked = [
        sorted(
            [x for x in rr if x["role"] == "candidate"], key=lambda x: -float(x["u"])
        )
        for rr in (l, r)
    ]
    n = len(ranked[0])
    return [
        [
            pair,
            len(l),
            n,
            k,
            f,
            len({x["id"] for x in ranked[0][:k]} & {x["id"] for x in ranked[1][:k]}),
            np.abs(du).max(),
            np.abs(dy).max(),
        ]
        for f in [1, 5, 10]
        for k in [(n * f + 99) // 100]
    ]


def arm_receipt(work, row):
    """Fingerprint published CLI files; never replace a surviving receipt."""
    arm = work / f"{row['pair']}-{row['arm']}"
    assert (arm / "exit").read_text().strip() == str(row["exit"])
    files = [
        arm / "command.json",
        work / "inputs.tsv",
        work / "config.json",
        arm / "fit/model.tsv",
        arm / "fit/search.tsv",
        arm / "fit/tuning.tsv",
        arm / "fit/predictions.tsv",
        arm / "process-io.json",
    ]
    if int(row["exit"]):
        return
    data = {
        "sha256": {str(f.relative_to(work)): fingerprint(f) for f in files},
        "measurement": {k: str(v) for k, v in row.items()},
    }
    dest = arm / "receipt.json"
    if dest.exists():
        if json.loads(dest.read_text()) != data:
            raise RuntimeError(f"completed arm verification failed: {arm}")
    else:
        payload = json.dumps(data, sort_keys=True, indent=2) + "\n"
        tmp = dest.with_name(f".receipt-{os.getpid()}")
        tmp.write_text(payload)
        os.replace(tmp, dest)


def reusable_arm(out, pair, arm, invocation):
    # Same experiment root may contain several Slurm attempts. Require an
    # exact CLI, input and executable fingerprints, original fold membership,
    # CPU affinity, completed numerical output, and a persisted measurement.
    signature = (out / "inputs.tsv").read_bytes()
    expected = json.loads((out / "config.json").read_text())
    for candidate in sorted(out.parent.parent.glob("attempt-*/work")):
        if candidate == out or not (candidate / "runs.tsv").is_file():
            continue
        if (candidate / "inputs.tsv").read_bytes() != signature:
            continue
        old = json.loads((candidate / "config.json").read_text())
        if any(
            old[k] != expected[k]
            for k in (
                "affinity",
                "n",
                "n_ref",
                "n_candidate",
                "cv_prefix_probe_ceiling",
            )
        ):
            continue
        source = candidate / f"{pair}-{arm}"
        if (
            not (source / "exit").is_file()
            or (source / "exit").read_text().strip() != "0"
        ):
            continue
        if json.loads((source / "command.json").read_text())[:-1] != invocation[:-1]:
            continue
        record = next(
            (
                s
                for s in read(candidate / "runs.tsv")
                if s["pair"] == str(pair) and s["arm"] == arm and s["exit"] == "0"
            ),
            None,
        )
        if record is None:
            continue
        model = first(source / "fit", "model")
        if (
            int(model.get("reference", 0)) != expected["n_ref"]
            or int(model.get("candidate", 0)) != expected["n_candidate"]
        ):
            continue
        if not all(
            (source / "fit" / f).is_file()
            for f in (
                "predictions.tsv",
                "search.tsv",
                "cv_pcg_summary.tsv",
                "pcg_summary.tsv",
            )
        ):
            continue
        arm_receipt(candidate, record)
        return source, record
    return None


def atomic_table(file, header, records):
    tmp = file.with_suffix(".tmp")
    table(tmp, header, records)
    tmp.replace(file)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "exe", "cache", "phenotype", "folds", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--memory-mb", type=int, default=65536)
    p.add_argument("--probes", type=int, default=8)
    p.add_argument("--mc-tol", type=float, default=0.025)
    p.add_argument("--trait", default="trait")
    p.add_argument("--score-prediction", choices=("u", "yhat"), default="u")
    p.add_argument("--slq-depth", type=int, default=18)
    p.add_argument("--trace-rank", type=int)
    p.add_argument("--slq-tol", type=float)
    p.add_argument(
        "--resume",
        action="store_true",
        default=int(os.environ.get("SLURM_RESTART_COUNT", "0")) > 0,
    )
    a = p.parse_args()
    assert a.probes >= 4 and a.probes % 2 == 0 and a.repeats >= 1
    assert a.threads <= len(os.sched_getaffinity(0))
    a.out.mkdir()
    ph = read(a.phenotype)
    folds = read(a.folds)
    repeats = len({x["repeat"] for x in folds})
    nref = sum(x[a.trait] not in ("NA", "") for x in ph)
    nf = len({(x["repeat"], x["fold"]) for x in folds})
    assert nf == 2 and repeats == 1 and len(folds) == nref
    budget = 15 * nf * a.probes
    standard = [
        "fit",
        "--cache",
        a.cache.resolve(),
        "--cache-storage",
        "resident",
        "--cache-backend",
        "operator",
        "--pheno",
        a.phenotype.resolve(),
        "--trait",
        a.trait,
        "--folds-file",
        a.folds.resolve(),
        "--score-prediction",
        a.score_prediction,
        "--metric",
        "rmse",
        "--search-policy",
        "grid",
        "--strict-simplex",
        "--threads",
        a.threads,
        "--memory-mb",
        a.memory_mb,
        "--varcomp",
        "ai-reml",
        "--trace",
        "hutchinson",
        "--slq-reorth",
        "local",
        "--probe-solver",
        "lanczos",
        "--slq-depth",
        a.slq_depth,
        "--slq-batch",
        4,
        "--probe-seed",
        42,
        "--mc-tol",
        a.mc_tol,
        "--preconditioner",
        "nystrom",
        "--log-level",
        "debug",
        "--log-every",
        25,
    ]
    if a.trace_rank is not None:
        standard += ["--trace-rank", a.trace_rank]
    if a.slq_tol is not None:
        standard += ["--slq-tol", a.slq_tol]
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(a.threads), OMP_NUM_THREADS="1")
    arms = {
        "uniform": (a.old, ["--probes", a.probes, "--max-probes", a.probes]),
        "staged": (
            a.exe,
            [
                "--probes",
                a.probes // 2,
                "--max-probes",
                a.probes // 2,
                "--refine-probes",
                a.probes,
                "--refine-top",
                3,
                "--refine-gap",
                ".01",
                "--refine-budget",
                budget // 2,
                "--likelihood-compare",
                "screened",
            ],
        ),
    }
    table(
        a.out / "inputs.tsv",
        ["source", "sha256"],
        (
            (str(path), fingerprint(path))
            for path in (a.old, a.exe, a.phenotype, a.folds, a.cache / "manifest")
        ),
    )
    cpus = sorted(os.sched_getaffinity(0))
    (a.out / "config.json").write_text(
        json.dumps(
            dict(
                job=os.environ.get("SLURM_JOB_ID"),
                affinity=cpus,
                n=len(ph),
                n_ref=nref,
                n_candidate=len(ph) - nref,
                cv_prefix_probe_ceiling=budget,
                note="CV cap counts distinct probe prefixes per attempted fold, excluding the final fit and deterministic operators.",
            ),
            indent=2,
        )
        + "\n"
    )
    samples = []
    agreement = []
    for i in range(a.repeats):
        for arm in ("uniform", "staged") if i % 2 == 0 else ("staged", "uniform"):
            dest = a.out / f"{i}-{arm}"
            exe, extra = arms[arm]
            cmd = [*standard, *extra]
            prior = (
                reusable_arm(
                    a.out,
                    i,
                    arm,
                    [str(x) for x in [exe.resolve(), *cmd, "--out", dest / "fit"]],
                )
                if a.resume
                else None
            )
            if prior:
                source, record = prior
                shutil.copytree(
                    source, dest, ignore=shutil.ignore_patterns("receipt.json")
                )
                receipt = [
                    (
                        str(source),
                        fingerprint(source / "fit" / "predictions.tsv"),
                        fingerprint(source / "fit" / "search.tsv"),
                    )
                ]
                table(
                    dest / "reused.tsv",
                    ["source", "predictions_sha256", "search_sha256"],
                    receipt,
                )
                samples.append(record)
            else:
                status, secs, disk_B, write_B = run(exe.resolve(), cmd, dest, env)
                samples.append(
                    dict(
                        pair=i,
                        arm=arm,
                        exit=status,
                        wall_s=secs,
                        cv_budget=budget,
                        disk_read_bytes=disk_B,
                        disk_write_bytes=write_B,
                        **cost(dest / "fit"),
                    )
                )
            assert int(samples[-1]["cv_probes_used"]) <= budget
            arm_receipt(a.out, samples[-1])
            atomic_table(
                a.out / "runs.tsv", list(samples[0]), (r.values() for r in samples)
            )
        agreement.extend(compare(a.out, i))
        atomic_table(
            a.out / "overlap.tsv",
            ["pair", "N", "candidates", "k", "percent", "hit", "max_du", "max_dyhat"],
            agreement,
        )
    if any(int(r["exit"]) for r in samples):
        raise SystemExit(
            "one or more fits exited unsuccessfully; see each exit and stderr"
        )


if __name__ == "__main__":
    main()
