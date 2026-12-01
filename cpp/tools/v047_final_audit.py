"""Replay every generated 0.4.6 CV case and compare the final fit to independent profile GLS."""

import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy.linalg import null_space
from v044_selection import table, read
from v046_profile_audit import matrices, prefix_signs, profile


def limit_replay(exe, baseline, out):
    # First measure the uncapped search to place a hard limit precisely in
    # its subsequent deployment. Final weights are always chosen by CV.
    source = baseline / "fold91-seed19-budget32-resident.command.json"
    base = json.loads(source.read_text())[1:-2]
    out.mkdir()
    result = []

    def execute(name, arguments):
        dest = out / name
        cmd = [str(exe), *map(str, arguments), "--out", str(dest)]
        (out / (name + ".command.json")).write_text(json.dumps(cmd) + "\n")
        proc = subprocess.run(cmd, text=True, capture_output=True)
        (out / (name + ".stderr")).write_text(proc.stderr)
        (out / (name + ".exit")).write_text(str(proc.returncode) + "\n")

        def first(file):
            return (
                read(dest / (file + ".tsv"))[0]
                if (dest / (file + ".tsv")).exists()
                else {}
            )

        ledger = first("algorithm_budget")
        deployment = first("deployment")
        result.append(
            [
                name,
                proc.returncode,
                ledger.get("stage", "NA"),
                ledger.get("status", "NA"),
                ledger.get("RHS", "NA"),
                ledger.get("matvec_including_cross", "NA"),
                deployment.get("attempts", 0),
                int((dest / "predictions.tsv").exists()),
            ]
        )
        return proc.returncode, dest

    limits = [
        "--final-fit-policy",
        "retry",
        "--final-max-probes",
        32,
        "--total-matvec-budget",
        1000000,
    ]
    rc, d = execute("measured", [*base, *limits])
    assert rc == 0
    ledger = read(d / "algorithm_budget.tsv")[0]
    deployment = read(d / "deployment.tsv")[0]
    assert int(ledger["RHS"]) == int(deployment["total_RHS"])
    assert int(ledger["matvec_including_cross"]) == int(
        deployment["total_matvec_including_cross"]
    )
    cap = (
        int(deployment["CV_matvec_including_cross"])
        + int(read(d / "final_attempts.tsv")[0]["matvec_including_cross"])
        + 1
    )
    rc, d = execute("global-during-retry", [*base, *limits[:-1], cap])
    assert rc and not (d / "predictions.tsv").exists()
    audit = read(d / "algorithm_budget.tsv")[0]
    assert (
        audit["stage"] == "final"
        and int(audit["matvec_including_cross"]) <= cap
        and read(d / "final_attempts.tsv")[-1]["failure_kind"] == "resource_limit"
    )
    for workers in (1, 2):
        cmd = list(base)
        cmd[cmd.index("--threads") + 1] = str(workers)
        rc, d = execute(
            "abort-cv-" + str(workers),
            [*cmd, "--parallel", "weights", "--total-matvec-budget", 1],
        )
        assert rc and not (d / "predictions.tsv").exists()
        audit = read(d / "algorithm_budget.tsv")[0]
        assert audit["stage"] == "cv" and int(audit["matvec_including_cross"]) <= 1
    direct = [
        "fit",
        "--pheno",
        baseline / "y",
        "--trait",
        "trait",
        "--cache",
        baseline / "cache",
        "--cache-backend",
        "operator",
        "--cache-storage",
        "resident",
        "--alpha",
        ".25",
        "--beta",
        ".5",
        "--trace",
        "hutchinson",
        "--probe-seed",
        42,
        "--final-probes",
        8,
        "--final-fit-policy",
        "retry",
        "--final-mc-tol",
        ".8",
        "--final-slq-tol",
        "1e-5",
        "--final-reml-tol",
        "1e-7",
    ]
    rc, d = execute(
        "restart-scale",
        [
            *direct,
            "--final-reml-maxiter",
            0,
            "--final-max-probes",
            8,
            "--final-attempts",
            2,
        ],
    )
    steps = read(d / "final_attempts.tsv")
    assert rc and len(steps) == 2 and steps[1]["start"] == "rescaled_initial_variances"
    assert (
        steps[0]["mc_tol"] == steps[1]["mc_tol"]
        and steps[0]["reml_tol"] == steps[1]["reml_tol"]
    )
    rc, d = execute(
        "depth-ladder",
        [
            *direct,
            "--final-slq-depth",
            2,
            "--final-max-depth",
            32,
            "--final-max-probes",
            64,
            "--final-attempts",
            5,
        ],
    )
    steps = read(d / "final_attempts.tsv")
    assert len(steps) >= 2 and any(int(step["slq_depth"]) > 2 for step in steps)
    table(
        out / "limits.tsv",
        [
            "case",
            "exit",
            "global_stage",
            "global_status",
            "charged_RHS",
            "charged_matvec",
            "final_attempts",
            "predictions",
        ],
        result,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("exe", "baseline", "out"):
        p.add_argument(k, type=Path)
    p.add_argument(
        "--collect",
        action="store_true",
        help="recompute independent references from previously completed commands",
    )
    p.add_argument(
        "--limits-only",
        action="store_true",
        help="check exact global cutoffs and retry schedules",
    )
    args = p.parse_args()
    d = args.baseline.resolve()
    exe = args.exe.resolve()
    out = args.out
    if args.limits_only:
        return limit_replay(exe, d, out)
    out.mkdir(exist_ok=args.collect)
    grm, omic = matrices(d)
    ph = read(d / "y")
    ids = [r["ID"] for r in ph]
    y = np.array([float(r["trait"]) if r["trait"] != "NA" else np.nan for r in ph])
    ref = np.where(np.isfinite(y))[0]
    held = np.where(~np.isfinite(y))[0]
    q = null_space(np.ones((1, len(ref))))
    rows = []
    pairs = []
    attempts = []
    for case in read(d / "summary.tsv"):
        name = case["run"]
        original = json.loads((d / (name + ".command.json")).read_text())
        alpha, beta = map(float, [case["selected_a"], case["selected_b"]])
        K = (1 - alpha - beta + 1e-6) * np.eye(len(ids)) + beta * grm + alpha * omic
        target, vu, ve, u, yhat = profile(K, ref, y)
        eig, axis = np.linalg.eigh(q.T @ K[np.ix_(ref, ref)] @ q)
        energy = (axis.T @ q.T @ y[ref]) ** 2
        for policy in ["strict", "retry"]:
            dest = out / (name + "-" + policy)
            cmd = [str(exe), *original[1:-2], "--final-fit-policy", policy]
            if policy == "retry":
                cmd += [
                    "--final-attempts",
                    "3",
                    "--final-max-probes",
                    "32",
                    "--final-probe-budget",
                    "72",
                    "--final-rhs-budget",
                    "10000",
                    "--final-matvec-budget",
                    "300000",
                    "--final-max-depth",
                    "64",
                    "--final-seconds",
                    "180",
                ]
            cmd += ["--out", str(dest)]
            command_file = out / (dest.name + ".command.json")
            rc_file = out / (dest.name + ".exit")
            if args.collect:
                assert json.loads(command_file.read_text()) == cmd
                rc = int(rc_file.read_text())
            else:
                command_file.write_text(json.dumps(cmd) + "\n")
                res = subprocess.run(cmd, text=True, capture_output=True)
                (out / (dest.name + ".stderr")).write_text(res.stderr)
                rc = res.returncode
                rc_file.write_text(str(rc) + "\n")
            deployment = read(dest / "deployment.tsv")[0]
            tuning = read(dest / "tuning.tsv")[0]
            assert (
                float(tuning["selected_alpha"]),
                float(tuning["selected_beta"]),
            ) == (alpha, beta)
            assert read(dest / "search.tsv") == read(d / name / "search.tsv") or all(
                x["alpha"] == z["alpha"]
                and x["beta"] == z["beta"]
                and x["mean"] == z["mean"]
                and x["valid"] == z["valid"]
                for x, z in zip(
                    read(dest / "search.tsv"), read(d / name / "search.tsv")
                )
            )
            hist = read(dest / "final_attempts.tsv")
            for a in hist:
                attempts.append(dict(run=name, policy=policy, **a))
            if policy == "strict":
                assert rc == int(case["exit"]), (
                    name,
                    (out / (dest.name + ".stderr")).read_text(),
                )
            else:
                assert rc == 0, (name, (out / (dest.name + ".stderr")).read_text())
            result = dict(
                run=name,
                policy=policy,
                alpha=alpha,
                beta=beta,
                exit=rc,
                original_exit=case["exit"],
                reason=hist[0]["failure_kind"],
                attempts=deployment["attempts"],
                final_prefix=hist[-1]["initial_probes"],
                probes=deployment["final_probes"],
                rhs=deployment["final_RHS"],
                matvec=deployment["final_matvec_including_cross"],
                wall=deployment["final_wall_s"],
            )
            if rc:
                assert not (dest / "predictions.tsv").exists()
            else:
                m = read(dest / "model.tsv")[0]
                g = float(m["Vu"])
                e = float(m["Ve"])
                exact = -0.5 * np.sum(np.log(g * eig + e) + energy / (g * eig + e))
                pred = read(dest / "predictions.tsv")
                assert [r["id"] for r in pred] == ids
                v = np.array([float(r["u"]) for r in pred])
                phat = np.array([float(r["yhat"]) for r in pred])
                rank = lambda v: np.argsort(-v[held], kind="stable")
                left, right = rank(v), rank(u)
                ks = [int(np.ceil(f * len(held))) for f in (0.01, 0.05, 0.10)]
                hits = [len(set(left[:k]) & set(right[:k])) for k in ks]
                # Conditional trace uncertainty has an independent dense
                # reference at the actual terminal variance and probe prefix.
                samples = int(hist[-1]["probes_used"])
                kt = K[np.ix_(ref, ref)]
                ke, ku = np.linalg.eigh(kt)
                signs = prefix_signs(
                    [ids[i] for i in ref], samples, int(case["probe_seed"])
                )
                vn = g * ke + e
                trace_samples = np.log(vn) @ ((ku.T @ signs) ** 2) - g / vn.mean() * (
                    np.sum(signs * (kt @ signs), axis=0) - np.trace(kt)
                )
                trace_error = -0.5 * (trace_samples.mean() - np.log(vn).sum())
                common_probe_lik = exact + trace_error
                result["independent_terminal_lik_se"] = (
                    0.5 * trace_samples.std(ddof=1) / np.sqrt(samples)
                )
                result["reported_minus_common_probe_lik"] = (
                    float(m["contrast_loglik"]) - common_probe_lik
                )
                if int(case["exit"]) == 0:
                    old = read(d / name / "predictions.tsv")
                    assert [r["id"] for r in old] == ids
                    result["max_du_vs_baseline"] = max(
                        abs(v - np.array([float(r["u"]) for r in old]))
                    )
                    result["max_dyhat_vs_baseline"] = max(
                        abs(phat - np.array([float(r["yhat"]) for r in old]))
                    )
                assert abs(result["reported_minus_common_probe_lik"]) < 1e-7
                result.update(
                    status=m["status"],
                    oracle_Vu=vu,
                    oracle_Ve=ve,
                    Vu=g,
                    Ve=e,
                    oracle_lik=target,
                    profile_regret=target - exact,
                    stochastic_lik_error=float(m["contrast_loglik"]) - exact,
                    max_du=max(abs(v - u)),
                    max_dyhat=max(abs(phat - yhat)),
                    hit1=hits[0],
                    hit5=hits[1],
                    hit10=hits[2],
                    k1=ks[0],
                    k5=ks[1],
                    k10=ks[2],
                )
                assert max(result["max_du"], result["max_dyhat"]) < 1e-6 and hits == ks
                assert abs(target - exact) < 1e-6 and abs(g - vu) + abs(e - ve) < 1e-6
                pairs.extend(
                    [name, policy, i, x, y, du, dy]
                    for i, x, y, du, dy in zip(ids, v, phat, v - u, phat - yhat)
                )
            rows.append(result)
    for fname, data in [("summary.tsv", rows), ("attempts.tsv", attempts)]:
        keys = list(dict.fromkeys(k for row in data for k in row))
        table(out / fname, keys, ([row.get(k, "NA") for k in keys] for row in data))
    table(
        out / "per_id.tsv", ["run", "policy", "id", "u", "yhat", "du", "dyhat"], pairs
    )


if __name__ == "__main__":
    main()
