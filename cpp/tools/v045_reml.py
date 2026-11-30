"""Independent orthonormal-contrast and per-ID GLS checks under changes of units."""

import argparse, subprocess
from pathlib import Path
import numpy as np
from v044_selection import read, table


def main():
    p = argparse.ArgumentParser()
    for k in ("old", "exe", "before", "out"):
        p.add_argument(k, type=Path)
    args = p.parse_args()
    args.out.mkdir()
    d = args.before / "hidden"
    rs = read(d / "K.tsv")
    ids = list(rs[0])[1:]
    n = len(ids) - 2
    base = np.array([[float(r[i]) for i in ids] for r in rs]) + 1e-6 * np.eye(len(ids))
    y = np.array([float(r["Y"]) for r in read(d / "Y.tsv")[:n]])
    peak = max(read(d / "independent.tsv"), key=lambda r: float(r["loglik"]))
    metrics = []
    details = []
    for case, sk, sy, nuisance in [
        ("base", 1, 1, 0),
        ("units", 1000, 0.001, 0),
        ("operator70", 1, 1, 58),
    ]:
        src = args.out / case
        src.mkdir()
        tn = n + nuisance
        names = ids[:n] + [f"N{j}" for j in range(nuisance)] + ids[n:]
        cov = np.eye(len(names))
        keep = list(range(n)) + [tn, tn + 1]
        cov[np.ix_(keep, keep)] = base * sk
        raw = cov - 1e-6 * np.eye(len(names))
        table(src / "K", ["id", *names], ([i, *row] for i, row in zip(names, raw)))
        yy = np.r_[sy * y, np.linspace(-0.1, 0.1, nuisance)]
        cov_names = [f"x{j}" for j in range(nuisance)]
        X = np.column_stack((np.ones(len(names)), np.zeros((len(names), nuisance))))
        if nuisance:
            X[n:tn, 1:] = np.eye(nuisance)
        table(
            src / "Y",
            ["id", "y", *cov_names],
            ([i, v, *x[1:]] for i, v, x in zip(names, [*yy, "NA", "NA"], X)),
        )
        g = float(peak["Vu"]) * sy**2 / sk
        e = float(peak["Ve"]) * sy**2
        ell = float(peak["loglik"]) - (n - 1) * np.log(sy)
        h = np.linalg.solve(
            g * cov[:tn, :tn] + e * np.eye(tn), np.column_stack((yy, X[:tn]))
        )
        b = np.linalg.solve(X[:tn].T @ h[:, 1:], X[:tn].T @ h[:, 0])
        u = g * cov[:, :tn] @ (h[:, 0] - h[:, 1:] @ b)
        phat = X @ b + u
        for version, exe in [("old", args.old), ("new", args.exe)]:
            for method, trace in [
                ("ai-reml", "hutchinson"),
                ("em-reml", "hutchinson"),
                ("ai-reml", "exact"),
                ("em-reml", "exact"),
                ("profile-reml", "direct"),
            ]:
                dest = src / f"{version}-{method}-{trace}"
                cmd = [
                    exe,
                    "fit",
                    *[v for k in "AGO" for v in ("--" + k, src / "K")],
                    "--pheno",
                    src / "Y",
                    "--id",
                    "id",
                    "--trait",
                    "y",
                    "--alpha",
                    0,
                    "--beta",
                    0,
                    "--pd-policy",
                    "strict",
                    "--varcomp",
                    method,
                    *(
                        ["--solver", "direct"]
                        if trace == "direct"
                        else ["--trace", trace]
                    ),
                    *(["--covar", ",".join(cov_names)] if nuisance else []),
                    "--out",
                    dest,
                ]
                q = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
                (src / (dest.name + ".stderr")).write_text(q.stderr)
                pcg = (
                    read(dest / "pcg_summary.tsv")[0]
                    if (dest / "pcg_summary.tsv").exists()
                    else {}
                )
                if q.returncode:
                    stats = [q.stderr.splitlines()[-1], *["NA"] * 7]
                else:
                    m = read(dest / "model.tsv")[0]
                    pred = read(dest / "predictions.tsv")
                    assert [r["id"] for r in pred] == names
                    du = np.array([float(r["u"]) for r in pred]) - u
                    dy = np.array([float(r["yhat"]) for r in pred]) - phat
                    stats = [
                        m["status"],
                        float(m["Vu"]) - g,
                        float(m["Ve"]) - e,
                        float(m["contrast_loglik"]) - ell,
                        max(abs(du)),
                        max(abs(dy)),
                        pred[-2]["u"],
                        pred[-1]["u"],
                    ]
                    if version == "new" and trace != "direct" and not nuisance:
                        assert abs(stats[3]) < 1e-6 and max(abs(du)) < 1e-5 * sy
                    details.extend(
                        (
                            [case, version, method, trace, i, ref, a, b]
                            for i, ref, a, b in zip(names, u, du, dy)
                        )
                    )
                rt = (
                    read(dest / "runtime.tsv")[0]
                    if (dest / "runtime.tsv").exists()
                    else {}
                )
                metrics.append(
                    [
                        case,
                        version,
                        method,
                        trace,
                        q.returncode,
                        *stats,
                        *[
                            pcg.get(k, "NA")
                            for k in (
                                "rhs",
                                "matvec",
                                "probes",
                                "operator_s",
                                "likelihood_comparison_s",
                            )
                        ],
                        rt.get("wall_seconds", "NA"),
                        rt.get("peak_rss_kib", "NA"),
                    ]
                )
    table(
        args.out / "metrics.tsv",
        [
            "case",
            "version",
            "method",
            "trace",
            "exit",
            "status",
            "dVu",
            "dVe",
            "dell",
            "max_du",
            "max_dyhat",
            "C1",
            "C2",
            "RHS",
            "matvec",
            "probes",
            "operator_s",
            "comparison_s",
            "wall_s",
            "rss_kib",
        ],
        metrics,
    )
    table(
        args.out / "per_id.tsv",
        ["case", "version", "method", "trace", "id", "GLS_oracle_u", "du", "dyhat"],
        details,
    )


if __name__ == "__main__":
    main()
