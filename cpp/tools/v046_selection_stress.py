"""Compare B calibration under affine units, farm blocks and deliberately indefinite O."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from v044_selection import read, table


def save_kernel(path, ids, matrix):
    table(path, ["ID", *ids], ([key, *row] for key, row in zip(ids, matrix)))


def independent(g, o, idx, y, method):
    base = g[np.ix_(idx, idx)] + 1e-6 * np.eye(len(idx))
    slope = (base.mean() - np.diag(base).mean()) / (o.mean() - np.diag(o).mean())
    shift = (
        np.diag(base).mean() - slope * np.diag(o).mean()
        if method == "match-moments"
        else np.diag(o).mean() - slope * np.diag(base).mean()
    )
    calibrated = slope * o + shift
    u = np.linalg.solve(base, g[:, idx].T).T
    u[idx] = np.eye(len(idx))
    h = g.copy()
    h[idx, idx] += 1e-6
    h += 0.5 * u @ (calibrated - base) @ u.T
    raw = 0.5 * h / np.diag(h).mean() + 0.5 * np.eye(len(h))
    k = raw + 1e-6 * np.eye(len(h))
    n = len(y)
    z = np.linalg.solve(k[:n, :n] + np.eye(n), np.column_stack((y, np.ones(n))))
    b = z[:, 0].sum() / z[:, 1].sum()
    return k, k[:, :n] @ (z[:, 0] - b * z[:, 1]), slope, shift


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--require-flags", action="store_true")
    args = p.parse_args()
    d = args.out
    d.mkdir()
    rng = np.random.default_rng(763)
    n = 64
    m = 16
    ids = [f"a{i:02d}" for i in range(n)]
    idx = np.sort(rng.choice(n, m, replace=False))
    measured = [ids[i] for i in idx]
    x = rng.normal(size=(64, 12))
    x -= x.mean(0)
    g = 0.24 * x @ x.T / 12 + np.eye(n)
    z = rng.normal(size=(m, 9))
    z -= z.mean(0)
    o = 0.48 * z @ z.T / 9 + 0.7 * np.eye(m)
    batch = np.eye(4)[np.arange(m) % 4]
    invalid = np.eye(m)
    invalid[0, 1] = invalid[1, 0] = 18
    y = rng.normal(size=n // 2)
    save_kernel(d / "A", ids, np.eye(n))
    save_kernel(d / "G", ids, g)
    table(d / "Y", ["ID", "y"], zip(ids, [*y, *["NA"] * (n // 2)]))
    stats = []
    for meth in ("legacy-bb000", "match-moments"):
        baseline = None
        for name, O in [
            ("raw", o),
            ("scaled", 1.2 * o),
            ("shifted", o + 0.375),
            ("both", 1.2 * o + 0.375),
            ("farm", o + 0.8 * (batch @ batch.T)),
            ("negative", np.ones((m, m)) - 0.25 * np.eye(m)),
            ("indefinite", invalid),
        ]:
            save_kernel(d / name, measured, O)
            k, u, s, t = independent(g, O, idx, y, meth)
            for policy in (
                ["strict", "nearPD"]
                if name in ("negative", "indefinite")
                else ["strict"]
            ):
                dest = d / f"{meth}-{name}-{policy}"
                cmd = [
                    str(a)
                    for a in [
                        args.exe,
                        "fit",
                        "--A",
                        d / "A",
                        "--G",
                        d / "G",
                        "--O",
                        d / name,
                        "--pheno",
                        d / "Y",
                        "--trait",
                        "y",
                        "--alpha",
                        0.5,
                        "--beta",
                        0.5,
                        "--lambda",
                        1,
                        "--varcomp",
                        "fixed",
                        "--solver",
                        "direct",
                        "--pd-policy",
                        policy,
                        "--b-calibration",
                        meth,
                        "--write-k",
                        "--out",
                        dest,
                    ]
                ]
                (d / (dest.name + ".command.json")).write_text(json.dumps(cmd) + "\n")
                proc = subprocess.run(cmd, capture_output=True, text=True)
                (d / (dest.name + ".stderr")).write_text(proc.stderr)
                (d / (dest.name + ".stdout")).write_text(proc.stdout)
                (d / (dest.name + ".exit")).write_text(str(proc.returncode) + "\n")
                if proc.returncode:
                    assert (
                        name in ("negative", "indefinite")
                        and policy == "strict"
                        and "indefinite" in proc.stderr
                    ), proc.stderr
                    stats.append(
                        [meth, name, policy, proc.returncode, s, t, *["NA"] * 9]
                    )
                    continue
                model = read(dest / "b_calibration.tsv")[0]
                pd = read(dest / "pd.tsv")
                assert np.isclose(s, float(model["slope"])) and np.isclose(
                    t, float(model["shift_all_entries"])
                )
                rel = max(float(row["relative_normF"]) for row in pd)
                if args.require_flags:
                    assert int(model["negative_slope"]) == int(s < 0)
                    assert int(model["projection_ge_5pct"]) == int(rel >= 0.05)
                actual = np.loadtxt(
                    dest / "K.tsv", delimiter="\t", skiprows=1, usecols=range(1, n + 1)
                )
                pred = read(dest / "predictions.tsv")
                assert [row["id"] for row in pred] == ids
                uv = np.array([float(row["u"]) for row in pred])
                if name == "raw":
                    baseline = (actual, uv)
                dk = float(np.max(abs(actual - baseline[0])))
                du = float(np.max(abs(uv - baseline[1])))
                ref_k = float(np.max(abs(actual - k)))
                ref_u = float(np.max(abs(uv - u)))
                if not rel:
                    assert ref_k < 1e-10 and ref_u < 1e-9, (meth, name, ref_k, ref_u)
                if meth == "match-moments":
                    assert (
                        abs(float(model["after_all_mean"]) - float(model["g_all_mean"]))
                        < 2e-14
                    )
                    assert (
                        abs(
                            float(model["after_diag_mean"])
                            - float(model["g_diag_mean"])
                        )
                        < 2e-14
                    )
                    if name in ("scaled", "shifted", "both"):
                        assert max(dk, du) < 1e-11
                    if name == "indefinite" and policy == "nearPD":
                        assert rel >= 0.05
                stats.append(
                    [
                        meth,
                        name,
                        policy,
                        0,
                        s,
                        t,
                        rel,
                        int(s < 0),
                        int(rel >= 0.05),
                        dk,
                        du,
                        ref_k,
                        ref_u,
                        model["after_all_mean"],
                        model["after_diag_mean"],
                    ]
                )
    table(
        d / "summary.tsv",
        [
            "method",
            "case",
            "pd_policy",
            "exit",
            "s",
            "shift",
            "max_relative_PD",
            "negative_slope",
            "projection_ge_5pct",
            "dK_from_raw",
            "du_from_raw",
            "dK_from_unprojected_oracle",
            "du_from_unprojected_oracle",
            "achieved_all",
            "achieved_diag",
        ],
        stats,
    )


if __name__ == "__main__":
    main()
