"""Independent allele, endpoint, scoring and ancestry checks on the review inputs."""

import argparse, csv, subprocess
from pathlib import Path
import numpy as np
from v044_selection import read, table


def save(p, rs):
    keys = list(dict.fromkeys(k for r in rs for k in r))
    table(p, keys, ([r.get(k, "NA") for k in keys] for r in rs))


def run(exe, args, out):
    proc = subprocess.run(
        list(map(str, [exe, *args, "--out", out])), capture_output=True, text=True
    )
    (out.parent / (out.name + ".stderr")).write_text(proc.stderr)
    if proc.returncode:
        raise RuntimeError(proc.stderr)


def values(p):
    rows = read(p / "predictions.tsv")
    return [r["id"] for r in rows], np.array(
        [[float(r["u"]), float(r["yhat"])] for r in rows]
    )


def grm(exe, before, d):
    metrics = []
    for name, alpha, pd in [
        ("allele_orientation", 0.2, "nearPD"),
        ("allele_strict", 0.02, "strict"),
    ]:
        src = before / name
        for missing in (0, 4, 24):
            with (src / f"{missing}-as_is.snp").open() as f:
                snps = list(csv.reader(f, delimiter="\t"))
            col = snps[0]
            ids = [row[0] for row in snps[1:]]
            x = np.array([r[1:] for r in snps[1:]], int)
            mask = x < 0
            mu = np.nanmean(np.where(mask, np.nan, x), axis=0)
            z = np.where(mask, mu, x) - mu
            ref = z @ z.T / np.sum(mu * (1 - mu / 2))
            y = np.array([float(r["trait"]) for r in read(src / "Y")[:32]])
            g = ref.copy()
            ix = np.arange(15)
            g[ix, ix] += 1e-6
            k = 0.65 * g / g.diagonal().mean() + (0.35 + 1e-6) * np.eye(64)
            h = np.linalg.solve(
                k[:32, :32] + np.eye(32), np.stack((y, np.ones(32)), axis=1)
            )
            b = h[:, 0].sum() / h[:, 1].sum()
            u = k[:, :32] @ (h[:, 0] - b * h[:, 1])
            oracle = np.stack((u, u + b), axis=1)
            base = {}
            for flip in ("original", "all", "subset"):
                stem = d / f"{name}-{missing}-{flip}"
                stem.mkdir()
                columns = (
                    np.ones(x.shape[1], bool)
                    if flip == "all"
                    else np.random.default_rng(443).random(x.shape[1]) < 0.5
                )
                calls = (
                    x if flip == "original" else np.where((~mask) & columns, 2 - x, x)
                )
                table(stem / "S", col, ([key, *v] for key, v in zip(ids, calls)))
                opts = [
                    "--ped",
                    src / "P",
                    "--snp",
                    stem / "S",
                    "--omics",
                    src / "O",
                    "--grm-method",
                    "vanraden-observed",
                ]
                build = stem / "build"
                run(exe, ["build", *opts], build)
                matrows = read(build / "G.tsv")
                actual = np.array([[float(r[key]) for key in ids] for r in matrows])
                assert [r["ID"] for r in matrows] == ids
                dg = np.abs(actual - ref).max()
                assert dg < 1e-12
                for fmt in ("2bit", "f64"):
                    run(exe, ["prepare", *opts, "--snp-format", fmt], stem / fmt)
                for be, opts2 in [
                    (
                        "matrices",
                        [v for c in "AGO" for v in ("--" + c, build / (c + ".tsv"))],
                    ),
                    ("dense", ["--cache", stem / "2bit", "--cache-backend", "dense"]),
                    (
                        "operator",
                        ["--cache", stem / "2bit", "--cache-backend", "operator"],
                    ),
                    ("f64", ["--cache", stem / "f64", "--cache-backend", "operator"]),
                ]:
                    for a in (0, alpha):
                        out = stem / f"{be}-{a}"
                        run(
                            exe,
                            [
                                "fit",
                                *opts2,
                                "--pheno",
                                src / "Y",
                                "--trait",
                                "trait",
                                "--alpha",
                                a,
                                "--beta",
                                ".65",
                                "--pd-policy",
                                pd,
                                "--varcomp",
                                "fixed",
                                "--lambda",
                                1,
                            ],
                            out,
                        )
                        order, pred = values(out)
                        assert order == ids
                        model = read(out / "model.tsv")[0]
                        vc = np.array([float(model[c]) for c in ("Vu", "Ve")])
                        if flip == "original" and be == "matrices":
                            base[a] = (pred, vc)
                        du, dy = np.max(abs(pred - base[a][0]), axis=0)
                        lhs = pred[32:, 0]
                        rhs = base[a][0][32:, 0]
                        inversions = sum(
                            (lhs[i] - lhs[j]) * (rhs[i] - rhs[j]) <= 0
                            for i in range(32)
                            for j in range(i)
                            if abs(rhs[i] - rhs[j]) > 1e-8
                        )
                        err = abs(pred - oracle).max() if a == 0 else None
                        dvc = np.max(abs(vc - base[a][1]))
                        metrics.append(
                            dict(
                                case=name,
                                missing=missing,
                                flip=flip,
                                backend=be,
                                alpha=a,
                                max_G=dg,
                                max_du=du,
                                max_dy=dy,
                                max_dvar=dvc,
                                non_tied_reversals=inversions,
                                oracle=err,
                                top=ids[32 + int(np.argmax(lhs))],
                            )
                        )
                        assert max(du, dy, dvc, err or 0) < 1e-8 and not inversions, (
                            metrics[-1]
                        )
    save(d / "alleles.tsv", metrics)


def scores(exe, before, d):
    src = before / "score_targets"
    summary = []
    for name in ["base", "shifted", "aux_missing", "aux_present"]:
        col = "trait" if name in ("base", "shifted") else "target"
        out = d / ("yhat-" + name)
        run(
            exe,
            [
                "fit",
                *[v for k in "AGO" for v in ("--" + k, src / (k + ".tsv"))],
                "--pheno",
                src / (name + ".tsv"),
                "--trait",
                "trait",
                "--score-col",
                col,
                "--year",
                "2020",
                "--metric",
                "rmse",
                "--varcomp",
                "fixed",
                "--lambda",
                1,
                "--solver",
                "direct",
                "--strict-simplex",
                "--search-policy",
                "grid",
                "--score-prediction",
                "yhat",
            ],
            out,
        )
        t = read(out / "tuning.tsv")[0]
        r = read(out / "search.tsv")
        oracle = [
            v
            for v in read(src / "oracle.tsv")
            if float(v["shift"]) == (100 if name == "shifted" else 0)
        ]
        err = max(
            abs(float(i["mean"]) - float(j["yhat_RMSE"])) for i, j in zip(r, oracle)
        )
        summary.append(
            dict(
                case=name,
                alpha=t["selected_alpha"],
                beta=t["selected_beta"],
                rmse=t["selection_score"],
                max_oracle=err,
                records=t["scored_records_per_point"],
            )
        )
        assert (
            err < 1e-10
            and float(t["selected_alpha"]) == 0.25
            and float(t["selected_beta"]) == 0
        )
    save(d / "scores.tsv", summary)


def pedigree(old, exe, before, d):
    src = before / "pedigree_panel"
    rs = []
    refs = {}
    for anc in ("short", "lines"):
        for cap in (32, 128):
            for nt in (1, 2, 4):
                for rep in range(4):
                    for ver in ("old", "new") if rep % 2 == 0 else ("new", "old"):
                        out = d / f"{anc}-{cap}-{nt}-{rep}-{ver}"
                        run(
                            old if ver == "old" else exe,
                            [
                                "fit",
                                "--cache",
                                src / f"cache-{anc}",
                                "--cache-backend",
                                "operator",
                                "--cache-storage",
                                "stream",
                                "--pheno",
                                src / "Y",
                                "--trait",
                                "trait",
                                "--alpha",
                                0,
                                "--beta",
                                0,
                                "--varcomp",
                                "fixed",
                                "--lambda",
                                1,
                                "--preconditioner",
                                "nystrom",
                                "--pcg-rank",
                                192,
                                "--memory-mb",
                                cap,
                                "--threads",
                                nt,
                            ],
                            out,
                        )
                        ids, pred = values(out)
                        ref = refs.setdefault(anc, (ids, pred))
                        assert ids == ref[0]
                        diff = abs(pred - ref[1]).max()
                        assert diff < 1e-9
                        if rep:
                            u = read(out / "cache_usage.tsv")[0]
                            rt = read(out / "runtime.tsv")[0]
                            s = read(out / "pcg_summary.tsv")[0]
                            rs.append(
                                dict(
                                    ancestry=anc,
                                    cap=cap,
                                    threads=nt,
                                    rep=rep,
                                    version=ver,
                                    wall=rt["wall_seconds"],
                                    rss=rt["peak_rss_kib"],
                                    ancestor_s=u.get("pedigree_seconds"),
                                    ancestors=u.get("active_ancestors"),
                                    rhs_width=u.get("pedigree_requested_rhs"),
                                    panel=u.get("pedigree_panel"),
                                    temporary_B=u.get("pedigree_temp_bytes"),
                                    feature_B=u["feature_bytes"],
                                    verified_B=u["verified_cache_bytes"],
                                    rhs=s["rhs"],
                                    matvec=s["matvec"],
                                    probes=s["probes"],
                                    delta=diff,
                                )
                            )
    save(d / "pedigree.tsv", rs)


def main():
    p = argparse.ArgumentParser()
    [p.add_argument(k, type=Path) for k in ("old", "exe", "before", "out")]
    a = p.parse_args()
    a.out.mkdir()
    grm(a.exe, a.before, a.out)
    scores(a.exe, a.before, a.out)
    pedigree(a.old, a.exe, a.before, a.out)


if __name__ == "__main__":
    main()
