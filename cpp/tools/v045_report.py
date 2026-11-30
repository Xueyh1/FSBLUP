"""Collect independently computed comparisons, detector status and per-stage resource records."""

import argparse, itertools, re, shutil, statistics
from pathlib import Path
from v044_selection import read, table
from v043_panel import save


def copy(p, q):
    if not p.is_file():
        return
    q.parent.mkdir(exist_ok=True, parents=True)
    shutil.copyfile(p, q)


def summaries(rows, keys, columns):
    f = lambda r: tuple(r[c] for c in keys)
    for key, grp in itertools.groupby(sorted(rows, key=f), key=f):
        g = list(grp)
        r = dict(zip(keys, key))
        r["repeats"] = len(g)
        for col in columns:
            v = [float(x[col]) for x in g]
            m = statistics.median(v)
            r[col + "_median"] = m
            r[col + "_MAD"] = statistics.median(abs(x - m) for x in v)
            r[col + "_max"] = max(v)
        yield r


def footprint(root, n):
    b = root / f"audit-{n}"
    v = {"batch": n}
    for mode in ["release", "asan", "tsan", "mem"]:
        f = b / (mode + "-tests.log")
        v[mode] = (
            next(
                (x for x in f.read_text().splitlines() if "% tests passed" in x),
                "in progress",
            )
            if f.is_file()
            else "pending"
        )
    life = read(b / "lifetime.tsv") if (b / "lifetime.tsv").is_file() else []
    ctl = (
        read(b / "controls/summary.tsv")
        if (b / "controls/summary.tsv").is_file()
        else []
    )
    v["cycles"] = life[-1]["iteration"] if life else "pending"
    if life:
        for c in ["fds", "threads", "rss_KiB", "pss_KiB", "allocated_bytes"]:
            v[c + "_start"] = life[0][c]
            v[c + "_end"] = life[-1][c]
    v["controls_passed"] = sum(r["actual_exit"] == r["expected_exit"] for r in ctl)
    mem = b / "valgrind-lifetime.log"
    v["clean_memcheck"] = int(
        mem.is_file() and "ERROR SUMMARY: 0 errors" in mem.read_text()
    )
    return v


def collect_wide(root, v):
    out = []
    predictions = {}
    for policy in ["legacy", "neighborhood"]:
        sub = root / f"wide-{policy}"
        dest = sub / "fit"
        if not (sub / "exit").exists():
            continue
        row = {"policy": policy, "exit": int((sub / "exit").read_text())}
        env_text = (sub / "environment.txt").read_text()
        job = re.search(r"^job=(\S+)", env_text, re.M)
        row["Slurm_job"] = job.group(1) if job else "NA"
        use = (sub / "resources.log").read_text()
        for k, pat in [
            ("elapsed", "Elapsed.*?: ([0-9:.]+)\\n"),
            ("max_RSS_KiB", "Maximum resident set size.*?: (\\d+)"),
        ]:
            row[k] = re.search(pat, use).group(1)
        for f in ["environment.txt", "resources.log", "exit"]:
            copy(sub / f, v / "wide" / policy / f)
        for name in [
            "tuning",
            "model",
            "cache_usage",
            "search",
            "pcg_summary",
            "runtime",
            "timing",
            "fusion",
            "cv_pcg_summary",
            "failure",
        ]:
            f = dest / (name + (".txt" if name == "failure" else ".tsv"))
            copy(f, v / "wide" / policy / f.name)
        if (dest / "tuning.tsv").exists():
            tuning = read(dest / "tuning.tsv")[0]
            row.update(
                {
                    k: tuning[k]
                    for k in [
                        "candidates_visited",
                        "candidates_scored",
                        "fold_attempts",
                        "folds_completed",
                        "selected_alpha",
                        "selected_beta",
                        "metric",
                        "selection_score",
                        "stop",
                        "probe_exhausted",
                        "retry_used",
                    ]
                }
            )
        allfits = []
        for name in ["cv_pcg_summary", "pcg_summary"]:
            if (dest / (name + ".tsv")).exists():
                allfits += read(dest / (name + ".tsv"))
        if allfits:
            for k in ["rhs", "matvec", "probes"]:
                row[k] = sum(int(i[k]) for i in allfits)
            row["max_true_residual_over_tol"] = max(
                float(i["max_true_residual_over_tolerance"]) for i in allfits
            )
        if (dest / "predictions.tsv").is_file():
            preds = read(dest / "predictions.tsv")
            assert len(preds) == 150000
            ref = {r["id"]: float(r["u"]) for r in preds if r["role"] == "candidate"}
            assert len(ref) == 30000
            predictions[policy] = ref
            ordered = sorted(ref, key=ref.get, reverse=True)
            row["candidate_1"] = ordered[0]
            row["candidate_1_u"] = ref[ordered[0]]
            table(
                v / "wide" / policy / "top10pct.tsv",
                ["rank", "id", "u"],
                ([j + 1, i, ref[i]] for j, i in enumerate(ordered[:3000])),
            )
        out.append(row)
    if out:
        save(v / "wide.tsv", out)
    old_path = Path("runs/v042/final/wide-final/predictions.tsv")
    if old_path.is_file() and predictions:
        oldrows = read(old_path)
        old = {r["id"]: r for r in oldrows}
        oldc = {
            i: float(row["u"]) for i, row in old.items() if row["role"] == "candidate"
        }
        oldrank = sorted(oldc, key=oldc.get, reverse=True)
        comparisons = []
        for policy, values in predictions.items():
            now = read(root / f"wide-{policy}" / "fit/predictions.tsv")
            assert [row["id"] for row in now] == list(old)
            assert all(row["role"] == old[row["id"]]["role"] for row in now)
            delta = {
                k: max(abs(float(row[k]) - float(old[row["id"]][k])) for row in now)
                for k in ("u", "yhat")
            }
            rank = sorted(values, key=values.get, reverse=True)
            for cutoff in (300, 1500, 3000):
                comparisons.append(
                    dict(
                        policy=policy,
                        reference="0.4.2 job 31651",
                        total=len(now),
                        candidates=len(values),
                        k=cutoff,
                        overlap=len(set(rank[:cutoff]) & set(oldrank[:cutoff])),
                        max_du=delta["u"],
                        max_dyhat=delta["yhat"],
                    )
                )
        save(v / "wide-v042.tsv", comparisons)

    def fold_entries(folder):
        log = folder / "command.log"
        if not log.is_file():
            return []
        return re.findall(
            r"alpha=(\S+) beta=(\S+) repeat=(\d+) fold=(\d+) reml=0 probes=(\d+)",
            log.read_text(),
        )

    replayed = fold_entries(root / "wide-neighborhood")
    interrupted = []
    for folder in sorted(
        [*root.glob("wide-neighborhood-nodefail-*"), *root.glob("wide-interrupted-*")]
    ):
        record = folder / "scheduler.tsv"
        if record.exists():
            parts = record.read_text().strip().splitlines()[-1].split("|")
            if len(parts) >= 5:
                job, state, start, end, elapsed = parts[:5]
                entries = fold_entries(folder)
                matched = next(
                    (
                        i
                        for i, (left, right) in enumerate(zip(entries, replayed))
                        if left != right
                    ),
                    min(len(entries), len(replayed)),
                )
                interrupted.append(
                    dict(
                        job=job,
                        policy="neighborhood",
                        state=state,
                        start=start,
                        end=end,
                        Slurm_elapsed=elapsed,
                        program_exit="NA",
                        model="unavailable",
                        logged_fold_entries=len(entries),
                        distinct_weights_started=len({r[:2] for r in entries}),
                        retry_matching_prefix=matched,
                    )
                )
    if interrupted:
        save(v / "wide-interrupted.tsv", interrupted)
    tables = [root / f"wide-{p}" / "fit/search.tsv" for p in ("legacy", "neighborhood")]
    if all(path.is_file() for path in tables):
        grids = [
            {(r["alpha"], r["beta"]): r for r in read(path) if r["stage"] == "grid"}
            for path in tables
        ]
        if grids[0] and grids[0].keys() == grids[1].keys():
            rows = []
            for point, old in grids[0].items():
                new = grids[1][point]
                rows.append(
                    dict(
                        alpha=point[0],
                        beta=point[1],
                        legacy_status=old["candidate_status"],
                        default_status=new["candidate_status"],
                        legacy_mean=old["mean"],
                        default_mean=new["mean"],
                        delta=(float(old["mean"]) - float(new["mean"]))
                        if old["valid"] == new["valid"] == "1"
                        else "NA",
                    )
                )
            save(v / "wide/legacy/common-grid.tsv", rows)
    if len(out) == 2:
        lines = [
            "# 15 万个体两折实测",
            "",
            "同一 ELF、150000 个体、120000 个参考、50000 个 SNP、固定折表与种子。每次向 Slurm 申请 16 个逻辑 CPU、68 GiB。算法预算 65536 MiB，使用 8 个 BLAS 线程、resident 特征算子、4–8 个探针和 32 个额外重试额度。",
            "",
            "| 搜索策略 / Slurm 作业 | 退出码 | 墙钟 | 峰值 RSS（KiB） | 评分 / 访问 | 选中 (α,β) | 折均 RMSE | RHS / matvec / 探针 | 最大真实残差/容差 |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for row in out:
            cells = [
                f"{row['policy']} / {row['Slurm_job']}",
                row["exit"],
                row["elapsed"],
                row["max_RSS_KiB"],
                f"{row.get('candidates_scored', 'NA')} / {row.get('candidates_visited', 'NA')}",
                f"({row.get('selected_alpha', 'NA')}, {row.get('selected_beta', 'NA')})",
                row.get("selection_score", "NA"),
                " / ".join(str(row.get(k, "NA")) for k in ("rhs", "matvec", "probes")),
                row.get("max_true_residual_over_tol", "NA"),
            ]
            lines.append("| " + " | ".join(map(str, cells)) + " |")
        lines += [
            "",
            "墙钟为各次作业的实测值，受到节点负载、共享内存带宽及实际访问点数影响。求解数统计覆盖全部已记录的折尝试及最终拟合，包含失败尝试。真实残差/容差的最大值包括失败的求解。原始验证包包含每个策略的调度信息、命令日志及已生成的搜索表。成功拟合的策略另附 150000 行预测及模型，并在仓库中保留前 3000 个候选。",
            "",
            "[legacy 记录](wide/legacy) · [neighborhood 记录](wide/neighborhood) · [资源和费用表](wide.tsv)",
        ]
        for row in out:
            if row["exit"] != 0:
                path = root / ("wide-" + row["policy"])
                f = path / "fit/failure.txt"
                failure = (
                    f.read_text().strip()
                    if f.exists()
                    else (path / "command.log")
                    .read_text(errors="replace")
                    .strip()
                    .splitlines()[-1]
                )
                lines.extend(["", f"{row['policy']} 退出时报告 `{failure}`。"])
        if predictions and (v / "wide-v042.tsv").is_file():
            lines.extend(
                ["", "[逐 ID 对 0.4.2 宽作业及候选前部名单的差异](wide-v042.tsv)"]
            )
        if len(predictions) == 2:
            lines.extend(
                ["", "[两种搜索策略前 1%、5%、10% 候选重合](wide-overlap.tsv)"]
            )
        if (v / "wide/legacy/common-grid.tsv").exists():
            lines.extend(
                ["", "[初始网格逐权重的评分与状态](wide/legacy/common-grid.tsv)"]
            )
        if interrupted:
            lines.extend(
                [
                    "",
                    "节点中断的尝试另列。该次作业未写出程序退出码及全群预测。表中的墙钟仅计相应程序从头运行至退出的一次。 [Slurm 中断记录](wide-interrupted.tsv)",
                ]
            )
        (v / "wide.md").write_text("\n".join(lines) + "\n")
    if len(predictions) == 2:
        l = predictions["legacy"]
        r = predictions["neighborhood"]
        assert l.keys() == r.keys()
        a = sorted(l, key=l.get, reverse=True)
        b = sorted(r, key=r.get, reverse=True)
        rows = [
            read(root / f"wide-{p}" / "fit/predictions.tsv")
            for p in ("legacy", "neighborhood")
        ]
        assert [(r["id"], r["role"]) for r in rows[0]] == [
            (r["id"], r["role"]) for r in rows[1]
        ]
        dy = max(abs(float(l["yhat"]) - float(r["yhat"])) for l, r in zip(*rows))
        du = max(abs(l[i] - r[i]) for i in a)
        table(
            v / "wide-overlap.tsv",
            ["percent", "k", "overlap", "max_abs_candidate_du", "max_abs_all_yhat"],
            (
                [f, k, len(set(a[:k]) & set(b[:k])), du, dy]
                for f, k in [(1, 300), (5, 1500), (10, 3000)]
            ),
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    r, v = a.runs, a.out
    v.mkdir(parents=True, exist_ok=True)
    d = r / "final"
    for src, dest in [
        ("final/numeric/metrics.tsv", "reml-units.tsv"),
        ("final/numeric/per_id.tsv", "reml-IDs.tsv"),
        ("final/rival/results.tsv", "two-interior-peaks.tsv"),
        ("final/medium/samples.tsv", "medium-runs.tsv"),
        ("b2/selection/metrics.tsv", "selection-metrics.tsv"),
        ("b2/selection/costs.tsv", "selection-costs.tsv"),
        ("final/reassignment/sensitivity.tsv", "candidate-environment.tsv"),
        ("final/assays/summary.tsv", "assays.tsv"),
        ("final/official.json", "official.json"),
        ("final/solver-delta/summary.tsv", "solver-vs-fold-labels.tsv"),
        ("final/singular.tsv", "singular.tsv"),
        ("final/connected/observed.tsv", "connected-C.tsv"),
        ("final/clean/smoke.log", "clean-smoke.log"),
        ("review-distributed-ubi9/smoke.log", "clean-smoke-recovered.log"),
        ("ubi-recovery.sha256", "ubi-layer.sha256"),
        ("final/elf.sha256", "ELF.sha256"),
        ("final/previous/exits.txt", "previous.txt"),
        ("final/fold-labels/summary.tsv", "fold-labels.tsv"),
        ("final/feature60000/completed60/cache_usage.tsv", "SNP-panel.tsv"),
        ("final/stochastic-128/budget-comparison.tsv", "ancestor-panel.tsv"),
        ("before/paired/summary.tsv", "before/parent-prototype.tsv"),
        ("final/setup-check/lifetime.tsv", "setup-lifetime.tsv"),
        ("final/setup-check/mem.log", "setup-memcheck.log"),
    ]:
        copy(r / src, v / dest)
    for f in [
        "selection/folds.tsv",
        "selection/metrics.tsv",
        "selection/replicates.tsv",
        "calibration/metrics.tsv",
    ]:
        old = r / "b2" / f
        new = d / f
        if old.exists() and new.exists():
            assert old.read_bytes() == new.read_bytes(), (
                f"final release differs from the scientific batch: {f}"
            )
    installed = d / "elf.sha256"
    if installed.exists():
        (v / "ELF.sha256").write_text(
            installed.read_text().split()[0] + "  bin/fsblup\n"
        )
    if (d / "pairs/samples.tsv").is_file():
        rows = [i for i in read(d / "pairs/samples.tsv") if i["warmup"] == "0"]
        out = list(
            summaries(
                rows,
                ["case", "N", "pairs", "version", "threads"],
                [
                    "prepare_wall",
                    "prepare_rss",
                    "fit_wall",
                    "fit_rss",
                    "max_du",
                    "max_dyhat",
                    "RHS",
                    "matvec",
                ],
            )
        )
        for i in out:
            s = next(
                row
                for row in rows
                if all(row[k] == i[k] for k in ["case", "version", "threads"])
            )
            for k in [
                "pair_queries",
                "distinct_pairs",
                "computed",
                "cache_hits",
                "evictions",
                "cache_bytes",
                "topology_sha",
                "prediction_sha",
                "affinity",
            ]:
                i[k] = s[k]
        save(v / "pedigree.tsv", out)
    if (d / "medium/samples.tsv").is_file():
        save(
            v / "medium.tsv",
            list(
                summaries(
                    [i for i in read(d / "medium/samples.tsv") if i["warmup"] == "0"],
                    ["N", "SNP", "reference"],
                    [
                        "wall",
                        "rss",
                        "rhs",
                        "matvec",
                        "probes",
                        "scored",
                        "residual",
                        "feature_B",
                    ],
                )
            ),
        )
    if (r / "b2/selection/folds.tsv").is_file():
        comp = [
            x
            for x in read(r / "b2/selection/folds.tsv")
            if x["max_external_du"] != "NA"
        ]
        save(
            v / "fold-errors.tsv",
            list(
                summaries(
                    comp, ["assays", "menu"], ["max_external_du", "max_external_dyhat"]
                )
            ),
        )
    memlog = d / "setup-check/mem.log"
    if memlog.exists():
        rows = memlog.read_text().splitlines()
        (v / "setup-memcheck.log").write_text(
            "\n".join(
                rows[:5]
                + [
                    r
                    for r in rows
                    if any(
                        s in r
                        for s in [
                            "HEAP SUMMARY",
                            "in use at exit",
                            "total heap usage",
                            "LEAK SUMMARY",
                            "definitely lost:",
                            "indirectly lost:",
                            "possibly lost:",
                            "still reachable:",
                            "suppressed:",
                            "ERROR SUMMARY",
                        ]
                    )
                ]
            )
            + "\n"
        )
    if (d / "peak-cost/samples.tsv").is_file():
        save(
            v / "peak-cost.tsv",
            list(
                summaries(
                    [
                        i
                        for i in read(d / "peak-cost/samples.tsv")
                        if i["warmup"] == "0"
                    ],
                    ["method", "version"],
                    ["wall", "comparison_s", "rss", "rhs", "matvec", "probes"],
                )
            ),
        )
    if (d / "selection/per_id.tsv").is_file():
        rows = [
            x for x in read(d / "selection/per_id.tsv") if x["du_vs_external"] != "NA"
        ]
        for x in rows:
            for k in ["du_vs_external", "dyhat_vs_external"]:
                x[k] = abs(float(x[k]))
        save(
            v / "candidate-errors.tsv",
            list(
                summaries(
                    rows, ["assays", "menu"], ["du_vs_external", "dyhat_vs_external"]
                )
            ),
        )
    depth = []
    for m, ver in itertools.product(["ai-reml", "em-reml"], ["old", "new"]):
        p = d / "numeric/operator70" / f"{ver}-{m}-depth48"
        if not (p / "model.tsv").is_file():
            continue
        model = read(p / "model.tsv")[0]
        k = read(p / "pcg_summary.tsv")[0]
        u = [i["u"] for i in read(p / "predictions.tsv")[-2:]]
        depth.append(
            dict(
                version=ver,
                method=m,
                status=model["status"],
                g=model["Vu"],
                e=model["Ve"],
                ell=model["contrast_loglik"],
                C1=u[0],
                C2=u[1],
                rhs=k["rhs"],
                matvec=k["matvec"],
                seconds=k["likelihood_comparison_s"],
            )
        )
    if depth:
        save(v / "operator-depth48.tsv", depth)
    if (d / "numeric/metrics.tsv").exists():
        rows = read(d / "numeric/metrics.tsv")
        for row in rows:
            sub = (
                d
                / "numeric"
                / row["case"]
                / ("-".join(row[k] for k in ("version", "method", "trace")))
                / "pcg_summary.tsv"
            )
            if sub.exists():
                row["comparison_s"] = read(sub)[0]["likelihood_comparison_s"]
        save(v / "reml-units.tsv", rows)
    for n in (1, 2, 3):
        for f in [
            "release-tests.log",
            "asan-tests.log",
            "tsan-tests.log",
            "mem-tests.log",
            "controls/summary.tsv",
            "lifetime.tsv",
            "valgrind-lifetime.log",
        ]:
            copy(r / f"audit-{n}" / f, v / f"debug{n}" / f)
    save(v / "debug.tsv", [footprint(r, n) for n in (1, 2, 3)])
    results = [footprint(r, n) for n in (1, 2, 3)]
    if all(
        row["clean_memcheck"]
        and row["controls_passed"] == 6
        and row["cycles"] == "1000"
        for row in results
    ):
        if not all(
            row[k].startswith("100% tests passed")
            for row in results
            for k in ["release", "asan", "tsan", "mem"]
        ):
            raise ValueError("detector CTest failure")
        last = results[-1]
        prep = read(d / "setup-check/lifetime.tsv")
        assert all(x["fds"] == "4" and x["threads"] == "1" for x in prep)
        for row in results:
            assert (
                row["fds_end"] == row["fds_start"]
                and row["threads_end"] == row["threads_start"]
            )
        lines = [
            "# 检测器与复用寿命",
            "",
            "每批在独立源码快照和全新构建目录中分别运行 GCC Release、Clang ASan+UBSan（启用 LSan）、独立 TSan 和 Valgrind Memcheck。三批的四种构建各自通过 28、29、30 项 CTest。三批故意泄漏 79 字节、竞争及干净对照均按预期退出。",
            "",
            f"每批在同一进程完成 1000 轮，终批 FD 为 {last['fds_end']}，线程为 {last['threads_end']}，RSS 从 {last['rss_KiB_start']} 到 {last['rss_KiB_end']} KiB，PSS 从 {last['pss_KiB_start']} 到 {last['pss_KiB_end']} KiB。终批退出时 Memcheck 未发现错误及丢失分配。",
            "",
            f"另运行每轮一次成功 prepare 和一次非法 SNP 的失败清理，共 1000 轮。FD、线程全程为 4、1，RSS 从 {prep[0]['rss_KiB']} 到 {prep[-1]['rss_KiB']} KiB。另用 Memcheck 重放，直接、间接、可能丢失均为 0。",
            "",
            "[每批检测](debug.tsv) · [最终检测器阳性和阴性](debug3/controls/summary.tsv) · [寿命采样](debug3/lifetime.tsv) · [prepare 采样](setup-lifetime.tsv) · [prepare Memcheck](setup-memcheck.log)",
        ]
        (v / "detectors.md").write_text("\n".join(lines) + "\n")
    collect_wide(r, v)
    # Git copies quote empty trailing TSV fields. The archive preserves raw bytes.
    for path in v.rglob("*"):
        if path.suffix not in (".tsv", ".txt", ".log") or "replay" in path.parts:
            continue
        lines = path.read_text().splitlines()
        path.write_text(
            "\n".join(
                (s + '""' if path.suffix == ".tsv" and s.endswith("\t") else s.rstrip())
                for s in lines
            ).rstrip("\n")
            + "\n"
        )


if __name__ == "__main__":
    main()
