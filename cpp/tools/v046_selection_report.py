"""Summarize the deployment trials from this invocation and verify pure-kernel GLS."""

import argparse
from pathlib import Path
import shutil

import numpy as np
from v044_selection import table, read


def check_gls(root):
    checks = []
    for directory in sorted(root.glob("*-64-19")):
        for case in sorted(directory.glob("*-*")):
            if not case.is_dir():
                continue
            for out in sorted(case.iterdir()):
                if (
                    not out.is_dir()
                    or out.name.endswith("-cv")
                    or not (out / "predictions.tsv").exists()
                ):
                    continue
                if not out.name.endswith(("A-only", "G-only")):
                    continue
                cohort, model = out.name.split("-", 1)
                matrix = case / "g4" / ("A.tsv" if model == "A-only" else "build/G.tsv")
                with matrix.open() as f:
                    ids = f.readline().strip().split("\t")[1:]
                index = {name: i for i, name in enumerate(ids)}
                k = np.loadtxt(
                    matrix, delimiter="\t", skiprows=1, usecols=range(1, len(ids) + 1)
                )
                k[np.diag_indices(len(ids))] += 1.0e-6
                ph = read(case / (cohort + "-g4-Y.tsv"))
                y = np.array([float(r["y"]) for r in ph if r["y"] != "NA"])
                train = np.array([index[r["ID"]] for r in ph if r["y"] != "NA"])
                allrows = np.array([index[r["ID"]] for r in ph])
                m = read(out / "model.tsv")[0]
                h = np.linalg.solve(
                    k[np.ix_(train, train)] + float(m["lambda"]) * np.eye(len(y)),
                    np.column_stack((y, np.ones(len(y)))),
                )
                b = h[:, 0].sum() / h[:, 1].sum()
                u = k[np.ix_(allrows, train)] @ (h[:, 0] - b * h[:, 1])
                pred = read(out / "predictions.tsv")
                assert [r["id"] for r in pred] == [r["ID"] for r in ph]
                du = np.max(abs(np.array([float(r["u"]) for r in pred]) - u))
                dy = np.max(abs(np.array([float(r["yhat"]) for r in pred]) - u - b))
                assert max(du, dy) < 5e-8, (out, du, dy)
                checks.append(
                    [
                        directory.name,
                        case.name,
                        cohort,
                        model,
                        len(y),
                        len(pred) - len(y),
                        m["lambda"],
                        du,
                        dy,
                    ]
                )
    return checks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("stress", type=Path)
    p.add_argument("dest", type=Path)
    a = p.parse_args()
    v = a.dest
    v.mkdir(parents=True, exist_ok=True)
    trials = read(a.root / "trials.tsv")
    rep = read(a.root / "summary.tsv")
    stress = read(a.stress / "summary.tsv")
    assert {(r["setting"], r["n_per_gen"], r["seed"]) for r in trials} == {
        (s, n, z)
        for s in ("genetic", "environment")
        for n in ("64", "104")
        for z in ("19", "42", "71")
    }
    assert set(r["seeds"] for r in rep) == {"3"}
    queried = sum(1 for p in a.root.rglob("*.exit"))
    assert all(p.read_text().strip() == "0" for p in a.root.rglob("*.exit"))
    failed = [r for r in stress if r["exit"] != "0"]
    assert len(failed) == 2 and all(
        r["case"] == "indefinite" and r["pd_policy"] == "strict" for r in failed
    )
    mandatory = (
        "negative_slope",
        "projection_ge_5pct",
        "gss_relative_normF",
        "k_relative_normF",
    )
    assert all(
        c in read(a.stress / "match-moments-negative-strict/b_calibration.tsv")[0]
        for c in mandatory
    )
    checks = check_gls(a.root)
    table(
        v / "selection-gls.tsv",
        [
            "setting",
            "split",
            "cohort",
            "model",
            "reference",
            "candidate",
            "lambda",
            "du",
            "dyhat",
        ],
        checks,
    )
    for i, o in [
        (a.root / "trials.tsv", "selection-trials.tsv"),
        (a.root / "metrics.tsv", "selection-metrics.tsv"),
        (a.root / "summary.tsv", "selection-intervals.tsv"),
        (a.stress / "summary.tsv", "selection-calibration.tsv"),
    ]:
        shutil.copyfile(i, v / o)
    lines = [
        "# 0.4.6 跨代与跨场验证",
        "",
        f"本次使用 SHA-256 为 `{(a.root / 'executable.sha256').read_text().strip()}` 的 FSBLUP 新构建。Slurm 实验重新生成输入和预测。{len(trials)} 组“设定、覆盖、分割、模型、种子”组合共访问 {15 * len(trials)} 个内层配置，其中 {sum(int(r['fully_scored']) for r in trials)} 个完成评分。部署实验逐条保留了 {queried} 个 build/fit 命令、原始输出和退出码，退出码均为 0。",
        "",
        "每种遗传与环境比例使用种子 19、42、71 生成五代真实亲子传递。每代 64 或 104 个体、96 个 SNP、8 个组学特征和三个农场，每代每场有独立批次成分，表型另含农场效应。预测个体在选种时可用的基因型和组学才进入当次核的标准化，训练表型、内代评分和末代终评各用相应时间的数据。系谱先在该日期的完整祖先群上递推，再取工作群的 A 子矩阵。",
        "",
        "世代实验在 0–2 代拟合、3 代验证，随后以 0–3 代重新拟合并预测第 4 代。跨场实验在场 0 的 0–2 代训练、场 2 的第 3 代验证，最终以场 0、2 的 0–3 代拟合并预测此前完全留出的场 1 第 4 代。内层建核已剔除末代全部原始特征，跨场内层的 SNP 和组学也剔除场 1。预测时已经测得的目标群特征可以参与当次标准化。每个模型固定 15 个配置，以单个验证折的 yhat-RMSE 选取。全体、个体随机 65% 测量、特定农场/批次缺测、仅第 0 和 2 代测量、只有历史测量五类部署在各自的时间窗口重建。历史覆盖使用验证组学遮蔽，留出新场且该场未测组学时，内代代理新场的验证行也同时隐藏。",
        "",
        "A-only 和 G-only 用各自核及 15 个 λ。融合菜单包含 G 端点和四个内部点，每点 3 个 λ。模式 C 有仅系谱、已分型及共同测量三类个体，先对全体和 A 比较，再在同样的已分型训练与候选行对 A/G/C 三模型作公平比较。全体 C 群含有未测基因型的候选，纯 G 的指标只报告于已分型层。trials.tsv 的 n_A/n_G/n_O 为该部署群的实际可用测量数，A/G 对照在 fit 命令中将同一个矩阵传入三个入口，用 α/β 取对应纯核。",
        "",
        "对随机效应预测 u 分别评价直接 SNP 加性、组学介导遗传成分及两者之和，三个目标各自使用同一 u。潜在总值和观测表型使用 yhat。报告 Pearson、RMSE、真值对预测的校准斜率与截距，以及按真值前部名单的命中数和命中比例，分母取 ceil(候选数 × 百分比)，精确并列沿用表型 ID 顺序。区间为同一设置内对三个种子的均值进行穷举有放回重抽样所得的 2.5%/97.5% 分位数。三个种子的区间仅反映本模拟的重复间变化。",
        "",
        "下表选每代 104 个体、环境较强的情形，各数值均为三种子均值。",
        "",
        "| 部署 | 验证 | 候选层 | 模型 | 加性 BV 相关 | 表型相关 | BV 前 1/5/10% 命中比例 |",
        "|---|---|---|---|---:|---:|---|",
    ]

    def result(av, split, co, model, target):
        return next(
            r
            for r in rep
            if (
                r["setting"],
                r["n_per_gen"],
                r["availability"],
                r["split"],
                r["cohort"],
                r["model"],
                r["target"],
            )
            == ("environment", "104", av, split, co, model, target)
        )

    for av, split, co, model in [
        ("all", "generation", "all", "G-only"),
        ("all", "generation", "all", "fusion-legacy-bb000"),
        ("unassayed", "generation", "all", "G-only"),
        ("unassayed", "generation", "all", "fusion-match-moments"),
        ("random", "generation", "all", "fusion-match-moments"),
        ("batch", "generation", "all", "fusion-match-moments"),
        ("generations", "generation", "all", "fusion-match-moments"),
        ("unassayed", "farm", "all", "G-only"),
        ("unassayed", "farm", "all", "fusion-match-moments"),
        ("C", "generation", "typed", "A-only"),
        ("C", "generation", "typed", "G-only"),
        ("C", "generation", "typed", "C"),
    ]:
        bv = result(av, split, co, model, "additive_BV")
        ph = result(av, split, co, model, "phenotype")
        rates = " / ".join(f"{float(bv[f'rate{q}_mean']):.3f}" for q in (1, 5, 10))
        lines.append(
            f"| {av} | {split} | {co} | {model} | {float(bv['cor_mean']):.4f} | {float(ph['cor_mean']):.4f} | {rates} |"
        )
    st = {
        r["case"]: r
        for r in stress
        if r["method"] == "match-moments" and r["exit"] == "0"
    }

    def corr(availability, model, target):
        return float(
            result(availability, "generation", "all", model, target)["cor_mean"]
        )

    c_fits = [r for r in trials if r["model"] == "C"]
    lines.extend(
        [
            "",
            f"环境较强、候选已测时，融合与纯 G 的表型相关均值分别为 {corr('all', 'fusion-legacy-bb000', 'phenotype'):.4f}、{corr('all', 'G-only', 'phenotype'):.4f}，加性 BV 相关均值分别为 {corr('all', 'fusion-legacy-bb000', 'additive_BV'):.4f}、{corr('all', 'G-only', 'additive_BV'):.4f}。去除候选组学后，矩匹配融合的加性 BV 相关为 {corr('unassayed', 'fusion-match-moments', 'additive_BV'):.4f}。在 {len(c_fits)} 次 C 最终拟合中，{sum(float(r['max_PD_norm']) >= 0.05 for r in c_fits)} 次出现至少 5% 的相对正定修正，最大为 {max(float(r['max_PD_norm']) for r in c_fits):.2%}。C 的结果对应显式 nearPD 政策。",
        ]
    )
    lines += [
        "",
        f"在种子 19、每代 64 个体的 {len(checks)} 个纯 A/G 最终拟合上，用 NumPy 独立解同一 λ 的 GLS，对全部行的最大绝对 u/yhat 差为 {max(max(r[-2:]) for r in checks):.3g}。对 B 模式 64 个体的独立矩阵参考，O→1.2O、O→O+.375·11′、O→1.2O+.375·11′ 三个变换的最大 ΔK 和 Δu 分别为 {max(float(st[q]['dK_from_raw']) for q in ['scaled', 'shifted', 'both']):.3g} 和 {max(float(st[q]['du_from_raw']) for q in ['scaled', 'shifted', 'both']):.3g}。给 O 加入农场块后最大 Δu 为 {float(st['farm']['du_from_raw']):.4g}。不定 O 的负斜率案例产出 s={float(st['negative']['s']):.4g} 并标记 negative_slope。另一不定 O 的 strict 两种校准均以退出 1 拒绝，显式 nearPD 下矩匹配的相对修正为 {float(st['indefinite']['max_relative_PD']):.2%}，程序标记超过 5%。两矩校准的结果仍需在独立遗传目标和真实场站验证。",
        "",
        "初次开发试跑因模拟表头 gen 与 CLI 要求的 ngen 不一致而退出 1，随后修正并额外隔离了跨场内层训练/验证群。完整试验和压力对照可用以下命令从 cpp 目录重跑到新目录。环境需要 NumPy。",
        "",
        "```bash",
        "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1",
        'srun -n1 -c2 --mem=2200M python3 tools/v046_selection.py "$FSBLUP" deployment',
        'srun -n1 -c1 --mem=600M python3 tools/v046_selection_stress.py "$FSBLUP" stress --require-flags',
        "python3 tools/v046_selection_report.py deployment stress validation/v046",
        "```",
        "",
        "[逐实验覆盖与选择](selection-trials.tsv) · [逐种子指标](selection-metrics.tsv) · [跨种子区间](selection-intervals.tsv) · [矩阵压力测试](selection-calibration.tsv) · [独立 GLS](selection-gls.tsv)",
    ]
    (v / "selection.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
