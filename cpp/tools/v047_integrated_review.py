"""Verify the installed ELF, independent input regeneration and matched arm costs."""

import argparse
import json
import statistics as st
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

from v044_selection import read
from v046_pair_search import fingerprint
from v047_review_trials import save


def check_inputs(old, new):
    rows = []
    for name in ["ped", "snp", "omic", "y", "truth.tsv", "fold-73", "fold-91"]:
        left = fingerprint(old / "inputs" / name)
        right = fingerprint(new / "inputs" / name)
        assert left == right, name
        rows.append(
            dict(
                file=name,
                development_sha=left,
                production_sha=right,
                meaning="same bytes",
            )
        )

    def catalog(root):
        lines = (root / "inputs/cache/manifest").read_text().splitlines()
        return {s.split()[1]: s.split()[0] for s in lines[1:]}

    for root in (old, new):
        assert (root / "inputs/cache/manifest").read_text().splitlines()[0] == "fsblup-cache 3 little-endian"
    left, right = catalog(old), catalog(new)
    assert left.keys() == right.keys()
    for name in left:
        l, r = old / "inputs/cache" / name, new / "inputs/cache" / name
        assert left[name] == fingerprint(l) and right[name] == fingerprint(r)
        if name == "sources.tsv":
            canonical = lambda f: [
                {k: v for k, v in s.items() if k != "path"} for s in read(f)
            ]
            assert canonical(l) == canonical(r)
            meaning = "same source content, policy and order; directory paths differ"
        else:
            assert left[name] == right[name], name
            meaning = "same bytes"
        rows.append(
            dict(
                file="cache/" + name,
                development_sha=left[name],
                production_sha=right[name],
                meaning=meaning,
            )
        )
    return rows


def archive_trials(archive, roots):
    """Keep the original commands, failures and every fitted ID/fold output."""
    count = 0
    with tarfile.open(archive, "w:xz", preset=5) as dest:
        for label, source in roots:
            for member in sorted(source.rglob("*")):
                relative = member.relative_to(source)
                if relative.parts[0] == "inputs" or not member.is_file():
                    continue
                entry = tarfile.TarInfo(str(Path(label) / relative))
                entry.size = member.stat().st_size
                with member.open("rb") as data:
                    dest.addfile(entry, data)
                count += 1
    with tarfile.open(archive) as check:
        names = check.getnames()
        assert len(names) == count
        for label, source in roots:
            assert f"{label}/runs.tsv" in names
            assert f"{label}/fingerprints.tsv" in names
            assert any(n.startswith(f"{label}/") and n.endswith("/predictions.tsv") for n in names)
            assert any(n.startswith(f"{label}/") and n.endswith("/command.json") for n in names)
    return count


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("development_medium", "development_oracle", "medium", "oracle", "out"):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    subprocess.run(
        [
            sys.executable,
            Path(__file__).with_name("v047_review_report.py"),
            a.medium,
            a.out,
            a.oracle,
        ],
        check=True,
    )
    mats = check_inputs(a.development_medium, a.medium)
    for r in mats:
        r["panel"] = "medium"
    base = check_inputs(a.development_oracle, a.oracle)
    for r in base:
        r["panel"] = "oracle"
    save(a.out / "input-verification.tsv", mats + base)
    fingerprints = read(a.medium / "fingerprints.tsv")
    exe = Path(fingerprints[1]["path"])
    assert (
        fingerprint(exe)
        == fingerprints[1]["sha256"]
        == read(a.oracle / "fingerprints.tsv")[1]["sha256"]
    )
    shutil.copyfile(a.medium / "environment.json", a.out / "medium-environment.json")
    shutil.copyfile(a.oracle / "environment.json", a.out / "oracle-environment.json")
    shutil.copyfile(a.oracle / "fingerprints.tsv", a.out / "oracle-fingerprints.tsv")
    new = read(a.medium / "runs.tsv")
    samples = {}
    for row in new:
        if int(row["rep"]) >= 0:
            samples[(int(row["rep"]), row["arm"])] = row
    assert len(samples) == 25 and all(int(r["exit"]) == 0 for r in samples.values())
    pairs = []
    frame = []
    for rival in ("uniform", "staged", "rebuild", "rounds"):
        diffs = []
        ratios = []
        for rep in range(5):
            x = samples[rep, rival]
            y = samples[rep, "optimized"]
            diff = float(y["wall_s"]) - float(x["wall_s"])
            ratio = float(y["wall_s"]) / float(x["wall_s"])
            diffs.append(diff)
            ratios.append(ratio)
            pairs.append(
                dict(
                    rep=rep,
                    reference=rival,
                    wall_difference_s=diff,
                    wall_ratio=ratio,
                    ref_eligible=x["eligible"],
                    opt_eligible=y["eligible"],
                )
            )
        med = st.median(diffs)
        m = st.median(ratios)
        frame.append(
            dict(
                reference=rival,
                pairs=len(diffs),
                median_delta_s=med,
                MAD_delta_s=st.median(abs(v - med) for v in diffs),
                median_ratio=m,
                MAD_ratio=st.median(abs(v - m) for v in ratios),
            )
        )
    save(a.out / "timing-pairs.tsv", pairs)
    save(a.out / "timing-differences.tsv", frame)
    rows = read(a.out / "medium-summary.tsv")
    labels = {
        "uniform": "uniform",
        "staged": "原 staged",
        "optimized": "competitive / prefix",
        "rebuild": "competitive / off",
        "rounds": "rounds",
    }
    env = json.loads((a.medium / "environment.json").read_text())
    oracle_env = json.loads((a.oracle / "environment.json").read_text())
    old_env = json.loads((a.development_medium / "environment.json").read_text())
    def mask(data):
        return "、".join(map(str, data["affinity"]))

    lines = [
        "# 0.4.7 整合发布 ELF 的复评实验",
        "",
        f"Slurm 作业 {env['job']} 在同一 CPU mask 和固定折表上运行五臂。基线 ELF SHA-256 为 `{fingerprints[0]['sha256']}`，整合发布 ELF 为 `{fingerprints[1]['sha256']}`。两个程序分别重新拟合并输出预测。作业 {oracle_env['job']} 用同一个整合 ELF 重跑独立小面板 oracle。",
        "",
        "中型面板重新生成 12000 个体、800 参考、3072 SNP 数据。原始特征、表型、两份折表、独立留出真值和所有标准化数值载荷的 SHA-256 与开发批一致。sources.tsv 中原始输入的绝对路径随实验目录变化，因此两份 manifest 的字节摘要不同。逐项核验结果另附。[输入与规范化载荷](input-verification.tsv)",
        "",
        f"作业 {env['job']} 分配逻辑 CPU {mask(env)}，BLAS 线程数为 {env['threads']}。{old_env['job']} 的开发测量使用 {mask(old_env)}。物理核和硬件线程映射见 [CPU 拓扑](cpu-topology.tsv)。以下统计仅使用同一作业内相同亲和性、先预热再交错的五次成功配对。固定网格 15 点，两折，probe_seed=42，fold_seed=73，CV 逻辑探针总上限 480。",
        "",
        "| 策略 | 墙钟中位数 ± MAD（秒） | 完成评分 / 最终合格权重 | RHS / matvec | CV 逻辑探针 | 特征逻辑读 B | 峰值 RSS 中位数 KiB |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        counts = {(r["complete"], r["eligible"]) for r in samples.values() if r["arm"] == row["arm"]}
        assert len(counts) == 1
        complete, eligible = counts.pop()
        lines.append(
            f"| {labels[row['arm']]} | {float(row['wall_s']):.3f} ± {float(row['wall_s_MAD']):.3f} | {complete} / {eligible} | {float(row['rhs']):.0f} / {float(row['matvec']):.0f} | {float(row['cv_probes_used']):.0f} | {float(row['feature_B']):.0f} | {float(row['rss']):.0f} |"
        )
    on = next(x for x in frame if x["reference"] == "rebuild")
    hh = read(a.out / "all-overlap.tsv")
    cmp = [
        r
        for r in hh
        if r["input"] == a.medium.name
        and r["reference"] in ("uniform", "staged", "rebuild")
    ]
    assert len(cmp) == 45 and all(r["overlap"] == r["k"] for r in cmp)
    assert max(max(float(r["max_du"]), float(r["max_dyhat"])) for r in cmp) == 0
    lines.extend(
        [
            "",
            f"同调度逐对计算 prefix 墙钟减 off 墙钟，中位差 {on['median_delta_s']:.3f} 秒，差值 MAD {on['MAD_delta_s']:.3f} 秒。逐对墙钟比的中位数为 {on['median_ratio']:.4f}。五次均选 (1,0)。与 uniform、原 staged、同调度 off 的逐 ID u/yhat 最大绝对差均为 0。三档前部名单分别重合 112/112、560/560、1120/1120。范围限于本面板、本预算和实际完成的候选。",
            "",
            "小面板使用 240 个体、96 个参考、两份折表和两个探针种子，扫描 15 和 45 个权重的独立 SciPy 剖面/GLS。按明确的拟合退出码统计独立留出和候选顺序。",
            "",
            "| 网格 | 组合数 | oracle 在名单外 | oracle 完成精评 | CV 选中 oracle | 最终预测成功 |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for r in read(a.out / "false-negatives.tsv"):
        if r["policy"] == "optimized":
            lines.append(
                "| "
                + " | ".join(
                    str(v)
                    for v in [
                        (int(r["divisions"]) + 1) * (int(r["divisions"]) + 2) // 2,
                        r["trials"],
                        r["outside_list"],
                        r["oracle_eligible"],
                        r["cv_chose_oracle"],
                        r["valid_predictions"],
                    ]
                )
                + " |"
            )
    archive = a.out / "raw-results.tar.xz"
    count = archive_trials(archive, [("medium", a.medium), ("oracle", a.oracle)])
    checksum = fingerprint(archive)
    (a.out / "raw-results.sha256").write_text(f"{checksum}  {archive.name}\n")
    lines.extend(
        [
            "",
            "名单外的原因、已入名单但精度失败、最终未通过及逐折真值均可复核。配对 logdet SE 的含义限于固定方差和共同探针，独立留出误差另外按相同个体配对。[经验漏检分项](false-negatives.tsv) · [逐配置原因](oracle-shortlist.tsv) · [独立留出损失差](external-loss.tsv) · [前部名单](all-overlap.tsv)",
            "",
            "[每次原始成本](medium-runs.tsv) · [逐对耗时差](timing-pairs.tsv) · [中位数及离散程度](timing-differences.tsv) · [分阶段计量](stage-medians.tsv) · [开关数值一致性](reuse-by-weight.tsv)",
            "",
            f"两次作业合计 {count} 份原始文件，包括命令、退出码、拟合失败日志、逐折得分和逐 ID 预测。输入由下方命令重建。小面板实验的 CPU mask 为 {mask(oracle_env)}，BLAS 使用 {oracle_env['threads']} 个线程。[原始输出](raw-results.tar.xz) · [SHA-256](raw-results.sha256) · [作业资源](jobs.txt)",
            "",
            "在 cpp 目录使用同版基线和发布 ELF 运行。作业结束后，把输出路径中的作业号替换为本次新分配的号码。",
            "",
            "```bash",
            "export RUN_ROOT=$PWD/runs/v047/production-bench",
            "export FSBLUP=$PWD/runs/v047/package/install/bin/fsblup",
            "export OLD_FSBLUP=$PWD/runs/v047/base/build/fsblup",
            'mkdir -p "$RUN_ROOT"',
            "for panel in medium oracle; do",
            '  sbatch -p cluster -N1 -n1 -c2 --mem=3G -o "$RUN_ROOT/$panel-%j.log" validation/v047/screening/trials.sh "$panel"',
            "done",
            "python3 tools/v047_integrated_review.py runs/v047/review-medium-36090 runs/v047/review-oracle-36091 \\",
            '  "$RUN_ROOT/review-medium-36109" "$RUN_ROOT/review-oracle-36110" validation/v047/screening/integrated',
            "(cd validation/v047/screening/integrated && sha256sum -c raw-results.sha256)",
            "```",
        ]
    )
    (a.out / "README.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
