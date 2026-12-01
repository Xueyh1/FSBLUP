"""Generate the current 0.4.6 detector, acceptance and wide-run tables from raw runs."""

import argparse
from pathlib import Path
import re
import shutil
import subprocess
from v044_selection import read, table


def summary(path):
    if not path.is_file():
        return "pending"
    lines = re.findall(
        r"^\d+% tests passed, \d+ tests failed out of \d+", path.read_text(), re.M
    )
    return lines[-1] if lines else "running"


def snapshot(r, v):
    audits = []
    for n in (1, 2, 3):
        d = r / f"audit-{n}"
        specs = ["release", "asan", "tsan", "mem"]
        results = [summary(d / f"{mode}-tests.log") for mode in specs]
        life = read(d / "lifetime.tsv") if (d / "lifetime.tsv").is_file() else []
        controls = (
            read(d / "controls/summary.tsv")
            if (d / "controls/summary.tsv").is_file()
            else []
        )
        log = d / "valgrind-lifetime.log"
        clean = log.is_file() and all(
            x in log.read_text()
            for x in [
                "definitely lost: 0",
                "indirectly lost: 0",
                "possibly lost: 0",
                "ERROR SUMMARY: 0 errors",
            ]
        )
        audits.append(
            [
                n,
                *results,
                len(controls),
                int(
                    all(c["actual_exit"] == c["expected_exit"] for c in controls)
                    and len(controls) == 6
                ),
                life[-1]["iteration"] if life else "pending",
                life[0]["fds"] if life else None,
                life[-1]["fds"] if life else None,
                life[0]["threads"] if life else None,
                life[-1]["threads"] if life else None,
                life[0]["rss_KiB"] if life else None,
                life[-1]["rss_KiB"] if life else None,
                int(clean),
            ]
        )
        target = v / f"debug{n}"
        target.mkdir(exist_ok=True)
        for f in [
            *(f"{mode}-tests.log" for mode in specs),
            "lifetime.tsv",
            "valgrind-lifetime.log",
            "controls/summary.tsv",
        ]:
            if (d / f).is_file():
                shutil.copyfile(d / f, target / Path(f).name)
    table(
        v / "detectors.tsv",
        [
            "batch",
            "Release",
            "ASan_UBSan_LSan",
            "TSan",
            "Memcheck",
            "controls",
            "controls_ok",
            "cycles",
            "FD_start",
            "FD_end",
            "threads_start",
            "threads_end",
            "RSS_start_KiB",
            "RSS_end_KiB",
            "lifetime_memcheck_clean",
        ],
        audits,
    )
    separate = []
    for mode in ("address", "undefined", "leak"):
        d = r / f"standalone-{mode}"
        status = summary(d / "ctest.log")
        exits = (
            (d / "exits.txt").read_text().splitlines()
            if (d / "exits.txt").is_file()
            else []
        )
        separate.append(
            [
                mode,
                status,
                *[
                    next((t.split()[1] for t in exits if t.split()[0] == k), "pending")
                    for k in ["clean", mode]
                ],
            ]
        )
        if (d / "ctest.log").is_file():
            shutil.copyfile(d / "ctest.log", v / f"{mode}-ctest.log")
    table(
        v / "standalone-sanitizers.tsv",
        ["mode", "CTest", "clean_exit", "positive_exit"],
        separate,
    )
    return all(
        i[7] == "1000" and i[-1] and i[6] and all(s.startswith("100%") for s in i[1:5])
        for i in audits
    ) and all(
        i[1].startswith("100%") and i[2] == "0" and i[3] not in ["0", "pending"]
        for i in separate
    )


def wide_report(r, v):
    base = v / "performance"

    def get(name):
        p = base / name
        return read(p) if p.is_file() else []

    recorded = get("wide-runs.tsv")
    latest = Path((r / "paired-wide/latest").read_text().strip()).name
    rows = [row for row in recorded if row["attempt"] == latest]
    ids = (r / "wide-pair-job").read_text().strip()
    q = subprocess.run(
        ["sacct", "-nX", "-P", "-j", ids, "--format=JobID,State,Elapsed,ExitCode"],
        capture_output=True,
        text=True,
    )
    status = q.stdout.strip() or "see Slurm accounting"
    lines = [
        "# 15 万个体同预算两折比较",
        "",
        "0.4.5 从审查基线重新编译。0.4.6 使用相同 15 点 grid、训练 ID、缓存、两折、探针种子及 CPU 掩码。每臂请求 16 个逻辑 CPU 和 68 GiB，使用 8 个 BLAS 线程、resident 缓存与 65536 MiB 算法预算。uniform 在每折使用 8 个探针，staged 用 4 个探针初筛，每折 8 个精评，额外复评预算为 120。两臂的 CV 前缀探针上限均为 240，评分量为 u 对观测 trait 的折均 RMSE。staged 同时启用 Lanczos 竞争方差比初筛，最终拟合单独计数。",
        "",
        f"采集时的 Slurm 会计记录为 `{status}`。",
    ]
    if rows:
        lines += [
            "",
            "| 配对 | 方法 | 退出 | 完整精度评分 / 访问 | 选中 (α, β) | 折均 RMSE | 墙钟，秒 | RSS，KiB | RHS / matvec | CV 探针 | 块设备读取，B |",
            "|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|",
        ]
        for x in rows:
            lines.append(
                f"| {x['pair']} | {x['arm']} | {x['exit']} | {x['eligible']} / {x['visited']} | ({x['alpha']}, {x['beta']}) | {x['rmse']} | {float(x['wall_s']):.2f} | {x['rss']} | {x['rhs']} / {x['matvec']} | {x['cv_probes_used']} | {x['disk_read_bytes']} |"
            )
    if len(rows) == 6:
        import statistics

        for arm in ("uniform", "staged"):
            succeeded = [x for x in rows if x["arm"] == arm and x["exit"] == "0"]
            if len(succeeded) == 3:
                t = [float(x["wall_s"]) for x in succeeded]
                median = statistics.median(t)
                mad = statistics.median(abs(x - median) for x in t)
                lines.extend(
                    [
                        "",
                        f"{arm} 三次正常退出，墙钟中位数 {median:.2f} 秒，MAD {mad:.2f} 秒。",
                    ]
                )
    overlaps = [row for row in get("wide-overlap.tsv") if row["attempt"] == latest]
    if overlaps:
        lines += [
            "",
            "| 配对 | 候选百分比 | k | 共同数 | 全体最大绝对 Δu | 全体最大绝对 Δyhat |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
        for x in overlaps:
            lines.append(
                f"| {x['pair']} | {x['percent']}% | {x['k']} | {x['hit']} | {float(x['max_du']):.6g} | {float(x['max_dyhat']):.6g} |"
            )
    if (base / "wide-overlap.tsv").exists():
        lines += [
            "",
            "各对独立对齐全体 150000 个 ID 后按稳定顺序比较 30000 个候选的前 1%、5%、10%。[名单重合和逐 ID 误差](performance/wide-overlap.tsv)",
        ]
    lines += [
        "",
        "每个已结束进程的真实退出码、标准输出、标准错误和命令行保存在原始验证包。权重访问数、统计评分覆盖、全群拟合成功及排队状态分别记录。[作业记录](performance/jobs.tsv)",
    ]
    (v / "wide.md").write_text("\n".join(lines) + "\n")
    return len(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("runs", type=Path)
    p.add_argument("validation", type=Path)
    p.add_argument("--require-complete", action="store_true")
    a = p.parse_args()
    a.validation.mkdir(parents=True, exist_ok=True)
    complete = snapshot(a.runs, a.validation)
    wide_report(a.runs, a.validation)
    if a.require_complete:
        assert complete, "detector evidence is incomplete"
        assert (a.runs / "p4-terminal").exists(), (
            "wide experiment has no terminal accounting"
        )
    # Quoted empty final fields preserve TSV shape in the Git copy. Byte-exact
    # originals, including the attached program logs, remain in the raw archive.
    for path in a.validation.rglob("*"):
        if path.suffix not in (".tsv", ".log", ".txt"):
            continue
        lines = path.read_text().splitlines()
        path.write_text(
            "\n".join(
                (
                    line + '""'
                    if path.suffix == ".tsv" and line.endswith("\t")
                    else line.rstrip()
                )
                for line in lines
            ).rstrip("\n")
            + "\n"
        )


if __name__ == "__main__":
    main()
