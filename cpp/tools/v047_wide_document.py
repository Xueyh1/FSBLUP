"""Render the measured arm and prediction ledgers for a terminal wide experiment."""
import argparse
import csv
import shutil
import statistics
from pathlib import Path


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("report",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.mkdir()
    for name in ("status","cost","matched-costs","stages","predictions","repeatability","paired-wall"):
        shutil.copyfile(a.report/(name+".tsv"),a.out/(name+".tsv"))
    status=rows(a.out/"status.tsv")
    measured=rows(a.out/"cost.tsv")
    summaries=rows(a.out/"matched-costs.tsv")
    pairs=rows(a.out/"predictions.tsv")
    complete=sum(r["state"]=="complete" for r in status)
    lines=["# 150,000-individual Slurm comparison","",
       f"{complete} of {len(status)} arms published complete verified predictions for 120,000 references and 30,000 candidates. The raw phenotype file, two-fold table, 50,000-SNP cache, seed 42, eight BLAS threads and 65,536 MiB CLI budget were held fixed. Wall time includes a fresh CLI process, its own cache integrity verification, CV, final estimation, prediction and file output. The external input/library/binary SHA checks and any time waiting for installation occur outside that measurement.",
       "", "| Job | Node | CPU mask | Arm | Wall s | Peak RSS GiB | Scored at any precision / target precision / eligible | α, β | RMSE |",
       "|---|---|---|---|---:|---:|---:|---|---:|"]
    for r in measured:
        lines.append(f"| {r['job']} | {r['host']} | {r['affinity']} | {r['arm']} | "
            f"{float(r['wall_s']):.2f} | {int(r['peak_rss_kib'])/1048576:.2f} | "
            f"{r['cv_scored_any_precision']} / {r['cv_complete']} / {r['eligible']} | {r['alpha']}, {r['beta']} | {float(r['rmse']):.10g} |")
    if summaries:
        lines+=["","| Arm | Complete triplets | Wall median ± MAD, s | Median RHS | Median matvec | Median logical feature GiB |",
                "|---|---:|---:|---:|---:|---:|"]
        for arm in ("uniform","legacy","optimized"):
            v={r["metric"]:r for r in summaries if r["arm"]==arm}
            if v:
                lines.append(f"| {arm} | {v['wall_s']['completed_triplets']} | "
                    f"{float(v['wall_s']['median']):.2f} ± {float(v['wall_s']['MAD']):.2f} | "
                    f"{float(v['rhs']['median']):g} | {float(v['matvec']['median']):g} | "
                    f"{float(v['logical_feature_bytes']['median'])/2**30:.2f} |")
    lines+=["","[Per-job costs](cost.tsv) · [Terminal status](status.tsv) · [Stage and I/O counters](stages.tsv) · [All paired ID and ranking comparisons](predictions.tsv) · [Within-arm repeatability](repeatability.tsv)",
            "","Uniform and legacy staged use the 0.4.6 ELF. Competitive staged uses the installed 0.4.7 ELF, including its cache and refit changes. The same-version medium experiment measures the incremental effect of prefix reuse. Each wide allocation retained its CPU mask across arms. All comparisons use this single cache, fold realization and probe seed. Concurrent replicates on the same physical host can share memory bandwidth and the filesystem page cache. The arm orders were uniform–legacy–optimized, legacy–optimized–uniform, and uniform–optimized–legacy. The optimized arm never ran first. The cv_probes column counts logical prefix entries across attempted fits; reused and newly needed entries have separate columns. Measured operator work appears in RHS and matvec columns."]
    for name in ("legacy","optimized"):
        v=[r for r in pairs if r["left"]=="uniform" and r["right"]==name]
        if v:
            lines+=["",f"For uniform versus {name}, the maximum absolute difference over every matched pair and ID was {max(float(r['max_du']) for r in v):.6g} for u and {max(float(r['max_dyhat']) for r in v):.6g} for yhat. Minimum observed shared top-1%, 5%, 10% counts were "+
                    ", ".join(str(min(int(r["overlap"]) for r in v if int(r["percent"])==q)) for q in (1,5,10))+" out of 300, 1500, 3000 respectively."]
    for arm in ("uniform","legacy"):
        v=[r for r in rows(a.out/"paired-wall.tsv") if r["left"]==arm and r["right"]=="optimized"]
        if v:
            delta=[float(r["right_minus_left_s"]) for r in v]
            ratios=[float(r["right_over_left"]) for r in v]
            med=statistics.median(delta)
            lines+=["",f"For {len(v)} matched optimized versus {arm} runs, "
                    f"median paired wall-time difference was {med:+.2f} s "
                    f"(MAD {statistics.median(abs(x-med) for x in delta):.2f} s). "
                    f"The median within-job time ratio was {statistics.median(ratios):.4f}. "
                    f"{sum(int(r['identical_predictions']) for r in v)} of those pairs "
                    "had exactly equal per-ID u and yhat. [Paired wall times](paired-wall.tsv)"]
    (a.out/"README.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    main()
