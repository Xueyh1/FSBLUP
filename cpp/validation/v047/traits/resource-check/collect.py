"""Write terminal status and first/final/high-water measures for each build."""
import csv
import sys
from pathlib import Path

r = Path(sys.argv[1])
rows = []
for mode in ("release","asan","tsan","lsan","memcheck"):
    location = r / mode
    with (location/"sample-1000.tsv").open() as f:
        series = list(csv.DictReader(f,delimiter="\t"))
    assert len(series) == 41 and series[-1]["cycles"] == "1000"
    for key in ("fd","threads"):
        assert len({s[key] for s in series}) == 1
    timing=(location/"time-1000.tsv").read_text().strip().split("\t")
    assert timing[-1] == "0"
    first,last=series[0],series[-1]
    row=dict(instrument=mode,job=(r/(mode+".job")).read_text().strip(),cycles=1000,
             fd=last["fd"],threads=last["threads"],early_task_mismatches=sum(s["threads"]!=s["first_threads"] for s in series),
             early_fd_mismatches=sum(s["fd"]!=s["first_fd"] for s in series),elapsed_s=timing[0],peak_RSS_KiB=timing[3])
    for key in ("allocated_bytes","rss_KiB","pss_KiB"):
        row[key+"_initial"]=first[key]
        row[key+"_final"]=last[key]
    rows.append(row)
writer=csv.DictWriter(sys.stdout,rows[0],delimiter="\t",lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
