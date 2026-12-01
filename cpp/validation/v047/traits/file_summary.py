"""Summarize timed file syscalls from the separate post-grid strace run."""
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])
writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(["arm", "syscall", "calls", "elapsed_s"])
for name in ("prior", "current"):
    counts, times = Counter(), Counter()
    with gzip.open(root / (name+".trace.gz"), "rt") as f:
        for line in f:
            match = re.match(r"^\d+\s+(\w+)\(", line)
            duration = re.search(r" <([\d.]+)>\s*$", line)
            if match and duration:
                op = match[1]
                counts[op] += 1
                times[op] += float(duration[1])
    for op in sorted(counts):
        writer.writerow((name, op, counts[op], times[op]))
