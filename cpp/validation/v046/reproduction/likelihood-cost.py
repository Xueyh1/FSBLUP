"""Summarize the first three, otherwise matched four-probe comparisons."""

import argparse
import csv
from pathlib import Path
import statistics

parser = argparse.ArgumentParser()
parser.add_argument("root", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
with args.out.open("w") as output:
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "cohort",
            "compare_mode",
            "runs",
            "wall_median",
            "comparison_s_median",
            "rss_median",
            "matvec_median",
            "rhs_median",
            "probe_median",
            "scored_median",
        ]
    )
    for case in ("bench-small", "bench-medium", "bench-large"):
        with (args.root / case / "runs.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        for mode in ("checked", "screened"):
            block = [r for r in rows if r["case"] in [f"{mode}-{i}" for i in range(3)]]
            assert len(block) == 3 and all(r["exit"] == "0" for r in block)
            writer.writerow(
                [
                    case,
                    mode,
                    len(block),
                    *[
                        statistics.median(float(r[k]) for r in block)
                        for k in (
                            "wall",
                            "comparison_s",
                            "rss",
                            "matvec",
                            "rhs",
                            "probes",
                            "scored",
                        )
                    ],
                ]
            )
