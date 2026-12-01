"""Compare ranks among unphenotyped target IDs for each prediction payload."""
import csv
import gzip
import hashlib
import math
import sys
from pathlib import Path

root = Path(sys.argv[1])
with (root/"dense_reference.tsv").open() as f:
    direct = list(csv.DictReader(f, delimiter="\t"))
dest = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
dest.writerow(["prediction_sha256", "trait", "candidates", "max_rank_change",
               "top1_count", "top1_common", "top5_count", "top5_common", "top10_count", "top10_common"])
for path in sorted((root/"prediction_objects").glob("*.tsv.gz")):
    with gzip.open(path, "rb") as f:
        assert hashlib.sha256(f.read()).hexdigest() == path.name.split(".")[0]
    with gzip.open(path, "rt") as f:
        got = list(csv.DictReader(f, delimiter="\t"))
    for j in range(4):
        left, right = ([r for r in data if int(r["trait"]) == j] for data in (direct, got))
        assert [r["id"] for r in left] == [r["id"] for r in right]
        n = len(left)
        eligible = [i for i in range(n) if i < j % 2 or i >= j % 2 + n // 4]
        ranks = [sorted(eligible, key=lambda i: -float(a[i]["u"])) for a in (left, right)]
        origin = {i:k for k,i in enumerate(ranks[0])}
        max_shift = max(abs(origin[i] - k) for k,i in enumerate(ranks[1]))
        stats = []
        for fraction in (.01,.05,.10):
            count = math.ceil(len(eligible)*fraction)
            stats.extend([count,len(set(ranks[0][:count]) & set(ranks[1][:count]))])
        dest.writerow([path.name.split(".")[0],j,len(eligible),max_shift,*stats])
