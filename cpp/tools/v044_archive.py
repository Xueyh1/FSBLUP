"""Archive review inputs, public-command outputs, individual errors and detector logs."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import tarfile

from v044_selection import read


def id_deltas(root, dest):
    reports = root / "final" / "paired"
    with gzip.open(dest, "wt") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["case", "comparison", "id", "role", "ref_u", "du", "ref_yhat", "dyhat"]
        )

        def compare(case, out, reference):
            rows = read(out / "predictions.tsv")
            base = {r["id"]: r for r in read(reference / "predictions.tsv")}
            assert len(rows) == len(base)
            for row in rows:
                r = base.pop(row["id"])
                assert r["role"] == row["role"]
                writer.writerow(
                    [
                        case,
                        str(out.relative_to(root)),
                        row["id"],
                        r["role"],
                        r["u"],
                        float(row["u"]) - float(r["u"]),
                        r["yhat"],
                        float(row["yhat"]) - float(r["yhat"]),
                    ]
                )
            assert not base

        for row in read(reports / "alleles.tsv"):
            key = f"{row['case']}-{row['missing']}"
            compare(
                "observed-alleles",
                reports / f"{key}-{row['flip']}" / f"{row['backend']}-{row['alpha']}",
                reports / f"{key}-original" / f"matrices-{row['alpha']}",
            )
        for row in read(reports / "pedigree.tsv"):
            anc = row["ancestry"]
            compare(
                "fixed-pedigree",
                reports
                / "-".join(
                    row[x] for x in ("ancestry", "cap", "threads", "rep", "version")
                ),
                reports / f"{anc}-32-1-0-old",
            )
        for budget in [0, 512]:
            for name, dest in [
                ("before", root / "before"),
                ("after", root / "final/after"),
            ]:
                sub = dest / "replay_fold_renaming"
                compare(
                    f"{name}-fold-labels",
                    sub / f"fit-{budget}-1",
                    sub / f"fit-{budget}-0",
                )
            compare(
                "label-and-row-permutation",
                root / "final/cvcheck" / f"fit{budget}",
                root / "final/after/replay_fold_renaming" / f"fit-{budget}-0",
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", type=Path)
    p.add_argument("archive", type=Path)
    a = p.parse_args()
    r = a.runs
    id_deltas(r, r / "final/ID-deltas.tsv.gz")
    files = [
        "before",
        "final/after",
        "final/paired",
        "final/cvcheck",
        "final/selection",
        "final/previous-six",
        "final/edges",
        "final/direct-gls",
        "final/floor-check",
        "final/large-face",
        "large-face-baseline",
        "b1/release-tests.log",
        "final/stochastic-128",
        "final/singular.tsv",
        "final/ID-deltas.tsv.gz",
        "final/release-tests.log",
        "baseline-tests.log",
        "clean.log",
        "official.json",
        "build-release-clean.log",
        "wide-resource.txt",
        "wide-confirm.log",
        "wide-confirm.exit",
        "wide-final.log",
        "wide-final.exit",
        "first-complete.log",
        "ped-error.log",
        "final/distributed/smoke.log",
    ]
    # Large official matrices can be regenerated from the pinned public example.
    for case in ["official", "projected", "random", "cache-em", "outer"]:
        for path in (r / "final" / "clean" / case).glob("*.tsv"):
            if path.name not in ("K_raw.tsv", "K.tsv"):
                files.append(path.relative_to(r))
    for n in [1, 2, 3]:
        sub = r / f"audit-{n}"
        for pattern in [
            "*.log",
            "*.tsv",
            "controls/*.log",
            "controls/*.tsv",
            "valgrind/Testing/Temporary/LastTest.log",
        ]:
            files.extend(path.relative_to(r) for path in sorted(sub.glob(pattern)))
    a.archive.parent.mkdir(exist_ok=True, parents=True)
    with tarfile.open(a.archive, "w:gz", compresslevel=3) as tf:
        for path in files:
            tf.add(r / path, arcname=str(path))
    with a.archive.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1048576), b""):
            digest.update(block)
    a.archive.with_suffix(a.archive.suffix + ".sha256").write_text(
        f"{digest.hexdigest()}  {a.archive.name}\n"
    )


if __name__ == "__main__":
    main()
