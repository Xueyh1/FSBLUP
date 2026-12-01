"""Bounded parent memoization versus uncached recursion on disjoint inbred pedigrees."""

import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def save(path, head, rows):
    with path.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def parse(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    exe = Path(sys.argv[1])
    rng = random.Random(20)
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        pedigree = []
        for family in ("x", "y"):
            ped = [
                ("a", "0", "0"),
                ("b", "0", "0"),
                ("c", "a", "b"),
                ("d", "b", "a"),
                ("e", "c", "d"),
                ("f", "c", "0"),
                ("g", "0", "d"),
                ("h", "e", "e"),
            ]
            ped.extend(
                (f"s{j}", *(("a", "d") if j % 2 else ("d", "a"))) for j in range(12)
            )
            pedigree.extend(
                tuple(family + k if k != "0" else k for k in vals) for vals in ped
            )
        ids = [v[0] for v in pedigree]
        rng.shuffle(pedigree)
        save(d / "P", ["ID", "Sire", "Dam"], pedigree)
        save(d / "S", ["ID", "SNP"], ((k, i % 3) for i, k in enumerate(ids)))
        save(d / "O", ["ID", "O"], ((k, i % 7) for i, k in enumerate(ids)))
        save(
            d / "Y",
            ["ID", "y"],
            ((k, rng.random() if i % 3 else "NA") for i, k in enumerate(ids)),
        )
        for slots in (0, 1, 8192):
            dest = d / f"cache{slots}"
            subprocess.run(
                [
                    exe,
                    "prepare",
                    "--ped",
                    d / "P",
                    "--snp",
                    d / "S",
                    "--omics",
                    d / "O",
                    "--parent-cache-slots",
                    str(slots),
                    "--out",
                    dest,
                ],
                check=True,
                capture_output=True,
            )
            audit = parse(dest / "pedigree_setup.tsv")[0]
            assert int(audit["requested_slots"]) == slots
            assert int(audit["cache_bytes"]) <= min(len(ids), slots) * 24
            if not slots:
                assert (
                    audit["cache_hits"]
                    == audit["cache_bytes"]
                    == audit["evictions"]
                    == "0"
                )
            else:
                assert int(audit["cache_hits"]) > 0
            fit = d / f"fit{slots}"
            subprocess.run(
                [
                    exe,
                    "fit",
                    "--cache",
                    dest,
                    "--cache-backend",
                    "operator",
                    "--pheno",
                    d / "Y",
                    "--trait",
                    "y",
                    "--alpha",
                    "0",
                    "--beta",
                    "0",
                    "--varcomp",
                    "fixed",
                    "--lambda",
                    "1",
                    "--out",
                    fit,
                ],
                check=True,
                capture_output=True,
            )
            assert (d / "cache0/topology.tsv").read_bytes() == (
                dest / "topology.tsv"
            ).read_bytes()
            assert (d / "fit0/predictions.tsv").read_bytes() == (
                fit / "predictions.tsv"
            ).read_bytes()


if __name__ == "__main__":
    main()
