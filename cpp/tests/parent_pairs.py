"""Check topology and Mendelian variances against tabular pedigree recursion."""

import csv, random, subprocess, sys, tempfile
from pathlib import Path


def table(p, head, rows):
    with p.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    ped = [
        ("A", "0", "0"),
        ("B", "0", "0"),
        ("C", "A", "B"),
        ("D", "B", "A"),
        ("E", "C", "D"),
        ("F", "C", "0"),
        ("G", "0", "D"),
        ("H", "E", "E"),
    ]
    ped.extend((f"I{i}", *(["C", "D"] if i % 2 else ["D", "C"])) for i in range(20))
    A = {}
    diag = {}
    D = {}
    prior = []
    for i, s, m in ped:
        for j in prior:
            A[i, j] = A[j, i] = 0.5 * (A.get((s, j), 0) + A.get((m, j), 0))
        diag[i] = A[i, i] = 1 + 0.5 * A.get((s, m), 0)
        D[i] = 1 - 0.25 * (diag.get(s, 0) + diag.get(m, 0))
        prior.append(i)
    table(d / "S", ["ID", "SNP"], ((i, j % 3) for j, i in enumerate(prior)))
    table(d / "O", ["ID", "Omic"], ((i, j % 5) for j, i in enumerate(prior)))
    for tag in ["ordered", "shuffled"]:
        if tag == "shuffled":
            random.Random(41).shuffle(ped)
        table(d / "P", ["ID", "Sire", "Dam"], ped)
        subprocess.run(
            [
                sys.argv[1],
                "prepare",
                "--ped",
                d / "P",
                "--snp",
                d / "S",
                "--omics",
                d / "O",
                "--out",
                d / tag,
            ],
            check=True,
            capture_output=True,
        )
        rows = read(d / tag / "topology.tsv")
        for j, r in enumerate(rows):
            i = r["ID"]
            assert float(r["D"]) == D[i] and float(r["Aii"]) == diag[i]
            assert max(int(r[k]) for k in ("sire_index", "dam_index")) < j
        counts = read(d / tag / "pedigree_setup.tsv")[0]
        assert int(counts["distinct_pairs"]) == 3 and int(counts["cache_hits"]) >= 18
        assert int(counts["computed"]) + int(counts["cache_hits"]) == int(
            counts["pair_queries"]
        )
