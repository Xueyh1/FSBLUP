"""Check three pedigree products and all predictions against dense tabular recursion."""

import argparse, random, subprocess
from pathlib import Path

import numpy as np
from v044_selection import read, table


def parentage(seed):
    rng = random.Random(seed)
    result = []
    # The two families have no common ancestor. Include reciprocal matings,
    # selfing, unknown single parents and randomly reordered offspring.
    for suffix in ["a", "b"]:
        family = []
        for j in range(14):
            family.append((f"{suffix}-{j}", None, None))
        for gen in range(6):
            available = [r[0] for r in family]
            father, mother = rng.sample(available, 2)
            for j in range(20):
                if j < 12:
                    s, m = (father, mother) if j % 2 else (mother, father)
                elif j < 14:
                    s, m = father, None
                elif j < 16:
                    s, m = None, mother
                elif j == 16:
                    s, m = mother, mother
                else:
                    s, m = rng.sample(available, 2)
                family.append((f"{suffix}-{gen + 1}-{j:03d}", s, m))
        result.extend(family)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ["old", "new", "product", "out"]:
        p.add_argument(k, type=Path)
    a = p.parse_args()
    a.out.mkdir()
    ped = parentage(71291)
    ids = [k for k, _, _ in ped]
    positions = {v: i for i, v in enumerate(ids)}
    n = len(ids)
    A = np.zeros((n, n))
    for i, (_, s, m) in enumerate(ped):
        for parent in [s, m]:
            if parent is not None:
                A[i, :i] += 0.5 * A[positions[parent], :i]
        A[:i, i] = A[i, :i]
        A[i, i] = 1 + (0.5 * A[positions[s], positions[m]] if s and m else 0)
    x = []
    for identifier in ids:
        v = 14695981039346656037
        for char in identifier.encode():
            v = ((v ^ char) * 1099511628211) & ((1 << 64) - 1)
        x.append([((v >> (16 * k)) & 65535) / 32768.0 - 1 for k in range(3)])
    y = np.random.default_rng(53).normal(size=n)
    # Shuffle both the pedigree rows and the independent phenotype table.
    rng = random.Random(6392)
    rng.shuffle(ped)
    order = list(range(n))
    rng.shuffle(order)
    table(
        a.out / "P", ["ID", "Sire", "Dam"], ((v, s or "0", m or "0") for v, s, m in ped)
    )
    table(a.out / "S", ["ID", "SNP"], ((s, j % 3) for j, s in enumerate(ids)))
    table(a.out / "O", ["ID", "omic"], ((s, j % 11) for j, s in enumerate(ids)))
    table(
        a.out / "Y", ["ID", "trait"], ((ids[j], y[j] if j % 3 else "NA") for j in order)
    )
    ref = A @ x
    train = np.where(np.arange(n) % 3 != 0)[0]
    K = A + 1e-6 * np.eye(n)
    sol = np.linalg.solve(
        K[np.ix_(train, train)] + np.eye(len(train)),
        np.column_stack([y[train], np.ones(len(train))]),
    )
    b = sol[:, 0].sum() / sol[:, 1].sum()
    u = K[:, train] @ (sol[:, 0] - b * sol[:, 1])
    cases = []
    for name, exe, opts in [
        ("baseline", a.old, []),
        ("uncached", a.new, ["--parent-cache-slots", 0]),
        ("single", a.new, ["--parent-cache-slots", 1]),
        ("normal", a.new, []),
    ]:
        dest = a.out / name
        cmd = [
            exe,
            "prepare",
            "--ped",
            a.out / "P",
            "--snp",
            a.out / "S",
            "--omics",
            a.out / "O",
            *opts,
            "--out",
            dest,
        ]
        subprocess.run(list(map(str, cmd)), check=True, capture_output=True)
        with (dest / "product.tsv").open("w") as out:
            subprocess.run([a.product, "product", dest], stdout=out, check=True)
        data = read(dest / "product.tsv")
        delta = max(
            abs(float(r["y" + str(k + 1)]) - ref[positions[r["id"]], k])
            for r in data
            for k in range(3)
        )
        assert delta < 1e-11
        fit = a.out / (name + "-fit")
        subprocess.run(
            [
                exe,
                "fit",
                "--cache",
                dest,
                "--pheno",
                a.out / "Y",
                "--trait",
                "trait",
                "--alpha",
                "0",
                "--beta",
                "0",
                "--varcomp",
                "fixed",
                "--lambda",
                "1",
                "--cache-backend",
                "operator",
                "--out",
                fit,
            ],
            capture_output=True,
            check=True,
        )
        pred = read(fit / "predictions.tsv")
        assert [r["id"] for r in pred] == [ids[j] for j in order]
        du = max(abs(float(r["u"]) - u[positions[r["id"]]]) for r in pred)
        dy = max(abs(float(r["yhat"]) - u[positions[r["id"]]] - b) for r in pred)
        assert max(du, dy) < 1e-9
        if name in ("single", "normal"):
            for key in ["topology.tsv", "product.tsv"]:
                assert (dest / key).read_bytes() == (
                    a.out / "uncached" / key
                ).read_bytes()
            assert (fit / "predictions.tsv").read_bytes() == (
                a.out / "uncached-fit" / "predictions.tsv"
            ).read_bytes()
        counts = read(dest / "pedigree_setup.tsv")[0]
        cases.append(
            [
                name,
                n,
                counts["pair_queries"],
                counts["cache_hits"],
                counts["evictions"],
                counts["cache_bytes"],
                delta,
                du,
                dy,
            ]
        )
    table(
        a.out / "summary.tsv",
        [
            "case",
            "N",
            "queries",
            "hits",
            "evictions",
            "cache_bytes",
            "max_product_oracle",
            "max_du_oracle",
            "max_dyhat_oracle",
        ],
        cases,
    )


if __name__ == "__main__":
    main()
