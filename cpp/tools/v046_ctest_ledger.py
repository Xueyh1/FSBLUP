"""Rerun the fixtures and collect subprocess outcomes outside their temporary directories."""

import argparse, csv, json, os, subprocess
from collections import Counter
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("build", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
d = a.output.resolve()
d.mkdir(parents=True)
ledger = d / "processes"
ledger.mkdir()
module = Path(__file__).resolve().parent / "debug/cli_audit"
env = dict(
    os.environ,
    FSBLUP_CTEST_LEDGER=str(ledger),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    PYTHONPATH=os.pathsep.join(
        filter(None, [str(module), os.environ.get("PYTHONPATH")])
    ),
)
with (d / "ctest.log").open("w") as log:
    run = subprocess.run(
        ["ctest", "--test-dir", a.build.resolve(), "-j2", "--output-on-failure"],
        env=env,
        stdout=log,
        stderr=subprocess.STDOUT,
    )
stats = Counter()
with (d / "failures.jsonl").open("w") as f:
    for path in sorted(ledger.glob("*.jsonl")):
        for line in path.read_text().splitlines():
            entry = json.loads(line)
            stats[Path(entry["fixture"]).name, entry["exit"]] += 1
            if entry["exit"]:
                f.write(line + "\n")
with (d / "exits.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["python_fixture", "exit", "commands"])
    w.writerows((name, rc, n) for (name, rc), n in sorted(stats.items()))
(d / "ctest.exit").write_text(str(run.returncode) + "\n")
assert run.returncode == 0 and any(rc for _, rc in stats)
