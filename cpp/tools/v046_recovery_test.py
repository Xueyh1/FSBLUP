"""Verify large-experiment replay identity using completed same-budget arms."""

import argparse
import json
from pathlib import Path
import shutil
import tempfile
from v044_selection import table
from v046_pair_search import reusable_arm


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("completed_work", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    work = a.completed_work.resolve()
    rows = []
    with tempfile.TemporaryDirectory(dir=work.parent.parent) as temporary:
        dest = Path(temporary) / "work"
        dest.mkdir()
        for f in ["inputs.tsv", "config.json"]:
            shutil.copy(work / f, dest / f)
        for j in range(3):
            for arm in ["uniform", "staged"]:
                args = json.loads((work / f"{j}-{arm}" / "command.json").read_text())
                hit = reusable_arm(dest, j, arm, args)
                assert hit is not None
                rows.append([j, arm, "same identities", "reuse"])
        args = json.loads((work / "0-uniform" / "command.json").read_text())
        for flag, replacement in [
            ("--probe-seed", "159"),
            ("--threads", "1"),
            ("--max-probes", "32"),
            ("--pheno", "other"),
        ]:
            cmd = args.copy()
            cmd[cmd.index(flag) + 1] = replacement
            assert reusable_arm(dest, 0, "uniform", cmd) is None
            rows.append([0, "uniform", flag, "recompute"])
        original = (dest / "inputs.tsv").read_text()
        (dest / "inputs.tsv").write_text(original.replace("sha256", "altered"))
        assert reusable_arm(dest, 0, "uniform", args) is None
        rows.append([0, "uniform", "input fingerprints", "recompute"])
        (dest / "inputs.tsv").write_text(original)
        config = json.loads((dest / "config.json").read_text())
        config["affinity"].append(123456)
        (dest / "config.json").write_text(json.dumps(config))
        assert reusable_arm(dest, 0, "uniform", args) is None
        rows.append([0, "uniform", "CPU affinity", "recompute"])
    table(a.output, ["pair", "arm", "test", "result"], rows)


if __name__ == "__main__":
    main()
