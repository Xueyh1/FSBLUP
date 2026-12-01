"""Summarize terminal validation logs for a single release source snapshot."""
import argparse
import collections
import csv
import json
from pathlib import Path
import re
import shutil


def write(path, header, data):
    with path.open("x") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("audit", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    snap = (args.audit/"revision").read_text().strip()
    args.output.mkdir()
    jobs = dict(line.split() for line in (args.audit/"jobs").read_text().splitlines())
    suites, cases, exits = [], [], collections.Counter()
    for mode, job in jobs.items():
        d = args.audit/mode
        assert (d/"source.sha").read_text().strip() == snap
        tested = (d/"ctest.log").read_text()
        result = re.search(r"(\d+)% tests passed, (\d+) tests failed out of (\d+)", tested)
        if not result or int(result[2]) or int((d/"ctest.exit").read_text()):
            raise ValueError(f"incomplete or failed {mode} suite")
        raw = args.output/mode
        raw.mkdir()
        for f in ("ctest.log","elf.sha256","slurm.log","source.sha"):
            shutil.copyfile(d/f, raw/f)
        tested_cases = re.findall(r"\bTest\s+#\d+:\s+(\S+)\s+\.*\s+Passed\s+([\d.]+) sec", tested)
        if len(tested_cases) != int(result[3]):
            raise ValueError(f"case ledger disagrees for {mode}")
        cases.extend((mode,case,t) for case,t in tested_cases)
        count = failed = 0
        for f in sorted((d/"cli-exits").glob("*.jsonl")):
            for line in f.read_text().splitlines():
                event = json.loads(line)
                rc = int(event["exit"])
                exits[mode,Path(event["fixture"]).name,rc] += 1
                count += 1
                failed += rc != 0
        seconds = re.search(r"Total Test time \(real\) =\s+([\d.]+)",tested).group(1)
        suites.append((mode,job,snap,(d/"elf.sha256").read_text().split()[0],
                       result[3],result[2],seconds,count,failed))
    write(args.output/"suites.tsv",["mode","job","source","ELF_sha256","ctest",
          "failed","wall_s","audited_cli_children","nonzero_cli_children"],suites)
    write(args.output/"cases.tsv",["mode","case","wall_s"],cases)
    write(args.output/"cli-exits.tsv",["mode","fixture","exit","count"],
          ((*key,n) for key,n in sorted(exits.items())))
    with (args.audit/"release/lifetime.tsv").open() as f:
        samples=list(csv.DictReader(f,delimiter="\t"))
    assert samples[0]["iteration"]=="0" and samples[-1]["iteration"]=="1000"
    assert len({row["fds"] for row in samples})==len({row["threads"] for row in samples})==1
    assert not list((args.audit/"release/lifecycle-tmp").iterdir())
    shutil.copyfile(args.audit/"release/lifetime.tsv",args.output/"lifetime.tsv")
    for file in ("independent-memcheck.log","independent-lifetime.tsv"):
        shutil.copyfile(args.audit/"memcheck"/file,args.output/file)
    assert "ERROR SUMMARY: 0 errors" in (args.output/"independent-memcheck.log").read_text()


if __name__ == "__main__":
    main()
