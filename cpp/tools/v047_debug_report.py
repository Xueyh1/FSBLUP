"""Summarize completed detector suites and distinguish application and test revisions."""

import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import statistics
import tempfile


def write(path, header, data):
    with path.open("x") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(data)


def main():
    if not __debug__:
        raise RuntimeError("run this checker with Python assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("audit", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--controls",
        type=Path,
        help="fresh controls directory from reproduction/controls.sh",
    )
    p.add_argument(
        "--independent-memcheck",
        type=Path,
        help="directory of the independent lifetime process, if run separately",
    )
    p.add_argument(
        "--lifecycle-dir",
        type=Path,
        help="original Release lifetime directory if the fixture recheck only repeated CTest",
    )
    p.add_argument(
        "--prior-audit",
        type=Path,
        help="preserve original suite statuses and compare application fingerprints to all final runs",
    )
    p.add_argument(
        "--original-executables",
        type=Path,
        help="five application and harness receipts captured before rebuilding the corrected test",
    )
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        result = Path(tmp) / "report"
        result.mkdir()
        if args.prior_audit:
            preserve_prior(
                args.prior_audit, args.audit, result, args.original_executables
            )
            failed = args.prior_audit / "memcheck"
            if int((failed / "ctest.exit").read_text()):
                collect_failed(failed, result)
        collect(args.audit, result)
        collect_lifetimes(
            args.lifecycle_dir or args.audit / "release",
            args.independent_memcheck or args.audit / "memcheck",
            result,
        )
        if args.controls is not None:
            check_controls(args.controls, result)
        for log in result.rglob("*.log"):
            log.write_text(
                "\n".join(
                    line.rstrip() for line in log.read_text().splitlines()
                ).rstrip()
                + "\n"
            )
        result.rename(args.output)


def ctest_returncode(transcript, driver_exit):
    nested = re.search(r"\['ctest',.* returned non-zero exit status (\d+)\.", transcript)
    return int(nested[1]) if nested else driver_exit


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archive_children(source, output):
    logs = sorted((source / "cli-exits").glob("*.jsonl"))
    if not logs:
        raise ValueError(f"no CLI ledgers in {source}")
    output.write_bytes(gzip.compress(b"".join(f.read_bytes() for f in logs), mtime=0))
    return logs


def collect_failed(d, out):
    transcript = (d / "ctest.log").read_text()
    result = re.search(
        r"(\d+)% tests passed, (\d+) tests failed out of (\d+)", transcript
    )
    rc = int((d / "ctest.exit").read_text())
    if not result or not int(result[2]) or rc == 0:
        raise ValueError("original failure still running or expected failure missing")
    bad = re.findall(r"Test\s+#\d+:\s+(\S+)\s+\.*\*\*\*Failed", transcript)
    assert len(bad) == int(result[2])
    raw = out / "original-failure"
    raw.mkdir()
    for name in ["ctest.log", "memcheck/Testing/Temporary/LastTest.log"]:
        source = d / name
        if source.is_file():
            (raw / (source.name + ".gz")).write_bytes(
                gzip.compress(source.read_bytes(), mtime=0)
            )
    for name in ["ctest.exit", "elf.sha256", "slurm.log", "source.sha"]:
        shutil.copyfile(d / name, raw / name)
    archive_children(d, raw / "children.jsonl.gz")
    write(
        raw / "failure.tsv",
        [
            "status",
            "tests",
            "failed",
            "case",
            "driver_exit",
            "ctest_exit",
            "memcheck_subprocess_sentinel",
        ],
        [
            [
                result[1] + "%",
                result[3],
                result[2],
                ",".join(bad),
                rc,
                ctest_returncode(transcript, rc),
                (d / "memcheck/memcheck-error").exists(),
            ]
        ],
    )


def preserve_prior(audit, final, out, receipts):
    jobs = dict(line.split() for line in (audit / "jobs").read_text().splitlines())
    original = {}
    if receipts:
        with receipts.open() as f:
            original = {r["mode"]: r for r in csv.DictReader(f, delimiter="\t")}
        shutil.copyfile(receipts, out / "original-executables.tsv")
    suites = []
    for mode, job in jobs.items():
        d = audit / mode
        record = (d / "ctest.log").read_text()
        status = re.search(
            r"(\d+)% tests passed, (\d+) tests failed out of (\d+)", record
        )
        rc = int((d / "ctest.exit").read_text())
        assert status and (rc == 0) == (int(status[2]) == 0)
        initial = (d / "elf.sha256").read_text().split()[0]
        app_source = (d / "source.sha").read_text().strip()
        revised = final / mode
        final_hash = (revised / "elf.sha256").read_text().split()[0]
        assert initial == final_hash == digest(d / "build/fsblup")
        assert app_source == (revised / "application-source.sha").read_text().strip()
        assert (revised / "source.sha").read_bytes() == (revised / "test-source.sha").read_bytes()
        fixture = dict((name, value) for value, name in (
            line.split() for line in (revised / "fixture.sha256").read_text().splitlines()
        ))
        assert fixture["revised"] == digest(revised / "build/trait_group_test")
        assert fixture["original"] == digest(d / "build/trait_group_test")
        assert fixture["fixture_source"] == digest(revised / "trait_groups.cpp")
        if receipts:
            assert (
                original[mode]["program_sha256"] == initial
                and original[mode]["source"] == app_source
                and original[mode]["trait_group_sha256"] == fixture["original"]
                and original[mode]["test_source_sha256"] == digest(d / "cpp/tests/trait_groups.cpp")
                and int(original[mode]["ctest_exit"]) == rc
            )
        suites.append(
            [
                mode,
                job,
                app_source,
                initial,
                final_hash,
                int(initial == final_hash),
                fixture["original"],
                fixture["revised"],
                status[3],
                status[2],
                rc,
                ctest_returncode(record, rc),
                re.search(r"Total Test time \(real\) =\s+([\d.]+)", record)[1],
            ]
        )
        raw = out / "original" / mode
        raw.mkdir(parents=True)
        for name in ("ctest.log", "configure.log", "build/CMakeCache.txt", "slurm.log"):
            source = d / name
            (raw / (source.name + ".gz")).write_bytes(gzip.compress(source.read_bytes(), mtime=0))
        archive_children(d, raw / "children.jsonl.gz")
    write(
        out / "original-suites.tsv",
        [
            "mode",
            "job",
            "source",
            "original_program_sha256",
            "retest_program_sha256",
            "same_program_ELF",
            "original_harness_sha256",
            "retest_harness_sha256",
            "cases",
            "failed",
            "driver_exit",
            "ctest_exit",
            "wall_s",
        ],
        suites,
    )


def collect(audit, out):
    snap = (audit / "revision").read_text().strip()
    jobs = dict(line.split() for line in (audit / "jobs").read_text().splitlines())
    suites, cases, exits = [], [], collections.Counter()
    assert set(jobs) == {"release", "asan", "lsan", "tsan", "memcheck"}
    toolchains = []
    expected_cases = None
    rejected = []
    for mode, job in jobs.items():
        d = audit / mode
        if (d / "source.sha").read_text().strip() != snap:
            raise ValueError(f"unexpected source revision in {d}")
        tested_revision = (d / "source.sha").read_text().strip()
        app_revision = ((d / "application-source.sha").read_text().strip()
                        if (d / "application-source.sha").exists() else tested_revision)
        exe = d / "build/fsblup"
        assert (
            digest(exe)
            == (d / "elf.sha256").read_text().split()[0]
        )
        cache = dict(
            re.findall(
                r"^([^#/:=]+):[A-Z]+=(.*)$",
                (d / "build/CMakeCache.txt").read_text(),
                re.M,
            )
        )
        build_type = cache["CMAKE_BUILD_TYPE"]
        compiler = next(
            (d / "build/CMakeFiles").glob("*/CMakeCXXCompiler.cmake")
        ).read_text()
        version = re.search(r'set\(CMAKE_CXX_COMPILER_VERSION "([^"]+)"\)', compiler)[1]
        flags = cache[f"CMAKE_CXX_FLAGS_{build_type.upper()}"]
        expected_flag = {
            "asan": "-fsanitize=address,undefined",
            "tsan": "-fsanitize=thread",
            "lsan": "-fsanitize=leak",
            "release": "-DNDEBUG",
            "memcheck": "-gdwarf-4",
        }[mode]
        assert expected_flag in flags.split()
        toolchains.append(
            [
                mode,
                build_type,
                cache["CMAKE_CXX_COMPILER"],
                version,
                flags,
                cache["ARMADILLO_INCLUDE_DIR"],
                cache["OPENBLAS_LIBRARY"],
                cache["OPENSSL_CRYPTO_LIBRARY"],
            ]
        )
        tested = (d / "ctest.log").read_text()
        result = re.search(
            r"(\d+)% tests passed, (\d+) tests failed out of (\d+)", tested
        )
        if not result or int(result[2]) or int((d / "ctest.exit").read_text()):
            raise ValueError(f"incomplete or failed {mode} suite")
        if result[1] != "100" or (d / "memcheck/memcheck-error").exists():
            raise ValueError(f"invalid completed {mode} run")
        raw = out / mode
        raw.mkdir()
        for f in ("ctest.log", "ctest.exit", "elf.sha256", "slurm.log", "source.sha"):
            shutil.copyfile(d / f, raw / f)
        for f in ("application-source.sha", "test-source.sha", "fixture.sha256", "compile.sh"):
            if (d / f).exists():
                shutil.copyfile(d / f, raw / f)
        tested_cases = re.findall(
            r"\bTest\s+#\d+:\s+(\S+)\s+\.*\s+Passed\s+([\d.]+) sec", tested
        )
        if len(tested_cases) != int(result[3]):
            raise ValueError(f"case ledger disagrees for {mode}")
        suite_set = {case for case, _ in tested_cases}
        assert len(suite_set) == len(tested_cases)
        if expected_cases is None:
            expected_cases = suite_set
        else:
            assert expected_cases == suite_set
        cases.extend((mode, case, t) for case, t in tested_cases)
        count = failed = 0
        # Preserve each underlying process record, including complete stderr
        # for negative fixtures, in a transportable compressed ledger.
        for f in archive_children(d, raw / "children.jsonl.gz"):
            for line in f.read_text().splitlines():
                event = json.loads(line)
                rc = int(event["exit"])
                exits[mode, Path(event["fixture"]).name, rc] += 1
                count += 1
                failed += rc != 0
                if rc:
                    assert rc == 1, (mode, rc)
                    log = event["stderr"] or ""
                    messages = [
                        line for line in log.splitlines() if line.startswith("fsblup: ")
                    ]
                    reason = (
                        messages[-1]
                        if messages
                        else (
                            log.splitlines()[-1]
                            if log.strip()
                            else "stderr not captured by fixture"
                        )
                    )
                    rejected.append(
                        [mode, Path(event["fixture"]).name, rc, f.name, reason.rstrip()]
                    )
        seconds = re.search(r"Total Test time \(real\) =\s+([\d.]+)", tested).group(1)
        suites.append(
            (
                mode,
                job,
                app_revision,
                (d / "elf.sha256").read_text().split()[0],
                result[3],
                result[2],
                seconds,
                count,
                failed,
                tested_revision,
            )
        )
    write(
        out / "suites.tsv",
        [
            "mode",
            "job",
            "source",
            "ELF_sha256",
            "ctest",
            "failed",
            "wall_s",
            "audited_cli_children",
            "nonzero_cli_children",
            "test_source",
        ],
        suites,
    )
    write(
        out / "toolchains.tsv",
        [
            "mode",
            "build_type",
            "cxx",
            "cxx_version",
            "flags",
            "Armadillo_headers",
            "OpenBLAS",
            "OpenSSL",
        ],
        toolchains,
    )
    write(out / "cases.tsv", ["mode", "case", "wall_s"], cases)
    write(
        out / "cli-exits.tsv",
        ["mode", "fixture", "exit", "count"],
        ((*key, n) for key, n in sorted(exits.items())),
    )
    write(
        out / "nonzero-children.tsv",
        ["mode", "fixture", "exit", "jsonl_filename", "stderr_reason"],
        rejected,
    )


def collect_lifetimes(lifetime_dir, independent, out):
    with (lifetime_dir / "lifetime.tsv").open() as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    assert samples[0]["iteration"] == "0" and samples[-1]["iteration"] == "1000"
    assert (
        len({row["fds"] for row in samples})
        == len({row["threads"] for row in samples})
        == 1
    )
    assert not list((lifetime_dir / "lifecycle-tmp").iterdir())
    shutil.copyfile(lifetime_dir / "lifetime.tsv", out / "lifetime.tsv")
    assert [int(row["iteration"]) for row in samples] == list(range(0, 1001, 10))
    write(
        out / "lifetime-range.tsv",
        [
            "measure",
            "warm",
            "final",
            "peak",
            "last200_min",
            "last200_max",
            "last200_median",
        ],
        (
            [
                key,
                samples[0][key],
                samples[-1][key],
                max(int(r[key]) for r in samples),
                min(int(r[key]) for r in samples[-21:]),
                max(int(r[key]) for r in samples[-21:]),
                statistics.median(int(r[key]) for r in samples[-21:]),
            ]
            for key in ("allocated_bytes", "rss_KiB", "pss_KiB", "fds", "threads")
        ),
    )
    assert not list((independent / "vg-step-tmp").iterdir())
    write(out / "temporary-directories.tsv", ["run", "directory", "entries_at_exit"],
          [["lifecycle", lifetime_dir / "lifecycle-tmp", 0],
           ["independent_memcheck", independent / "vg-step-tmp", 0]])
    for file in ("independent-memcheck.log", "independent-lifetime.tsv"):
        shutil.copyfile(independent / file, out / file)
    log = (out / "independent-memcheck.log").read_text()
    assert "ERROR SUMMARY: 0 errors" in log
    with (out / "independent-lifetime.tsv").open() as f:
        points = list(csv.DictReader(f, delimiter="\t"))
    assert [int(r["iteration"]) for r in points] == [0, 2]
    assert all(points[0][k] == points[1][k] for k in ["fds", "threads"])
    (out / "independent-memcheck.log.gz").write_bytes(
        gzip.compress((out / "independent-memcheck.log").read_bytes(), mtime=0)
    )
    # Keep the full stack records in the byte-exact gzip copy.
    lines = log.splitlines()
    (out / "independent-memcheck.log").write_text(
        "\n".join(
            lines[:4]
            + [
                line
                for line in lines
                if any(
                    key in line
                    for key in [
                        "HEAP SUMMARY:",
                        "in use at exit:",
                        "total heap usage:",
                        "LEAK SUMMARY:",
                        "definitely lost:",
                        "indirectly lost:",
                        "possibly lost:",
                        "still reachable:",
                        "suppressed:",
                        "ERROR SUMMARY:",
                    ]
                )
            ]
        )
        + "\n"
    )
    losses = []
    for label in [
        "definitely lost",
        "indirectly lost",
        "possibly lost",
        "still reachable",
        "suppressed",
    ]:
        m = re.search(rf"{label}: ([0-9,]+) bytes in ([0-9,]+) blocks", log)
        if not m:
            raise ValueError(f"missing leak category {label}")
        n, blocks = [int(x.replace(",", "")) for x in m.groups()]
        if label != "still reachable":
            assert n == 0 and blocks == 0
        losses.append([label, n, blocks])
    write(out / "heap-at-exit.tsv", ["category", "bytes", "blocks"], losses)

    stacks = collections.Counter()
    for block in re.split(r"\n==[0-9]+== *\n", log):
        entry = re.search(
            r"([\d,]+) bytes in [\d,]+ blocks? (?:are|is) still reachable", block
        )
        if entry:
            source = (
                "libcrypto.so in allocation stack"
                if "libcrypto.so" in block
                else "other allocation stacks"
            )
            stacks[source, "bytes"] += int(entry[1].replace(",", ""))
            stacks[source, "records"] += 1
    groups = sorted({k for k, _ in stacks})
    total_reachable = sum(stacks[k, "bytes"] for k in groups)
    assert total_reachable == dict((k, n) for k, n, _ in losses)["still reachable"]
    write(out / "reachable-stacks.tsv", ["group", "bytes", "records"],
          ([k, stacks[k, "bytes"], stacks[k, "records"]] for k in groups))


def check_controls(d, out):
    expected = {
        ("san", "clean"): 0,
        ("san", "leak"): 1,
        ("tsan", "safe"): 0,
        ("tsan", "race"): 66,
        ("mem", "clean"): 0,
        ("mem", "leak"): 99,
    }
    with (d / "controls/summary.tsv").open() as f:
        rows = {
            (r["detector"], r["case"]): int(r["actual_exit"])
            for r in csv.DictReader(f, delimiter="\t")
        }
    assert rows == expected
    standalone = {
        ("address", "clean"): 0,
        ("address", "address"): "nonzero",
        ("undefined", "clean"): 0,
        ("undefined", "undefined"): "nonzero",
        ("leak", "clean"): 0,
        ("leak", "leak"): "nonzero",
    }
    with (d / "standalone.tsv").open() as f:
        actual = {(k, s): int(code) for k, s, code in csv.reader(f, delimiter="\t")}
    assert standalone.keys() == actual.keys()
    for key, target in standalone.items():
        assert (actual[key] != 0) if target == "nonzero" else (actual[key] == target)
    signatures = {
        "controls/san-leak.log": "79 byte(s) leaked",
        "controls/tsan-race.log": "ThreadSanitizer: data race",
        "controls/mem-leak.log": "definitely lost: 79 bytes",
        "address-address.log": "heap-buffer-overflow",
        "undefined-undefined.log": "signed integer overflow",
        "leak-leak.log": "79 byte(s) leaked",
    }
    for f, needle in signatures.items():
        assert needle in (d / f).read_text(), f
    write(
        out / "controls.tsv",
        ["detector", "case", "expected", "actual"],
        (
            [k, s, n, results[k, s]]
            for exp, results in [(expected, rows), (standalone, actual)]
            for (k, s), n in exp.items()
        ),
    )


if __name__ == "__main__":
    main()
