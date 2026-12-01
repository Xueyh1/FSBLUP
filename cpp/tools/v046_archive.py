"""Archive this release's actual runs, with per-file SHA-256 and duplicate-aware storage."""

import argparse
import csv
import fcntl
import datetime
import hashlib
import io
import itertools
import json
import os
import re
from pathlib import Path
import tarfile
import tempfile


CHUNK = 1024 * 1024
BUILD_LOGS = (
    "CMakeCache.txt",
    "Testing/Temporary/LastTest.log",
    "Testing/Temporary/LastTestsFailed.log",
)
MANDATORY = (
    "base/ctest.log",
    "base/exits",
    "base/clean/official/predictions.tsv",
    "final/ctest.log",
    "final/clean/official/predictions.tsv",
    "final/oracle/oracle.tsv",
    "final/oracle/per_id.tsv",
    "final/refit-prefix/refits.tsv",
    "final/performance/multi_traits.tsv",
    "final/performance/pedigree.tsv",
    "final/prepare-lifetime.tsv",
    "final/prepare-vg.log",
    "final/selection/trials.tsv",
    "final/selection/per_id.tsv",
    "final/selection/metrics.tsv",
    "final/selection/summary.tsv",
    "final/selection-stress/summary.tsv",
    "R-reference/raw.bin",
    "R-reference/nearPD.bin",
    "R-reference/r_predictions.tsv",
    "base/fresh-R.json",
    "final/fresh-R.json",
)


def digest(stream):
    sha = hashlib.sha256()
    for buf in iter(lambda: stream.read(CHUNK), b""):
        sha.update(buf)
    return sha.hexdigest()


def payload(path):
    """Copy exactly the observed prefix; log files may still be growing in snapshot mode."""
    f = tempfile.SpooledTemporaryFile(max_size=CHUNK)
    try:
        sha = hashlib.sha256()
        with path.open("rb") as src:
            initial = os.fstat(src.fileno())
            remaining = initial.st_size
            while remaining:
                buf = src.read(min(CHUNK, remaining))
                if not buf:
                    raise OSError(f"truncated while reading {path}")
                sha.update(buf)
                f.write(buf)
                remaining -= len(buf)
        f.seek(0)
        return f, sha.hexdigest(), initial.st_size, initial.st_mode
    except BaseException:
        f.close()
        raise


def file_list(root, omissions):
    for directory, children, names in os.walk(root):
        path = Path(directory)
        rel = path.relative_to(root)
        children.sort()
        for child in list(children):
            dest = path / child
            parts = dest.relative_to(root).parts
            reason = None
            if dest.is_symlink():
                reason = "external directory link"
            elif child in {".git", ".deps", "__pycache__", "Rlib", "dist"}:
                reason = "installed dependencies or packaged software"
            elif child == "third_party" or ("cpp" in parts and child == "validation"):
                reason = "vendor archive or earlier checked-in validation"
            elif (dest / "CMakeCache.txt").is_file():
                for name in BUILD_LOGS:
                    f = dest / name
                    if f.is_file():
                        yield f, str(f.relative_to(root))
                reason = "CMake build objects (cache and CTest logs retained)"
            if reason:
                omissions.append((str(dest.relative_to(root)) + "/", reason))
                children.remove(child)
        for name in sorted(names):
            f = path / name
            if not f.is_file() or f.is_symlink():
                continue
            reason = None
            if name in {"O.bin", "G.bin"} and (path / "manifest").is_file():
                reason = "derived feature cache; manifest, source records and raw inputs retained"
            elif name.endswith((".pyc", ".o", ".a", ".so")) or ".so." in name:
                reason = "build object"
            elif name.endswith((".tar.gz", ".tgz")) and rel.parts[:1] != ("downloads",):
                reason = "distribution or evidence archive"
            if reason:
                omissions.append((str(f.relative_to(root)), reason))
            else:
                yield f, str(f.relative_to(root))


def tsv(header, rows):
    s = io.StringIO()
    w = csv.writer(s, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    return s.getvalue().encode()


def phase_state(names, captured):
    required = list(MANDATORY)
    missing = []
    pairs = {}
    for case in ("medium", "wide"):
        target = Path(captured.get(f"paired-{case}/latest", "").strip()).name
        pre = f"paired-{case}/{target}/work"
        pair = []
        for i in range(3):
            for arm in ("uniform", "staged"):
                key = f"{pre}/{i}-{arm}/exit"
                required.append(key)
                pair.append(
                    int(captured[key].strip())
                    if captured.get(key, "").strip().isdigit()
                    else None
                )
        pairs[case] = {
            "attempt": target,
            "exit": pair,
            "terminal": all(s is not None for s in pair),
        }
    for n in (1, 2, 3):
        required.extend(
            f"audit-{n}/{f}"
            for f in (
                "release-tests.log",
                "asan-tests.log",
                "tsan-tests.log",
                "mem-tests.log",
                "controls/summary.tsv",
                "lifetime.tsv",
                "valgrind-lifetime.log",
            )
        )
    missing.extend(f for f in required if f not in names)
    unverified = []
    for n in (1, 2, 3):
        for mode in ("release", "asan", "tsan", "mem"):
            key = f"audit-{n}/{mode}-tests.log"
            if key in names and "% tests passed" not in captured.get(key, ""):
                unverified.append(key)
    detectors = {}
    for n in (1, 2, 3):
        bd = f"audit-{n}"
        life = list(
            csv.DictReader(
                io.StringIO(captured.get(bd + "/lifetime.tsv", "")), delimiter="\t"
            )
        )
        cycles = (
            int(life[-1]["iteration"])
            if life and life[-1].get("iteration", "").isdigit()
            else 0
        )
        controls = list(
            csv.DictReader(
                io.StringIO(captured.get(bd + "/controls/summary.tsv", "")),
                delimiter="\t",
            )
        )
        finished = [x for x in controls if x.get("actual_exit", "").isdigit()]
        mem = re.search(
            r"ERROR SUMMARY: (\d+) errors?",
            captured.get(bd + "/valgrind-lifetime.log", ""),
        )
        detectors[bd] = dict(
            cycles=cycles,
            controls=len(finished),
            controls_matching=sum(
                x["expected_exit"] == x["actual_exit"] for x in finished
            ),
            memcheck_errors=int(mem[1]) if mem else None,
        )
        for done, name in [
            (cycles == 1000, "lifetime.tsv"),
            (len(finished) == 6, "controls/summary.tsv"),
            (mem is not None, "valgrind-lifetime.log"),
        ]:
            if not done and bd + "/" + name in names:
                unverified.append(bd + "/" + name)
    for case in pairs:
        if pairs[case]["attempt"]:
            pre = "paired-" + case + "/" + pairs[case]["attempt"] + "/work"
            for suffix in ("config.json", "inputs.tsv", "runs.tsv", "overlap.tsv"):
                if pre + "/" + suffix not in names:
                    missing.append(pre + "/" + suffix)
    return {
        "pairs": pairs,
        "detectors": detectors,
        "required_files_missing": missing,
        "test_logs_without_terminal_summary": unverified,
    }


def metadata(tf, name, contents):
    info = tarfile.TarInfo(name)
    info.size = len(contents)
    info.mode = 0o644
    tf.addfile(info, io.BytesIO(contents))


def additional(cpp):
    # All of these are explicit inputs or reproduction sources, never earlier run outcomes.
    for f in sorted((cpp / "tools").glob("v046*")):
        if f.is_file():
            yield f, "reproduction/" + str(f.relative_to(cpp))
    for f in sorted((cpp / "validation/v046/reproduction").rglob("*")):
        if f.is_file():
            yield (
                f,
                "reproduction/"
                + str(f.relative_to(cpp / "validation/v046/reproduction")),
            )
    for f in (
        "validation/v043/batch.sh",
        "validation/v043/lifetime.sh",
        "tools/nearpd_official.R",
        "tools/v044_selection.py",
        "tools/pcg_scale.py",
        "tools/debug/v046_control.cpp",
        "tools/v045_setup_check.cpp",
        "tools/nearpd_compare.py",
        "tools/clean-smoke.sh",
        "tools/package.sh",
        "tools/debug/controls.sh",
        "tools/debug/memcheck_ctest.py",
    ):
        path = cpp / f
        if path.exists():
            yield path, "reproduction/" + f
    for base, name in (
        (cpp / "runs/v045/official-input/example.zip", "external-inputs/example.zip"),
        (cpp / "runs/v045/before/setup", "external-inputs/pedigree-setup"),
        (cpp / "runs/pcg/wide150/A-150000-50000-9/cache", "external-inputs/wide-cache"),
    ):
        if base.is_file():
            yield base, name
        elif base.is_dir():
            fields = (
                ("manifest", "sources.tsv", "G.shape", "O.shape")
                if "wide" in name
                else ("P-founder-control", "P-one-per-pair", "P-full-litters", "S", "O")
            )
            for f in fields:
                if (base / f).is_file():
                    yield base / f, name + "/" + f


def archive(root, output, mode, cpp):
    root = root.resolve()
    output = output.resolve()
    if not (root / "base/ctest.log").is_file():
        raise ValueError(f"missing fresh baseline under {root}")
    output.parent.mkdir(parents=True, exist_ok=True)
    manifest = []
    captured = {}
    omissions = []
    links = {}
    names = set()
    stamp = datetime.datetime.now(datetime.timezone.utc).isoformat()
    with tempfile.NamedTemporaryFile(
        dir=output.parent, prefix=".fsblup-evidence-", suffix=".tmp"
    ) as tmp:
        with tarfile.open(fileobj=tmp, mode="w:gz", compresslevel=2) as tf:
            for source, name in itertools.chain(
                file_list(root, omissions), additional(cpp)
            ):
                if (
                    source == output
                    or source.name.startswith(".fsblup-evidence-")
                    or name in names
                ):
                    continue
                try:
                    f, sha, size, file_mode = payload(source)
                except (FileNotFoundError, OSError) as exc:
                    if mode == "final":
                        raise
                    omissions.append((name, str(exc)))
                    continue
                with f:
                    if f.read(4) == b"\x7fELF":
                        omissions.append((name, "compiled executable; SHA-256 " + sha))
                        continue
                    f.seek(0)
                    if (
                        name.startswith("paired-")
                        and name.endswith(("/latest", "/exit"))
                    ) or (
                        name.startswith("audit-")
                        and name.endswith(
                            (
                                "-tests.log",
                                "/lifetime.tsv",
                                "/controls/summary.tsv",
                                "/valgrind-lifetime.log",
                            )
                        )
                    ):
                        captured[name] = f.read().decode(errors="replace")
                        f.seek(0)
                    info = tarfile.TarInfo(name)
                    info.mode = 0o755 if file_mode & 0o111 else 0o644
                    first = links.setdefault((sha, info.mode), name)
                    if first == name:
                        info.size = size
                        tf.addfile(info, f)
                    else:
                        info.type = tarfile.LNKTYPE
                        info.linkname = first
                        tf.addfile(info)
                manifest.append((name, size, sha, first))
                names.add(name)
            state = phase_state(names, captured)
            state.update(
                mode=mode,
                started_UTC=stamp,
                finished_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                files=len(manifest),
                rules="Content duplicates reference their first identical tar member. CMake caches and test logs retained; generated feature blobs omitted.",
            )
            if mode == "final" and (
                state["required_files_missing"]
                or state["test_logs_without_terminal_summary"]
            ):
                raise ValueError(
                    "nonterminal evidence: " + json.dumps(state, ensure_ascii=False)
                )
            metadata(
                tf,
                "EVIDENCE/manifest.tsv",
                tsv(["path", "bytes", "sha256", "payload_member"], manifest),
            )
            metadata(tf, "EVIDENCE/omissions.tsv", tsv(["path", "reason"], omissions))
            metadata(
                tf,
                "EVIDENCE/state.json",
                json.dumps(state, indent=2, ensure_ascii=False).encode(),
            )
        tmp.flush()
        with open(tmp.name, "rb") as raw:
            sha = digest(raw)
        # Prepare both files before acquiring the publication lock. Readers
        # validate one opened archive descriptor for its entire lifetime.
        checksum = output.with_name(output.name + ".sha256")
        with tempfile.NamedTemporaryFile(
            dir=output.parent, mode="w", prefix=".fsblup-evidence-"
        ) as receipt:
            receipt.write(f"{sha}  {output.name}\n")
            receipt.flush()
            lock_path = output.with_name(".fsblup-evidence-" + output.name + ".lock")
            with lock_path.open("ab") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                pending_archive = Path(tmp.name + ".publish")
                pending_checksum = Path(receipt.name + ".publish")
                try:
                    os.link(tmp.name, pending_archive)
                    os.link(receipt.name, pending_checksum)
                    os.replace(pending_archive, output)
                    os.replace(pending_checksum, checksum)
                finally:
                    pending_archive.unlink(missing_ok=True)
                    pending_checksum.unlink(missing_ok=True)
    print(json.dumps(state, indent=2))


def verify(path):
    with path.open("rb") as raw:
        outer = path.with_name(path.name + ".sha256").read_text().split()[0]
        if digest(raw) != outer:
            raise ValueError("archive SHA-256 mismatch")
        raw.seek(0)
        seen = {}
        state = None
        manifest = None
        with tarfile.open(fileobj=raw, mode="r|gz") as tf:
            for member in tf:
                if member.name.startswith("EVIDENCE/"):
                    if member.name == "EVIDENCE/state.json":
                        state = json.load(tf.extractfile(member))
                    elif member.name == "EVIDENCE/manifest.tsv":
                        manifest = list(
                            csv.DictReader(
                                io.StringIO(tf.extractfile(member).read().decode()),
                                delimiter="\t",
                            )
                        )
                    continue
                if member.islnk():
                    seen[member.name] = (*seen[member.linkname][:2], member.linkname)
                elif member.isfile():
                    seen[member.name] = (
                        member.size,
                        digest(tf.extractfile(member)),
                        member.name,
                    )
                else:
                    raise ValueError("unexpected member " + member.name)
    if (
        manifest is None
        or state is None
        or state["files"] != len(manifest)
        or len(manifest) != len(seen)
    ):
        raise ValueError("incomplete archive manifest or state")
    for entry in manifest:
        path = entry["path"]
        if seen.get(path) != (
            int(entry["bytes"]),
            entry["sha256"],
            entry["payload_member"],
        ):
            raise ValueError("incorrect content or hard link: " + path)
    if not {"base/ctest.log", "environment.txt"} <= seen.keys():
        raise ValueError("missing run baseline")
    print(f"{len(seen)} verified evidence members ({state['mode']})")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    c = sub.add_parser("create")
    c.add_argument("runs", type=Path)
    c.add_argument("archive", type=Path)
    c.add_argument("--mode", choices=["final", "snapshot"], default="final")
    c.add_argument("--cpp", type=Path, default=Path(__file__).resolve().parents[1])
    v = sub.add_parser("verify")
    v.add_argument("archive", type=Path)
    a = p.parse_args()
    if a.action == "create":
        archive(a.runs, a.archive, a.mode, a.cpp)
    else:
        verify(a.archive)
