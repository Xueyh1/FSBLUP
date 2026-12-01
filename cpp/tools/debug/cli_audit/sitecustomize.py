"""Record the CLI children of Python CTest fixtures during an explicit audit run."""

import json
import os
from pathlib import Path
import subprocess
import sys

destination = os.environ.get("FSBLUP_CTEST_LEDGER")
if destination:
    real_run = subprocess.run

    def record(args, rc, stderr, cwd):
        if (
            not isinstance(args, (list, tuple))
            or not args
            or Path(args[0]).name != "fsblup"
        ):
            return
        text = stderr.decode(errors="replace") if isinstance(stderr, bytes) else stderr
        entry = dict(
            fixture=sys.argv[0],
            cwd=str(cwd or Path.cwd()),
            argv=[os.fsdecode(arg) for arg in args],
            exit=rc,
            stderr=text if rc else None,
        )
        path = Path(destination) / f"{os.getpid()}.jsonl"
        with path.open("a") as stream:
            stream.write(json.dumps(entry, ensure_ascii=False) + "\n")

    def audited_run(*args, **kwargs):
        invocation = args[0] if args else kwargs.get("args")
        try:
            result = real_run(*args, **kwargs)
        except subprocess.CalledProcessError as exc:
            record(invocation, exc.returncode, exc.stderr, kwargs.get("cwd"))
            raise
        record(invocation, result.returncode, result.stderr, kwargs.get("cwd"))
        return result

    subprocess.run = audited_run
