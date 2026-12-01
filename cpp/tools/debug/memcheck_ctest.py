"""Wrap only the native executables in a generated CTest registry with Memcheck."""

import argparse
from pathlib import Path
import os
import re
import shlex
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    build = args.build.resolve()
    config = (build / "CTestTestfile.cmake").read_text()
    # Include new native helpers passed as Python test arguments as well as
    # direct CTest programs. Never instrument the Python interpreter.
    binaries = {Path(path) for path in re.findall(r'"([^"\n]+)"', config)
                if Path(path).parent == build and os.access(path, os.X_OK)
                and Path(path).is_file()}
    assert build / "fsblup" in binaries
    for exe in sorted(binaries):
        name = exe.name
        wrapper = out / name
        # Keep Valgrind diagnostics on a pipe/stderr during RLIMIT_FSIZE tests.
        # A sentinel prevents an expected application rejection from masking a
        # Memcheck error even when the Python test only checks nonzero status.
        wrapper.write_text(
            "#!/bin/sh\nvalgrind --quiet --vgdb=no --tool=memcheck --leak-check=full "
            "--show-leak-kinds=all --errors-for-leak-kinds=definite,indirect "
            "--track-origins=yes --error-exitcode=99 "
            + shlex.quote(str(exe))
            + ' "$@"\nrc=$?\nif [ "$rc" = 99 ]; then touch '
            + shlex.quote(str(out / "memcheck-error"))
            + '; fi\nexit "$rc"\n'
        )
        wrapper.chmod(0o755)
        assert str(exe) in config, name
        config = config.replace('"' + str(exe) + '"', '"' + str(wrapper) + '"')
    (out / "CTestTestfile.cmake").write_text(config)
    subprocess.run(
        ["ctest", "--test-dir", str(out), "--parallel",
         os.environ.get("CTEST_PARALLEL_LEVEL", "2"), "--output-on-failure"],
        check=True,
    )
    if (out / "memcheck-error").exists():
        raise RuntimeError("Memcheck reported errors in a subprocess")


if __name__ == "__main__":
    main()
