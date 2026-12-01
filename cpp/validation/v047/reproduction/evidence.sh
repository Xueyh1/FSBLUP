#!/bin/bash
# Archive the run receipts, scientific outputs and commands, including failures.
set -euo pipefail
runs=$(realpath "${1:?run root}"); dest=$(realpath -m "${2:?new tar.gz outside run root}")
test ! -e "$dest"
mkdir -p "$(dirname "$dest")"
tmp=$(mktemp -d "$(dirname "$dest")/.evidence.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
cd "$runs"
python3 - "$tmp/list" <<'PY'
import os,sys
from pathlib import Path
ignored={".git",".deps","__pycache__","third_party","CMakeFiles","renv","Rlib","lib","dist","src","tests","tools","cpp","validation"}
with open(sys.argv[1],"wb") as out:
 for root, dirs, files in os.walk("."):
    dirs[:]=sorted(d for d in dirs if d not in ignored and not Path(root,d).is_symlink())
    for f in sorted(files):
        p=Path(root,f)
        if p.is_symlink() or not p.is_file() or any(s.startswith(".nfs") for s in p.parts):
            continue
        if f in ("G.bin","O.bin","Makefile","cmake_install.cmake") or f.endswith((".o",".a",".so",".tar.gz",".pyc")):
            continue
        with p.open("rb") as source:
            if source.read(4)==b"\x7fELF":
                continue
        out.write(os.fsencode(p)+b"\0")
PY
xargs -0 -r sha256sum -- <"$tmp/list" >"$tmp/SHA256SUMS"
tar --hard-dereference -czf "$tmp/result.tar.gz" --null -T "$tmp/list" -C "$tmp" SHA256SUMS
# Force a full decode and compare the archived bytes with the file receipt.
python3 - "$tmp/result.tar.gz" "$tmp/SHA256SUMS" <<'PY'
import hashlib,sys,tarfile
from pathlib import Path
sums={line[66:]:line[:64] for line in Path(sys.argv[2]).read_text().splitlines()}
with tarfile.open(sys.argv[1],"r|gz") as archive:
 for m in archive:
    if m.name=="SHA256SUMS":
        assert archive.extractfile(m).read()==Path(sys.argv[2]).read_bytes()
        continue
    h=hashlib.sha256()
    with archive.extractfile(m) as f:
        for data in iter(lambda:f.read(1<<20),b""): h.update(data)
    assert h.hexdigest()==sums.pop(m.name), m.name
assert not sums
PY
mv "$tmp/result.tar.gz" "$dest"
(cd "$(dirname "$dest")" && sha256sum "$(basename "$dest")" >"$(basename "$dest").sha256")
