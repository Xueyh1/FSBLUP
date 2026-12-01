"""Rebuild only the lifetime fixture after a test-only fix. Keep the tested ELF immutable."""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess


def sha(path):
    with path.open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1<<20), b""):
            h.update(block)
        return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("original",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("test_revision")
    p.add_argument("mode",choices=("release","asan","tsan","lsan","memcheck"))
    a=p.parse_args()
    d=a.directory.resolve(); d.mkdir()
    orig=a.original.resolve()
    old=orig/"build"; build=d/"build"; build.mkdir()
    target="trait_group_test"
    repo=Path(subprocess.check_output(["git","rev-parse","--show-toplevel"],text=True).strip())
    prod=(orig/"source.sha").read_text().strip()
    subprocess.run(["git","-C",repo,"diff","--exit-code",prod,a.test_revision,"--","cpp/src","cpp/CMakeLists.txt"],check=True)
    f=d/"trait_groups.cpp"
    f.write_bytes(subprocess.check_output(["git","-C",repo,"show",f"{a.test_revision}:cpp/tests/trait_groups.cpp"]))
    (d/"test-source.sha").write_text(a.test_revision+"\n")
    shutil.copyfile(orig/"source.sha",d/"application-source.sha")
    (d/"source.sha").write_text(a.test_revision+"\n")
    compiler_files=old/"CMakeFiles"/(target+".dir")
    flags=(compiler_files/"flags.make").read_text()
    link=shlex.split((compiler_files/"link.txt").read_text())
    obj=build/"trait_groups.o"
    binary=build/target
    compile=[link[0]]
    for key in ("CXX_DEFINES","CXX_INCLUDES","CXX_FLAGS"):
        compile.extend(shlex.split(re.search(r"^"+key+r" = (.*)$",flags,re.M).group(1)))
    compile+=["-c",str(f),"-o",str(obj)]
    link=[str(obj) if v.endswith("/trait_groups.cpp.o") else str(binary) if v==target
          else "--dependency-file="+str(d/"link.d") if v.startswith("--dependency-file=") else v for v in link]
    (d/"compile.sh").write_text(shlex.join(compile)+"\n"+shlex.join(link)+"\n")
    subprocess.run(compile,check=True,cwd=old)
    subprocess.run(link,check=True,cwd=old)
    cfg=(old/"CTestTestfile.cmake").read_text()
    natives={Path(v) for v in re.findall(r'"([^"\n]+)"',cfg)
             if Path(v).parent==old and Path(v).is_file() and os.access(v,os.X_OK)}
    assert old/target in natives
    for path in natives:
        dest=build/path.name
        if path.name!=target:
            dest.symlink_to(path)
        cfg=cfg.replace('"'+str(path)+'"','"'+str(dest)+'"')
    (build/"CTestTestfile.cmake").write_text(cfg)
    (build/"CMakeCache.txt").symlink_to(old/"CMakeCache.txt")
    (build/"CMakeFiles").symlink_to(old/"CMakeFiles")
    (d/"elf.sha256").write_text(sha(build/"fsblup")+"  "+str(build/"fsblup")+"\n")
    assert sha(build/"fsblup")== (orig/"elf.sha256").read_text().split()[0]
    (d/"fixture.sha256").write_text(sha(old/target)+"  original\n"+sha(binary)+"  revised\n"+sha(f)+"  fixture_source\n")
    with (d/"slurm.log").open("w") as out:
        for cmd in (["hostname"],["taskset","-pc",str(os.getpid())],["scontrol","show","job",os.environ["SLURM_JOB_ID"]]):
            subprocess.run(cmd,stdout=out,check=True)
    ledger=d/"cli-exits";ledger.mkdir()
    src=orig/"cpp"
    env={**os.environ, "OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
         "CTEST_PARALLEL_LEVEL":os.environ.get("SLURM_CPUS_PER_TASK","2"),
         "PYTHONPATH":str(src/"tools/debug/cli_audit"),"FSBLUP_CTEST_LEDGER":str(ledger)}
    if a.mode == "asan":
        env.update(ASAN_OPTIONS="detect_leaks=1:halt_on_error=1", UBSAN_OPTIONS="halt_on_error=1")
    if a.mode == "tsan":
        env["TSAN_OPTIONS"]="halt_on_error=1"
    if a.mode == "lsan":
        env["LSAN_OPTIONS"]="detect_leaks=1:exitcode=23"
    cmd=["ctest","--test-dir",build,"--output-on-failure"]
    if a.mode=="memcheck":
        cmd=["python3",src/"tools/debug/memcheck_ctest.py",build,d/"memcheck"]
    with (d/"ctest.log").open("w") as log:
        rc=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
    (d/"ctest.exit").write_text(str(rc)+"\n")
    raise SystemExit(rc)


if __name__=="__main__":
    main()
