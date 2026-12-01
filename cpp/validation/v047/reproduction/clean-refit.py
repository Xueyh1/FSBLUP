"""Replay a failed-then-recovered CV deployment with only the packaged ELF in UBI 9."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "ubi9", "inputs", "host_fit", "out"):
        cli.add_argument(key, type=Path)
    a = cli.parse_args()
    d = a.out.resolve()
    d.mkdir()
    original = json.loads(a.host_fit.with_suffix(".command.json").read_text())
    with tempfile.TemporaryDirectory() as stage:
        subprocess.run(["tar", "-xf", a.archive, "-C", stage], check=True)
        release, = Path(stage).glob("fsblup-*")
        ns = ["bwrap", "--unshare-all", "--die-with-parent", "--clearenv",
              "--setenv", "PATH", "/usr/bin:/bin", "--setenv", "OPENBLAS_NUM_THREADS", "1",
              "--setenv", "OMP_NUM_THREADS", "1", "--ro-bind", a.ubi9.resolve(), "/",
              "--proc", "/proc", "--dev", "/dev", "--ro-bind", release, "/opt",
              "--ro-bind", a.inputs.resolve(), "/srv", "--bind", d, "/mnt"]
        subprocess.run([*ns,"/bin/sh","-ec","test ! -e /usr/bin/R && ! command -v Rscript && getconf GNU_LIBC_VERSION && /opt/bin/fsblup --version"],check=True)
        results = []
        for name, caps in [("recovered", []),("denied",["--total-matvec-budget","1"])]:
            cmd = ["/opt/bin/fsblup",*original[1:],*caps]
            for key, val in [("--cache","/srv/cache"),("--pheno","/srv/y"),
                             ("--folds-file","/srv/fold-91"),("--out","/mnt/"+name)]:
                cmd[cmd.index(key)+1] = val
            (d/(name+".command.json")).write_text(json.dumps(cmd)+"\n")
            with (d/(name+".log")).open("w") as out:
                code = subprocess.run([*ns,*cmd],stdout=out,stderr=subprocess.STDOUT).returncode
            fit = d/name
            if name == "recovered":
                assert code == 0
                assert (fit/"predictions.tsv").read_bytes()==(a.host_fit/"predictions.tsv").read_bytes()
                attempts = rows(fit/"final_attempts.tsv")
                assert [row["initial_probes"] for row in attempts]==["8","16"]
                assert attempts[0]["failure_kind"]=="reml_iteration_limit"
                results.append([name,code,len(attempts),rows(fit/"deployment.tsv")[0]["prediction_validated"],
                                hashlib.sha256((fit/"predictions.tsv").read_bytes()).hexdigest()])
            else:
                assert code != 0 and not (fit/"predictions.tsv").exists()
                assert "budget" in (fit/"failure.txt").read_text()
                results.append([name,code,0,0,""])
        with (d/"receipt.tsv").open("x") as out:
            w=csv.writer(out,delimiter="\t",lineterminator="\n")
            w.writerow(["case","exit","final_attempts","prediction_validated","prediction_sha256"])
            w.writerows(results)


if __name__ == "__main__":
    main()
