#!/bin/sh
# This script was created by sbatch --wrap.

set -eu; python3 tools/v046_archive.py create '/storage2/xueyh/TempWork/20261126_fsblup_cpp/FSBLUP/cpp/runs/v046' '/storage2/xueyh/TempWork/20261126_fsblup_cpp/FSBLUP/cpp/dist/fsblup-0.4.6-validation-snapshot.tar.gz' --mode snapshot; python3 tools/v046_archive.py verify '/storage2/xueyh/TempWork/20261126_fsblup_cpp/FSBLUP/cpp/dist/fsblup-0.4.6-validation-snapshot.tar.gz'
