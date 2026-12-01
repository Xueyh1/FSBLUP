#!/bin/bash
set -eu
r="$PWD/runs/v046/audit-$1"
bash validation/v043/batch.sh "$r" "$2"
bash validation/v043/lifetime.sh "$r"
