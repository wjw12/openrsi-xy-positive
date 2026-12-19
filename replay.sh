#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
bash imaginary/replay.sh
(
    cd density
    out=$(mktemp -d)
    echo "Density outputs in $out"
    python3 -B check.py
    sh run.sh "$out"
    python3 -B summary.py "$out"
    python3 -B ladder.py "$out"
)
bash controls/run.sh
