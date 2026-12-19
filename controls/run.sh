#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
echo "Control outputs in $work"
python3 openref.py > "$work/openref.cpp"
g++ -O3 -std=c++17 "$work/openref.cpp" -o "$work/openref"
"$work/openref" | tee "$work/opendata"
g++ -O3 -std=c++17 spinref.cpp -o "$work/spinref"
"$work/spinref" | tee "$work/spindata"
