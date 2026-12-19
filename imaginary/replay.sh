#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
echo "Outputs in $work"
"${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -pedantic xy.cpp -o "$work/xy"
"$work/xy" | tee "$work/run.csv"
"${PYTHON:-python3}" -B verify.py "$work/run.csv" | tee "$work/checks.txt"
