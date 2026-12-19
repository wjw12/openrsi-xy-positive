#!/bin/sh
set -eu
mkdir -p "$1"
out=$1
g++ -std=c++17 -O3 -Wall -Wextra -pedantic xy.cpp -o "$out/xy"
for L in 8 16 32 64 96 128
do
    V=$((L*L*L))
    N=$(((8000000+V-1)/V))
    if [ "$N" -lt 64 ]; then N=64; fi
    "$out/xy" "$L" "$N" "$((18192000+L))" > "$out/L$L.csv"
done
