#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
for p in scan40-13 match40-13 high40; do
    g++ -O3 -std=c++20 -march=native -fopenmp "$p.cpp" -o "$p"
done
./scan40-13 13
./match40-13 13 11
./high40 12
./high40 13
