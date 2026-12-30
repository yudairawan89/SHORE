#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared solver.cpp -o solver.so
python reproduce.py "$@"
