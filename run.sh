#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 -B controls.py
python3 -B independent.py
python3 -B search.py
