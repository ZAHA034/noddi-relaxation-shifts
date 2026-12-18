#!/bin/bash
# usage: code/B/run.sh <script.py> [args]   (the environment of the shared rules; run from anywhere)
unset VIRTUAL_ENV
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
s="$1"; shift
exec nice -n 15 <repo>/envs/reference/.venv/bin/python -I -B "$HERE/$s" "$@"
