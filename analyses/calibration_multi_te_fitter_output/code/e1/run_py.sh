#!/bin/bash
# Runs a script of this folder with the reference environment (AMICO 2.1.1), CPU only, nice 10, 2 threads.
unset VIRTUAL_ENV
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 CUDA_VISIBLE_DEVICES=
cd "$(dirname "$0")"
exec nice -n 10 <repo>/envs/reference/.venv/bin/python -I -B "$@"
