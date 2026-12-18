#!/bin/bash
# AMICO fits of all variants, 2 series in parallel x 4 threads (= 8 threads), nice 10, CPU only.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NF_AMICO_THREADS=4 PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=
PY=<repo>/envs/reference/.venv/bin/python
for sub in sub-01 sub-02 sub-03; do for s in TE62 TE72 TE82 TE92 TE102 TE112 TE122 TE132 TE62R2 TE132R2; do echo "$sub $s"; done; done | \
  xargs -P 2 -L 1 bash -c 'nice -n 10 '"$PY"' -B fit_series.py $0 $1 raw kb_L1 m2_L1 kb_L1_E1 kb_L4 kb_L1_s08 kb_L1_s125 > ../wk/log_fit_$0_$1.txt 2>&1 || echo FAIL $0 $1'
echo done
