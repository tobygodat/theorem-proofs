#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while test ! -f runs/tradeFine/COMPLETE; do test ! -f WITNESS.txt || exit 0; sleep 3; done
python3 trade1536.py trade1536 10001000000000000000001 4000000000000000000000000 --low-prime 257 --high-prime 32749 --aligned 1 > trade1536.log
