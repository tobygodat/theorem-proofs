#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while test ! -f runs/planted71113/COMPLETE; do test ! -f WITNESS.txt || exit 0; sleep 3; done
python3 tradeoff36.py tradeSmall 10001000000000000000001 4000000000000000000000000 --aligned 2 1 > tradeSmall.log
python3 tradeoff36.py tradeFine 4000000000000000000000001 80000000000000000000000000 --aligned 2 1 --fine > tradeFine.log
