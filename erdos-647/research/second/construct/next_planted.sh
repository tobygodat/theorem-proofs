#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while test ! -f runs/larger47/COMPLETE; do test ! -f WITNESS.txt || exit 0; sleep 3; done
python3 planted_hunt.py planted7 10001000000000000000001 1000000000000000000000000 --heads 7 --aligned 1 --bound 127 > planted7.log
python3 planted_hunt.py planted711 10001000000000000000001 2000000000000000000000000 --heads 7 11 --aligned 1 --bound 127 > planted711.log
python3 planted_hunt.py planted71113 10001000000000000000001 10000000000000000000000000 --heads 7 11 13 --aligned 1 --bound 97 > planted71113.log
