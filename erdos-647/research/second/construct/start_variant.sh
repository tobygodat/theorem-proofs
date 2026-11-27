#!/bin/sh
set -eu
while test ! -f runs/collision2/64-16-30070.log; do sleep 2; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PACK_THROUGH=137 SIEVE_BINARY=generic_variant
exec python3 multi_hunt.py variants0 0 16 10001000000000000000001 3200000000000000000000000 --variant --keep 65536 > variants0.log
