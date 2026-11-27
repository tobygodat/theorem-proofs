#!/bin/sh
set -eu
while test ! -f runs/profile0/35-16-30087.log; do sleep 2; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PACK_THROUGH=137 SIEVE_BINARY=collision_fast ALLOW_COLLISIONS=1 COLLISION_BOUND=251
exec python3 multi_hunt.py collision2 36 65 10001000000000000000001 2000000000000000000000000 --keep 32768 > collision2.log
