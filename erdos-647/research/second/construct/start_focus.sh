#!/bin/sh
set -eu
while test ! -f runs/wide0/11-16-22440.log; do sleep 2; done
for pack in 0 71 137 251; do
    PACK_THROUGH=$pack /usr/bin/time -p ./generic 401 12007 12 16 profiles/p200-0-16.txt < bench.rows > bench-prof-$pack.hits 2> bench-prof-$pack.log
done
export PACK_THROUGH=137 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec python3 multi_hunt.py profile0 12 36 10001000000000000000001 1800000000000000000000000 --keep 32768 --profile .20 > profile0.log
