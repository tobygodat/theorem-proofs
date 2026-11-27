#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while test ! -f runs/supplement0/COMPLETE; do test ! -f WITNESS.txt || exit 0; sleep 3; done
python3 mixed_hunt.py mixedLower3 10001000000000000000001 1000000000000000000000000 --factors 3 > mixedLower3.log
python3 mixed_hunt.py mixedLower45 10001000000000000000001 40000000000000000000000000 --factors 5 4 > mixedLower45.log
python3 mixed_hunt.py mixed0 800000000000000000000000001 3800000000000000000000000000 --factors 7 6 5 > mixed0.log
python3 extended_exact_hunt.py larger41 1 3000000000000000000000000001 13000000000000000000000000000 > larger41.log
python3 mixed_hunt.py mixed1 3800000000000000000000000001 70000000000000000000000000000 --factors 7 6 > mixed1.log
python3 extended_exact_hunt.py larger43 2 13000000000000000000000000001 110000000000000000000000000000 > larger43.log
python3 extended_exact_hunt.py larger47 3 110000000000000000000000000001 510000000000000000000000000000 > larger47.log
