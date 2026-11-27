# Construction with fourteen compulsory primes

A candidate on each admissible branch must have prime cofactors at thirteen fixed shifts and at one of 16, 56 or 120. The search scores the other shifts before selecting its CRT progressions. Every candidate passing all fourteen probable-prime tests goes directly to the full divisor-count checker. Its output records every violating shift through the exact maximum of the divisor function up to the candidate. The convention at zero supplies the endpoint.

The first score fixes the small-prime parts and estimates the number of prime factors in each remaining cofactor using generalized Buchstab functions. It sums negative log survival estimates over shifts through 1024. The sieve filters do not require this probabilistic assumption. The ranking treats a prime power at its fixed modulus exponent as capped. Contributions from different shifts and from unprescribed larger primes can be dependent. The second score estimates the marginal effect of each larger-prime residue from 41 through 251.

From this directory on macOS with Metal, Homebrew GMP and Python with NumPy, run the following commands. The independent short-progression check also tests the previously known fourteen-prime example. The full certificate checker uses Python's standard library.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
clang++ -O3 -std=c++17 -fobjc-arc -I/opt/homebrew/opt/gmp/include generic.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o generic
python3 design.py > design.json
python3 lift_design.py > lifts-summary.txt
python3 prepare.py 0 12 > grids0.log
python3 independent.py
PACK_THROUGH=137 python3 independent.py
python3 control.py --pairs 32
python3 high_control.py --pairs 36
python3 multi_hunt.py narrow0 0 12 10001000000000000000001 400000000000000000000000
python3 multi_hunt.py wide0 0 12 400000000000000000000001 2000000000000000000000000 --keep 24576
python3 profiles.py 0 12 --retention .20 .05
python3 prepare.py 12 36 --keep 32768
python3 profiles.py 12 36 --retention .20
python3 verify14.py runs/*/fourteen-*.json
```

The rank slices in the multi-branch runs omit the part of the eight- and sixteen-thousand class CPU runs and 120,000-class GPU run already searched up to the same bound. Recreate those unfiltered shift-16 runs with the following commands.

```sh
clang++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include scan.cpp -L/opt/homebrew/opt/gmp/lib -lgmp -o scan
clang++ -O3 -std=c++17 -fobjc-arc -I/opt/homebrew/opt/gmp/include gpu_scan.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o gpu_scan
python3 hunt.py core0 0 4096 10001000000000000000001 2500000000000000000000000 --chunk 16 --cutoff 2003 --dense 251 --emit 12
python3 hunt.py core1 4096 16384 10001000000000000000001 2500000000000000000000000 --chunk 48 --cutoff 2003 --dense 251 --emit 12
python3 gpu_hunt.py g0 0 120000 10001000000000000000001 5000000000000000000000000 --skip-early
```

See the machine-readable per-batch counts in `runs` and the full integer certificates matching `runs/*/fourteen-*.json`. Each certificate can be replayed with `python3 ../../construction/whole.py --check FILE`. A positive divisor excess or a positive failure count rules a candidate out.

## High-prime search and proved rejections

The comparison with the known fourteen-prime point and all subsequently found tuples is in `verified14.jsonl`. The two controls compare ranked and randomly selected actual integers using complete certificates in their corresponding gzip archives. The high-prime score seeks low predicted loss through shift 768 on candidates whose fourteen compulsory shifts are free of primes from 41 through 251. Each of 36 blocks contains 2,294 to 2,584 such candidates. Taking the best shortlisted score gave an average 34.67 later failures, against 36.47 under uniform selection from the same blocks. The paired difference averaged 1.81 with sample standard deviation 7.45.

```sh
PACK_THROUGH=137 python3 multi_hunt.py profile0 12 36 10001000000000000000001 1800000000000000000000000 --keep 32768 --profile .20
clang++ -O3 -std=c++17 -fobjc-arc -I/opt/homebrew/opt/gmp/include collision.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o collision
PACK_THROUGH=137 python3 independent.py --collision
PACK_THROUGH=137 ALLOW_COLLISIONS=2 python3 independent.py --collision --profile
python3 collisions.py
```

The rigorous collision bound and its proof are in `COLLISIONS.md`. It uses each progression's actual divisor gcd. The direct independent comparison and its output are in `independent.py` and the `independent-*.log` files.

## Subsequent construction runs

The runs used Python 3.14.9, NumPy 2.5.4, Apple clang 21.0.0 and an Apple M5 Pro. The programs use Metal to sieve and GMP to shortlist. The full integer certificates and their recursive primality checks use Python's standard library. Set the working directory to this folder for the Metal source loader.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for entry in generic:generic_variant collision:collision_fast wide:wide adic:adic_scan; do
    name=${entry%:*}
    output=${entry#*:}
    clang++ -O3 -std=c++17 -fobjc-arc -I/opt/homebrew/opt/gmp/include "$name.mm" -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o "$output"
done
clang++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include tailrank.cpp -L/opt/homebrew/opt/gmp/lib -lgmp -o tailrank
clang++ -O3 -std=c++17 check_classes.cpp -o check_classes
python3 -c "from design import rough_model; rough_model()[0].tofile('cdf.bin')"
python3 prepare.py 36 65 --keep 32768
PACK_THROUGH=137 SIEVE_BINARY=collision_fast COLLISION_BOUND=251 ALLOW_COLLISIONS=1 python3 multi_hunt.py collision2 36 65 10001000000000000000001 2000000000000000000000000 --keep 32768
python3 fine.py 0 12 --keep 196608
python3 fine_check.py
python3 variants.py --end 16
python3 support_search.py
python3 deep_lifts.py
python3 aligned.py
PACK_THROUGH=137 SIEVE_BINARY=generic_variant python3 multi_hunt.py variants0 0 16 10001000000000000000001 3200000000000000000000000 --variant --keep 65536
python3 next_gpu.py
python3 extended.py
SIEVE_BINARY=wide PACK_THROUGH=251 python3 independent.py --extended
python3 extended_hunt.py extended0 20000000000000000000000001 200000000000000000000000000
python3 averaged.py
SIEVE_BINARY=adic_scan PACK_THROUGH=251 python3 independent.py --variant 61 --adic
PACK_THROUGH=251 SIEVE_BINARY=adic_scan python3 multi_hunt.py low0 61 62 10001000000000000000001 60000000000000000000000 --variant --adic --keep 262144 --emit 14 --early 401 --deep 30011
python3 disjoint.py 65 90
PACK_THROUGH=251 SIEVE_BINARY=generic_variant python3 multi_hunt.py disjointLow 165 190 10001000000000000000001 2000000000000000000000000 --variant --emit 14 --early 401 --deep 30011
python3 noextra.py
python3 tail_control.py
python3 collision_control.py
python3 extended_control.py
python3 adic_control.py
python3 condition_control.py
python3 smooth_control.py
python3 verify14.py runs/*/fourteen-*.json
python3 refresh_report.py
```

The tuning program tests the same set of 6,442,450,944 multiplier indices at each configuration. Its selected hardware settings used a packed mask through 251, an early sieve through 401 and a deep sieve through 30011. Changing these bounds preserves every true fourteen-prime tuple. The number of partial tuples surviving a sieve can change.

The 128-bit implementation handles CRT moduli larger than an unsigned 64-bit integer. The extended search fixes the best 768 of between 25,839 and 26,622 admissible residue triples at primes 41, 43 and 47 for each of 2,000 lower wheel classes per branch. The complete short-progression comparison matched all 4,239 survivors and their individual prime-test masks. Both larger branch moduli were 118,058,838,256,990,350,720. The matched whole-integer control favored selected triples in 16 of 24 pairs, with mean later violations 37.04 against 39.13. [Output](extended-control.log) · [Independent comparison](independent-extended.log)

In the alternative-support phase `variants0`, 985 emitted occurrences corresponding to twelve or thirteen prime tests represented 237 distinct integers. Ninety had appeared in the earlier core, narrow or wide searches. The disjoint construction assigns one support to each distinct residue vector modulo 128, 27, 25 and 49.

The collision threshold selected 83 of 1,194 twelve-prime controls. The 36 selected cases and their matched controls both averaged 40.42 violations outside the fourteen. It is a mathematically sound rejection test but gave no measured improvement in the mean in this control. [Matched results](collision-matched.jsonl)

## Exact local constraints and medium-prime supports

The first-four rule gives each admitted integer a unique sorted set of its first four prime factors between 29 and 127. Any skipped prime below the fourth must have a nonzero residue. Both arms of the control have the same admissible fourteen-prime property at the four selected primes. The aligned arm averaged 36.13 violations outside the fourteen and the matched nonzero arm averaged 40.97. [Matched outcomes](smooth-control.log)

```sh
OPENBLAS_NUM_THREADS=1 SIEVE_BINARY=wide PACK_THROUGH=251 python3 independent.py --smooth 316
OPENBLAS_NUM_THREADS=1 python3 smooth_subsets.py smooth0 200000000000000000000000001 800000000000000000000000000 --end 1000
python3 noextra_check.py
python3 noextra_control.py
python3 class_domains.py
python3 supplementary.py
clang++ -O3 -std=c++17 -DSUPPLEMENTAL -fobjc-arc -I/opt/homebrew/opt/gmp/include generic.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o supplement
python3 supplement_check.py
PACK_THROUGH=251 SIEVE_BINARY=generic_variant python3 multi_hunt.py exactLocal0 62 63 2000000000000000000000001 3000000000000000000000000000 --variant --emit 14 --early 401 --deep 30011
PACK_THROUGH=251 SIEVE_BINARY=generic_variant python3 multi_hunt.py completeLocal0 64 65 2000000000000000000000001 3000000000000000000000000000 --variant --emit 14 --early 401 --deep 30011
python3 supplement_hunt.py supplement0 10001000000000000000001 250000000000000000000000000
python3 smooth_depth_control.py
python3 force_tree.py
python3 force_tree_check.py
```

For mixed-modulus runs, each sieve block may contain arithmetic progressions with different 128-bit moduli. The initial mask is addressed by both the start and the step modulo each prime. The zero restriction runs through 127. Thus each integer has exactly the specified number of prime divisors from 29 through 127, and the three regimes have disjoint membership within an interval. The independent reference matched every one of 1,792 emitted integers and its individual primality mask across all three branches, including two complete fourteen-prime positive controls. [Independent output](mixed-check.log)

```sh
clang++ -O3 -std=c++17 -fobjc-arc -I/opt/homebrew/opt/gmp/include mixed.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o mixed
python3 mixed_check.py
python3 mixed_hunt.py mixedPilot 800000000000000000000000001 3800000000000000000000000000 --factors 7 --branches 16 --limit 40
python3 mixed_hunt.py mixed0 800000000000000000000000001 3800000000000000000000000000 --factors 7 6 5
python3 mixed_hunt.py mixed1 3800000000000000000000000001 70000000000000000000000000000 --factors 7 6
```

The complete wheel classifications and multiple-prime alternatives can be reproduced with the following commands. Run the divisor-prime budget enumerator before the fifteen-form search to skip the 5,724 impossible rays. Direct checks of all 1,728 exception classes use the prime-power sieve in `direct_zero.cpp`.

```sh
python3 admissible_fine.py
python3 force_more.py --target 2 --prefix 1024
python3 force_more_check.py --target 2
python3 force_more.py --target 3 --prefix 1536
python3 force_more_check.py --target 3
clang++ -O3 -std=c++17 extra_wheel.cpp -o extra_wheel
clang++ -O3 -std=c++17 extended_direct.cpp -o extended_direct
for axes in 1 2 3; do python3 extra_wheel.py --axes "$axes"; done
python3 extended_exact_check.py
python3 extended_exact_control.py
```

The additional paired medium-prime experiment used 36 triples. With three, five and seven of the same seven medium-prime residues fixed to zero, mean violations outside the fourteen were 42.72, 41.42 and 35.94. The seven-prime arm improved over the five-prime arm in 30 triples, with one tie. [Complete summary](smooth-depth-control.log) · [Actual integers](smooth-depth-control.jsonl)

```sh
clang++ -O3 -std=c++17 check_classes.cpp -o check_classes
clang++ -O3 -std=c++17 budget_layers.cpp -o budget_layers
python3 budget_layers.py
python3 almost_tree.py
python3 almost_tree_check.py
clang++ -O3 -std=c++17 -DPLANTED -fobjc-arc -I/opt/homebrew/opt/gmp/include mixed.mm -L/opt/homebrew/opt/gmp/lib -lgmp -framework Metal -framework Foundation -o planted
python3 planted_check.py
python3 planted_control.py
bash next_families.sh
bash next_planted.sh
```

The planted-factor construction fixes one small prime divisor of $n-h$ at each selected secondary shift $h$, then requires its remaining cofactor to be prime and its full local divisor budget to pass. Four independent short samples included three actual fourteen-prime positive controls. [Independent sieve comparison](planted-check.log) · [Matched whole-integer comparison](planted-control.log)
