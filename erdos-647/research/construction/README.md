# Erdős–Selfridge #647 construction search

**No witness found.** Every integer with $10^{22}<n\le10^{22}+10^{18}$ fails. A separate construction search tested 1,008,314,531,820 distinct integers above $10^{22}$. Two of those passed thirteen simultaneous necessary prime conditions. All 94 integers emitted for detailed inspection across the targeted and contiguous searches have complete, exact shift classifications in the [certificate archive](results/whole.jsonl.gz) and the [per-integer results](results/whole_summary.jsonl).

The contiguous result is a computational exclusion. Combining it with the previously reported GPU exclusion gives a reported range through **10,001,000,000,000,000,000,000**. The computation here starts at $10^{22}+1$. The sparse construction runs do not provide coverage between their progressions. No proof of the unbounded statement follows. [Prior GPU search and logs](https://github.com/veljjanoski/erdos647)

## Explicit candidates

Write $H(n)=\max_{1\le k\le n}(\tau(n-k)-k)$ with $\tau(0)=0$. A solution needs $H(n)\le2$. Each row below uses a full check through the divisor-count ceiling, so the number of violations and $H(n)$ are exact.

| $n$ | Reason for inspection | First failing $k$ | Number of violating shifts | $H(n)$ |
|---:|---|---:|---:|---:|
| 77,733,076,741,658,784,646,200 | All 13 mandatory prime cofactors | 11 | 35 | 328 |
| 890,482,635,311,625,756,199,800 | All 13 mandatory prime cofactors | 11 | 48 | 410 |
| 13,297,456,963,602,241,630,200 | Every shift through 17 passes | 18 | 40 | 440 |
| 14,535,428,256,001,949,095,800 | Smallest $H(n)$ among the 94 emitted points | 7 | 32 | 258 |

For the first row, $n-11=11\cdot223\cdot3011\cdot10524405044211283$ has 16 divisors, exceeding 13. Its final violation occurs at $k=660$, where $\tau(n-k)=768$. For the third row, $n-18=2\cdot3^2\cdot3779\cdot195487591714478281$ has 24 divisors, exceeding 20. In the fourth row the maximum occurs at $k=126$, with $\tau(n-126)=384$. Standalone certificates for the first three rows can be replayed directly. [First prime tuple](results/prime_tuple_1.json) · [Second prime tuple](results/prime_tuple_2.json) · [Prefix through 17](results/prefix17.json)

The first integer also passes its compulsory fourteenth prime test, at shift 56. Lean checked all fourteen primes, their distinctness and divisor inequalities, and the failure at shift 11 using only the standard three axioms. From the workspace root, run `bash research/frontier/kernel/replay.sh research/construction/lean/Fourteen.lean` after the pinned LeftToSolve setup. [Lean proof](lean/Fourteen.lean) · [Kernel output](lean/replay.log)

## Construction

For any solution above the published range, $2520\mid n$. At every shift in $K=\{1,2,3,4,5,6,8,9,10,12,18,20,24\}$ the cofactor remaining after removal of all prime powers supported on $k$ must be prime. This equivalence handles both extra small prime powers and possible prime squares. The thirteen shifts already appear in the GPU work. Erdős distinguishes the fixed-window problem conjecturally implied by Schinzel's Hypothesis H from the unbounded-window problem asked here. [Derivation and branch classification](STRUCTURE.md) · [Erdős, 1979, Acta Mathematica](https://www.renyi.hu/~p_erdos/1979-23.pdf) · [Erdős and Selfridge's original barrier observations](https://www.renyi.hu/~p_erdos/1979-22.pdf)

The main construction takes $n\equiv56\pmod{64}$, $27\cdot25\mid n$. The denominators at shifts 8 and 24 become 16 and 96, and shift 16 can accommodate a semiprime cofactor. On the comparison branch $64\mid n$, shift 16 forces another prime. This motivates the emphasis on the first branch.

| Phase | Progressions | Multiplier tests | Emitted |
|---|---|---:|---:|
| 1 | Four smooth moduli, ten prime forms | 40,000,000,000 | 20 |
| 2 | Four smooth moduli, thirteen prime forms | 600,000,000,000 | 0 |
| 3–4 | 475,200 CRT classes in $10^{22}<n\le 2.5\cdot10^{24}$ | 385,819,597,773 | 71 |

Phases 1–2 take all multipliers in the recorded ranges. For the CRT classes, fix the 2-adic branch and make $n$ divisible by $27\cdot25\cdot49\cdot11\cdot13\cdot17$. For $p=19,23,29,31,37,41$, permit every residue of $n$ that avoids all offsets $1,\ldots,16,18,20,24$ modulo $p$. This gives $2\cdot5\cdot10\cdot12\cdot18\cdot22=475200$ classes. It protects moderate-budget shifts alongside the prime forms and permits many classes at smaller $n$ than requiring $n\equiv0$ modulo every wheel prime.

The C++ scanner intersects periodic bit masks, rejects normalized forms with a small factor, and tests the remaining cofactors with GMP. Phases 3–4 sieve all thirteen forms and retain any point passing the first ten primality tests for exact inspection. A probable-prime pass only promotes an integer for more work. The complementary counts in [coverage.json](results/coverage.json) account for all overlap.

A separate multiplier experiment considered reduced ratios $a/b$ with $1\le a,b\le256$ on the 91 targeted outputs. When both $n$ and an offset are multiplied by $a/b$, the corresponding large prime factor transfers. There were 662,902 distinct new scaled points above $10^{22}$ divisible by 2520, excluding the original seeds. None passed the first eight conditions in the ordered list $K$. This orbit can overlap the primary search. [Multiplier results](results/orbit_summary.json)

## Contiguous interval

The primary scan combines the independently checked $2520\mid n$ reduction and the thirteen-prime equivalence. All solutions lie at $360360\mid n$. The full exponent profiles occupy 2,750 classes, and the primes 17, 19, 23 admit 528 combinations. The 1,452,000 resulting classes cover every possible solution in the specified interval. They contain 100,439,818,696 points. Sieving the thirteen forms through prime 701 left 9,095,655, and 3 passed the first ten primality tests. None passed the eleventh. The three retained points are among the 94 fully checked cases. The stage counts and smaller direct-arithmetic checks are included. [Raw logs](results/raw) · [Checks against enumeration of every multiple of 360360 in two subintervals](results/frontier_check.txt)

The second implementation uses a different wheel, direct bytewise crossing and Fermat compositeness witnesses. Its 152,064 classes modulo $360360\cdot17\cdot19\cdot23\cdot29\cdot31$ include all possible solutions without filtering the exponents of 2, 3 and 5 in advance. It crosses the forbidden shifts modulo each remaining prime through 401, removes the exact small-prime parts of each surviving shift, then tests $2^{c-1}\equiv1\pmod c$ on each required cofactor. A failed congruence proves compositeness. Any Fermat pseudoprime survives that individual test. This implementation inspected 63,182,932,940 progression points. Of these, 56,161,921 survived trial division and zero survived all Fermat tests. [Independent implementation](recheck_frontier.cpp)

## How the whole-integer certificates work

1. Compute $T(n)=\max_{m\le n}\tau(m)$ by enumerating nonincreasing exponent sequences on consecutive primes starting at 2. Sorting any factorization in this way preserves its divisor count and can only decrease its value.
2. Every $k\ge T(n)-2$ passes. At $k=n$, $\tau(0)=0$. For $1\le k<T(n)-2$, remove all prime powers through $B=65521$ from $n-k=Dc$.
3. The remaining cofactor has at most $s=\lfloor\log_{B+1}c\rfloor$ prime factors counted with multiplicity, so $\tau(n-k)\le\tau(D)2^s$. Integer power comparisons compute $s$. This proves most shifts immediately.
4. For every unresolved shift, factor $c$ and prove primality of each listed factor by recursive Lucas certificates using a complete factorization of $p-1$. The checker verifies all products, coprimality witnesses and modular powers. It recomputes the unresolved shifts and requires a certificate for every one.

For the first thirteen-prime candidate, $T(n)=829440$ and only 127 residual factorizations are needed to classify every shift. The numbers in the candidate table do not depend on accepting probable primality.

## Reproduction

Tested with Apple clang 21, GMP 6.3.0 and Python 3.14.9. The Python code uses the standard library. Run the commands from this directory with assertions enabled. The full search uses four CPU workers by default.

~~~sh
# Linux with GMP headers and library on the default paths
c++ -O3 -std=c++17 search.cpp -lgmp -o search
c++ -O3 -std=c++17 recheck_frontier.cpp -lgmp -o recheck_frontier

# On macOS with Homebrew GMP, use these instead
clang++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include search.cpp \
  -L/opt/homebrew/opt/gmp/lib -lgmp -o search
clang++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include recheck_frontier.cpp \
  -L/opt/homebrew/opt/gmp/lib -lgmp -o recheck_frontier
~~~

~~~sh
python3 base.py
python3 structure.py
python3 check_implementation.py ./search
python3 check_frontier.py ./search
python3 coverage.py

python3 reproduce.py --out replay/raw --jobs 4
for i in 0 1 2 3; do ./recheck_frontier "$i" 4 > "replay/recheck_$i.log" & done
wait

python3 orbit.py 256 replay/raw/pass*.txt > replay/orbit_hits.txt
python3 whole_batch.py replay/raw/*.txt --out replay/whole.jsonl.gz --jobs 4
python3 whole_batch.py --check results/whole.jsonl.gz --jobs 4 > replay/whole_summary.jsonl
cmp results/whole_summary.jsonl replay/whole_summary.jsonl
python3 whole.py --check results/prime_tuple_1.json
~~~

Each primary scan log records counts after sieving and after each primality test. Ordinary run outputs contain the decimal $n$ and its progression multiplier. CRT outputs add the number of consecutive primality tests passed. Phase 5 in the reproduction script runs the contiguous interval alone when selected with `--stages 5`. The interval results depend on ordinary compiled arithmetic and the stated mathematical reductions. Earlier work gives separately kernel-checked finite bounds. [Mian and Siddique](https://arxiv.org/html/2608.17880v1)
