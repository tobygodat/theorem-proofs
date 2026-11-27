# Erdős 647 prime-cofactor search

No genuine witness was found. Three integers above \(10^{22}\) have certified prime cofactors at **all thirteen** shifts \(1,2,3,4,5,6,8,9,10,12,18,20,24\).

| \(n\) | Original thirteen primes | First failure \((k,\tau(n-k))\) | Violations across every \(1\le k<n\) | Integer proof |
|---:|---:|---:|---:|---|
| 12,080,897,174,327,727,465,720 | 13 | (7, 32) | 40 | [certificate](tuple3-certificate.json) · [factorizations and failures](tuple3-result.json) |
| 43,443,919,145,019,172,099,320 | 13 | (7, 16) | 41 | [certificate](tuple-certificate.json) · [factorizations and failures](tuple-result.json) |
| 72,202,229,965,910,728,003,320 | 13 | (11, 32) | 37 | [certificate](tuple2-certificate.json) · [factorizations and failures](tuple2-result.json) |
| 23,275,661,897,926,209,091,320 | 9 | (7, 16) | 29 | [certificate](few-certificate.json) · [factorizations and failures](few-result.json) |

The 72,202,229,965,910,728,003,320 tuple passes every inequality through \(k=10\). At \(k=11\),
\[
n-11=11\cdot17\cdot139\cdot346049089\cdot8027059717,
\]
so \(\tau(n-11)=32>13\). All three thirteen-prime tuples also fail the necessary shift-120 test proved below. The last row illustrates a different measure of proximity, the total number of violated inequalities.

## Additional local obstruction

Every sufficiently large candidate requires **at least fourteen distinct prime cofactors**. The additional shift is 16 if \(16\mid n\), 56 if \(n\equiv56\pmod{128}\), and 120 if \(n\equiv120\pmod{128}\). These cases exhaust the original thirteen-shift profiles. Some lifts force a fifteenth prime. On the selected shift-120 branch the number fourteen is sharp for the direct divisor-budget test using any fixed set of sieve primes. The proof includes exact comparisons of the three singular series and the finite computations behind the branch choice. [Proof](obstruction.md) · [profile enumeration](profiles.txt) · [sharpness computation](sharpness.txt)

The main runs take \(n\equiv248\bmod256,\ n\equiv0\bmod27,\ n\equiv70\) or \(95\bmod125,\ n\equiv0\bmod1001\). This gives denominator 100 at shift 20 and 9600 at shift 120. All the new rays have \(n\equiv20\bmod25\). The existing construction scanner requires \(25\mid n\). The selected grid begins at \(10^{22}+10^{18}\), above the contiguous frontier interval inspected at the start.

## Exhaustive branch coverage

The four complete passes use the inclusive interval
\[
10{,}001{,}000{,}000{,}000{,}000{,}000{,}000
\ \le n\le\
80{,}000{,}000{,}000{,}000{,}000{,}000{,}000 .
\]
Their residues modulo \(6{,}054{,}048{,}000\) are \(658{,}377{,}720\), \(1{,}523{,}241{,}720\), \(1{,}869{,}187{,}320\) and \(2{,}734{,}051{,}320\). These classes contain 46,249,385,535,100 integers, exactly 11,562,346,383,775 per class. Every integer in this population was excluded. No index passed all fourteen necessary screens. Across all seven search passes the sieve tested 1,684,038,136,307 wheel indices, representing 1,625,060,120,055 distinct integers after removing overlap. The wheel through 31 retains 143,616 progressions per class. It removes residues where any of the fourteen cofactor forms has a proper prime divisor. For the two lifts of 70 modulo 125 the deep sieve treats the original thirteen forms and then tests the fourteenth. For the lifts of 95 the deep sieve treats all fourteen. This coverage applies only to the four named congruence classes.

## Exact candidate verification

Run these commands from this directory. Checking a stored certificate needs only the Python standard library.

~~~sh
python3 -B profiles.py
python3 -B sharpness.py
python3 -B certificate.py --check tuple-certificate.json
python3 -B certificate.py --check tuple2-certificate.json
python3 -B certificate.py --check tuple3-certificate.json
python3 -B certificate.py --check few-certificate.json
python3 -B crosscheck.py tuple-certificate.json tuple2-certificate.json tuple3-certificate.json few-certificate.json
~~~

The checker strips every prime through 65,521 by segmented sieving. If the residual is \(c\), its divisor count is at most \(2^s\), where \(s\) is the greatest integer with \(65522^s\le c\). It verifies a complete factorization at every shift left undecided, and at the thirteen compulsory shifts and shift 120. Every large factor has a recursively checked Lucas certificate with integer modular exponentiations and gcds. The checker recomputes the necessary shift set before accepting the supplied factorizations.

For larger shifts it uses the [H1 theorem](../lean/Erdos647.erdos_647.R1.H1.lean). A possible failure must satisfy
\[
(k+3)^6\,780296143507862696557498656000
 \le13271040^6(n-k).
\]
In increasing order of the three thirteen-prime integers, the last possible shifts are 662,536, 820,065 and 892,521. The independent replay uses the separate construction verifier and the exact maximum of \(\tau\) up to \(n\) as its cutoff. It gives the same complete violation lists. [Replay output](crosscheck.txt)

To generate a fresh proof, run the following command with a selected \(n\). Certificate discovery reuses the existing local Pollard and Lucas generator in the sibling construction directory.

~~~sh
python3 -B certificate.py --make 43443919145019172099320 --output regenerated.json
~~~

## Search reproduction

Build the single-threaded sieve with C++17 and GMP. On the research machine the build command is below. On a system where GMP headers and libraries are on the default paths, omit the two Homebrew path flags.

~~~sh
c++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include \
  -L/opt/homebrew/opt/gmp/lib search.cpp -lgmp -o search
python3 -B audit.py
~~~

The audit compares the bit sieve against independent strided modular marking and Python modular exponentiation. It exercises both tuple sizes, partial blocks and a known positive thirteen-shift-screen output. [Audit output](audit.txt)

The first pass searched ranked rays, followed by a disjoint grid with residue choices protecting all fourteen shifts at the wheel primes. The grid excludes the earlier rays by residue. The final passes exhaust individual CRT classes with all permissible wheel residues. The following commands regenerate the full thirteen-prime screen counts. The first historical pass logged a more selective set of partial hits. The seven original logs and compressed partial-hit streams are preserved in [runs](runs/). Raw hit masks use one bit per listed shift, with shift 1 at bit zero and shift 120 at bit thirteen.

~~~sh
python3 -B design.py 31 2400 10001000000000000000000 450000000000000000000000 > first.rows
./search 907 13 907 9 gmp < first.rows
python3 -B grid.py 4,5,8,12,15,20 10001000000000000000000 65000000000000000000000 \
  --exclude first.rows | ./search 4001 13 349 8 gmp
python3 -B grid.py 4,5,8,12,15,20 65000000000000000000001 210000000000000000000000 \
  --exclude first.rows | ./search 4001 13 349 5 gmp
for r7 in 0 35; do
  python3 -B complete_grid.py 10001000000000000000000 80000000000000000000000 "$r7" --r5 70 \
    | ./search 4001 13 349 6 fermat
  python3 -B complete_grid.py 10001000000000000000000 80000000000000000000000 "$r7" --r5 95 \
    | ./search 4001 14 349 6 fermat
done
python3 -B scope.py
~~~

On each final progression, a root discarded at a wheel prime supplies a proper divisor of a compulsory cofactor. The bit sieve discards a proper divisor at a later prime. At every remaining index, the final passes eliminate a cofactor only if \(2^{q-1}\not\equiv1\pmod q\). A Fermat pseudoprime could survive this screen, and cannot cause a false exclusion. All fourteen forms must survive at a genuine solution. The earlier GMP passes use the library's definite-composite outcome for rejection. Positive screening results are used for discovery. [Scope and run counts](scope.json)
