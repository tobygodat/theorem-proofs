# Searching immediately beyond \(10^{22}\)

The C++ scan exhausted the interval
\[
10^{22}<n\le 10^{22}+10^{18}.
\]
It found a failing shift \(1\le k\le96\) for every integer surviving the modular filters. Two other implementations checked the full interval by testing prime cofactors. Veljjanoski's earlier computation ends at the lower endpoint. [Prime-cofactor scans](../construction/README.md) · [Earlier search and logs](https://github.com/veljjanoski/erdos647)

## Why the exclusions work

1. Tölö's theorem mod360360_of_cand states that \(360360\mid n\) for any solution with \(n>100000\). Its predicate is the original divisor inequality. [Lean source](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318)
2. Set \(M=360360\). For a shift \(k\), let \(g=\gcd(M,k)\). Suppose \(p>13\) is a prime, \(p\mid n-k\), and \(M\mid n\). Then \(d=pg\) divides \(n-k\), since \(p\) and \(g\) are coprime. Whenever \(d^2<n-k\), the divisors of \(d\) are below \(\sqrt{n-k}\). Pairing each with its complementary divisor of \(n-k\) gives \(\tau(n-k)\ge2\tau(d)=4\tau(g)\). Thus \(n\bmod p=k\bmod p\) rules out \(n\) if \(4\tau(g)>k+2\). This remains valid when \(p^2\mid n-k\).
3. The shifts used are \(1,2,3,4,5,6,8,9,10,12,18,20,24\). Both programs check the divisor inequality and the size condition for their sieve primes \(17\le p\le997\). The C++ program walks residue classes in the index \(n/M\) using \(17,19,23,29\). The Python implementation derives the shifts from the inequality, uses \(17,19,23\) for its initial period, and removes the remaining progressions with byte-array slices.
4. For every survivor, both programs try the shifts \(1\le k\le96\). If the fully removed prime powers of \(n-k\) contribute \(T=\prod_p(v_p+1)\) and leave a cofactor \(u\), then \(\tau(n-k)=T\tau(u)\). The lower bound is \(T\) for \(u=1\) and \(2T\) for \(u>1\). Each program reports an unresolved integer if it fails to exhibit a strict violation. Both use exact integer arithmetic.

## Results

All offsets below are measured from \(10^{22}\). Each left endpoint is excluded and its right endpoint is included.

| Offsets | Multiples of 360360 | After four wheel primes | After all modular filters | Excluded individually | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(0\) to \(10^{15}\) | 2,775,002,775 | 108,815,040 | 9,307 | 9,307 | 0 |
| \(10^{15}\) to \(10^{17}\) | 274,725,274,725 | 10,772,690,080 | 920,937 | 920,937 | 0 |
| \(10^{17}\) to \(10^{18}\) | 2,497,502,497,502 | 97,933,546,057 | 8,378,802 | 8,378,802 | 0 |

From this directory, run the two implementations independently.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -Werror scan.cpp -o scan
./scan 0 1000000000000000
./scan 1000000000000000 99000000000000000
./scan 100000000000000000 900000000000000000
python3 verify.py 0 1000000000000000
python3 verify.py 1000000000000000 99000000000000000
~~~

The C++ runs are in [first-run.txt](first-run.txt), [extension.txt](extension.txt) and [outer-extension.txt](outer-extension.txt).
The Python checks cover the first \(10^{17}\) positions. [First run](verification.txt) · [Second run](extension-verification.txt)

Two independent scans also excluded the adjacent interval \(10^{22}+10^{18}<n\le10^{22}+2\cdot10^{18}\). Of its 2,775,002,775,003 multiples of 360360, the divisor-pair scan retained 9,306,472 after the modular filters and exhibited a failure by shift 96 for each. The other scan tested 100,439,818,652 multipliers across 1,452,000 residue classes. Five integers passed the first ten prime tests and one passed eleven. None passed twelve. The two scans use different progressions and different certificates of failure. [Divisor-pair output](next-extension.txt) · [Prime-test counts](next-prime-run.log) · [Five integers](next-prime-survivors.txt)

From the workspace root the commands are

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -Werror research/frontier/scan.cpp -o tmp/frontier-next-scan
tmp/frontier-next-scan 1000000000000000000 1000000000000000000
python3 research/construction/frontier.py 0 1 10001000000000000000001 10002000000000000000000 |
  research/construction/search --batch 23 13 701 -1 1 10
~~~

## Searching for a longer passing prefix

A separate search placed \(n\) on the shift-56 branch and chose its residues modulo \(19,23,29,31,37,41\) to avoid putting an extra one of those primes into the first nineteen predecessors. It tested 185,317,303,034 integers in 190,080 distinct classes between \(10^{22}+10^{18}+1\) and \(3\cdot10^{24}\). The scan required prime cofactors at \(1,2,3,4,5,6,8,9,10,12,18\). Twenty-eight integers survived. Each has an explicit failure at shift 7, 11, 13 or 14. For each factorization in the output, multiplying the pairwise coprime factors and their exponent counts suffices to check the strict lower bound for \(\tau(n-k)\). These progressions overlap parts of the other targeted searches. [Generator and classifier](prefix.py) · [First half](prefix-0.log) · [Second half](prefix-1.log) · [Twenty-eight failure certificates](prefix-failures.txt)

From the workspace root, run the following once with each value of `shard`, 0 and 1, after building the C++ sieve in `research/construction`.

~~~sh
python3 research/frontier/prefix.py rows "$shard" 2 10001000000000000000001 3000000000000000000000000 |
  research/construction/search --batch 41 11 701 56 7 11 > "prefix-$shard.txt"
~~~

Run `python3 research/frontier/prefix.py check prefix-0.txt prefix-1.txt` to obtain the complete failure list.

## The cubic cofactor at shift 21

All five certified thirteen-prime tuples from the two targeted searches fail at shifts 21 and 120. This suggested checking the possibilities at 21. With \(360360\mid n\), write \(n-21=3\cdot7^e R\) with \(7\nmid R\). Then \(e\ge1\), \(3\nmid R\) and \(R\equiv-1\pmod3\), since \(9\mid n\) and \(7\equiv1\pmod3\). In particular \(R\) is nonsquare. Passing shift 21 requires \(2(e+1)\tau(R)\le23\). For \(e\ge2\) this forces \(R\) to be prime. For \(e=1\), \(R\) can be prime, a product of two distinct primes, or the cube of a prime. [Five search results](../construction/README.md) · [Second search](../prime-branches/README.md)

We excluded every \(n=21(q^3+1)\) with \(1\le q\le10^{12}\). This includes the entire cubic case at \(e=1\) up to \(21(10^{36}+1)\). For \(n>100000\), the structural theorem gives \(q^3\equiv-1\pmod{17160}\). Exactly three residues satisfy this condition. They leave 174,825,174 parameters in the stated range. The modular filters from the contiguous search reduce these to 574, each of which has a failing shift \(k\le88\). The 16 remaining small values of \(q\) were checked individually. Run `python3 cube.py 1000000000000` from this directory. [Verifier](cube.py) · [Output](cube-run.txt)

A second implementation enumerates parameter progressions modulo \(17\cdot19\cdot23\), then tests the residue of each retained parameter individually at all larger sieve primes. Its arithmetic uses unsigned 128-bit integers. It independently found 574 survivors and an explicit failing shift at each one. Run `c++ -std=c++17 -O3 cube_check.cpp -o cube-check` followed by `./cube-check`. [Independent verifier](cube_check.cpp) · [Output](cube-check.txt)

**Conditional result for the same cubic family.** Assuming Schinzel's Hypothesis H, for each fixed \(K\ge1\) there are nevertheless infinitely many primes \(q\) for which \(n=21(q^3+1)\) passes *every* shift \(1\le k\le K\). In particular, this conditional result simultaneously covers shifts 21, 56 and 120 whenever \(K\ge120\). Erdős gave the fixed-window observation for unrestricted integers. The imposed cubic shape requires handling reducible polynomials. [Erdős, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

Take \(P=K!\) and \(q=Pt-1\). For each \(k\le K\), consider \(21q^3+21-k\).

1. When the cubic is irreducible over the rationals, divide the substituted polynomial by \(k\). This gives a primitive integral cubic with constant \(-1\), since \(k\mid P\). If its value is prime then \(\tau(n-k)\le2\tau(k)\le k+2\).
2. The cubic is reducible precisely when \((k-21)/21=a^3\) for a nonnegative integer \(a\). Indeed a rational cube in lowest terms has a cubical denominator, and the denominator here divides the squarefree integer 21. For \(a=0\) we have \(k=21\). Taking \(q>7\) prime gives \(\tau(21q^3)=16\le23\).
3. For \(a\ge1\), factor \(n-k=21(q-a)(q^2+aq+a^2)\). Divide the two factors by \(a+1\) and \(a^2-a+1\), respectively. Both denominators divide \(k=21(a^3+1)\). Substituting \(q=Pt-1\) gives a linear polynomial with constant \(-1\) and an irreducible quadratic with constant \(1\). If both values are prime, \(\tau(n-k)\le4\tau(k)\). For \(a=1\), \(k=42\) and \(4\tau(42)=32\le44\). For \(a\ge2\), \(k\ge189\) and \(4\tau(k)\le8\sqrt{k}\le k\).

Take these polynomials together with \(Pt-1\), deleting repeats. They are nonconstant, irreducible, integral and have positive leading coefficients. Their values at \(t=0\) are all \(1\) or \(-1\), so their product has no fixed prime divisor. Hypothesis H then gives the simultaneous prime values for infinitely many positive integers \(t\). The resulting \(n\) grow with the requested window. This does not supply an \(n\) that passes its full window.

## Lean certificate for the first billion positions

The theorem `Erdos647Frontier.no_candidate` proves the negation of the original supremum inequality for every natural number \(10^{22}<n\le10^{22}+10^9\). Tölö's theorem leaves 2,775 multiples of 360360. Each has a certificate from a table of 114 divisors. For a table entry \(d\), Lean computes \(k=n\bmod d\) and verifies \(k\ge1\), \(d\mid n-k\), \(d^2<n-k\) and \(2\tau(d)>k+2\). Pairing the divisors of \(d\) with their complements in \(n-k\) proves the strict violation.

Run `bash kernel/replay.sh` here after the LeftToSolve setup. It verifies the SHA-256 of Tölö's source, rebuilds the part containing the needed structural lemma, and then checks the frontier theorem. Lean 4.33.1 reported only `propext`, `Classical.choice` and `Quot.sound` for both declarations. [Certificate](kernel/Frontier.lean) · [Replay script](kernel/replay.sh) · [Kernel output](kernel/replay.log)
