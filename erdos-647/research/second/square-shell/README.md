# The square-shell criterion for Erdős–Selfridge #647

Write \(P_D=\operatorname{lcm}(1,\ldots,D)\), let \(B_D(t)\) count divisors \(1\le d\le D\) of the integer \(t\), and put \(C_D(t)=2B_D(t)-[t\equiv D^2\pmod{P_D}]\). Membership in \(S(D)\) means \(C_D(n-k)\le k+2\) for every positive integer \(k\). The theorem `criterion` proves equation (1) of the source note. The theorem `criterion44` extends the equivalence to every \(D\ge44\) and \(D^2\le n<(D+1)^2\). For every \(D\ge16\), `witness_of_member` proves that **any** positive member below \((D+1)^2\) exceeds 24 and satisfies the original inequality at every \(1\le k<n\). [Source note](../full-divisor-period.md) · [Lean proof](SquareShell.lean)

The proof uses signed subtraction for \(n-k\), including \(k>n\). The bound \(C_D(t)\le2D\) makes all \(k\ge2D-2\) automatic, and the test at \(k=n\) forces \(n\ge2D-2\) for a positive member. Divisor pairing gives the stronger pointwise identity

\[
C_D(m)=\tau(m)+2[m=D(D-1)]
\qquad ((D-1)^2<m<(D+1)^2,\ D\ge16).
\]

At \(D^2\) the congruence correction counts the square root once. At \(D(D-1)\) the ordered divisor pairs \((D,D-1)\) and \((D-1,D)\) account for the two excess counts. For \(n\ge D^2\), this second point can appear only at \(k\ge D\). For \(D\ge44\), the prime-exponent estimate \(\tau(m)^3\le44m\) gives \(\tau(D(D-1))\le D\), enough to absorb both excess counts. The theorem `adjacentCount` proves the identity on the entire stated interval. [Lean proof](SquareShell.lean) · [Numerical boundary checks](boundary.log)

## Using the finite checker

Within namespace `Erdos647SquareShell`, `check_iff` proves the exact finite periodic test for all integers \(n\). For a positive representative below \((D+1)^2\) with \(D\ge16\), `localCheck_iff` replaces the period computation by the ordinary equality \(n-k=D^2\). An equality `localCheck D n = true` gives the pinned reduction's `OMA.R_Erdos647_erdos_647_R1.H2` via `H2_of_localCheck`. For large witnesses, `H2_of_prefix` accepts proofs for \(1\le k<J\) with \(k\le n\) and the single cutoff \(139^6(n-J)<(J+3)^6\), using natural subtraction. The executable `prefixCheck n J` checks those conditions and \(24<n\), and `H2_of_prefixCheck` consumes the equality to `true`. [Pinned reduction](../../../open-math-agents/reductions/Erdos647.erdos_647.R1.lean) · [Verified checkers](SquareShell.lean)

From the workspace root run `bash research/second/square-shell/replay.sh`. It builds the actual `.olean` against pinned Lean 4.33.1, checks it with `leanchecker`, then imports it from two separate Lean files with warnings treated as errors. The audit includes the zero residue, a negative argument and counts on both sides of the square. The printed axioms are `propext`, `Classical.choice` and `Quot.sound`. [Replay script](replay.sh) · [Kernel output](replay.log) · [Boundary audit](Audit.lean)

## When the square correction changes membership

Suppose a positive representative \(n<(D+1)^2\) passes the corrected test and fails the uncorrected test using \(2B_D\). The theorem `correction_tie` forces

\[
n=D^2+T-2,\qquad T=\tau(D^2).
\]

For \(D\ge1024\), Tölö's theorem gives \(M=360360\mid n\). Since \(T\) is odd, \(D\) is odd. For \(p=3,5,11,13\), the congruence \(D^2\equiv2-T\pmod p\) gives \(p\nmid T\), because 2 is a quadratic nonresidue. For each \(e=v_q(D)>0\), this excludes \(e\equiv1\pmod3\), and also excludes \(e=2,5\). Thus \(D=a^3b^8\) uniquely with \(b\) odd and squarefree. The primes dividing \(b\) are precisely those with \(e\equiv2\pmod3\). This leaves \(O(X^{1/3})\) possible roots through \(D=X\), since \(\sum_{b\ge1} b^{-8/3}\) converges. Reduction modulo 3 also gives \(3\mid D\) exactly when \(b\) has an odd number of prime factors. [Tölö's theorem](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318)

- For \(1024\le D\le10^{30}\), two independent enumerations found exactly two possible endpoints satisfying \(M\mid n\). Both have \(b=5\), \(T=83657\), and \(a=12613887\) or \(17617743\). At \(k=1\), the divisors 829 and 37, respectively, each supply four distinct divisors of \(n-1\). These two failures have Lean certificates. [C++ search](correction.cpp) · [Independent enumeration](correction-replay.log) · [Lean certificates](CorrectionChecks.lean)
- For \(1024\le D\le10^{40}\), the exponent-partition search found 19 patterns compatible with \(M\mid n\). Six patterns had a prime that excluded every allowable parameter residue. The other patterns gave 876 endpoints, all explicitly excluded at shifts 1 through 6. The counts by first exhibited failing shift were 606, 190, 63, 12, 3 and 2. The enumeration and these larger exclusions use Python integer arithmetic. This bound applies to correction-dependent membership. The existence of an arbitrary positive representative in the required interval remains open. [Search code](correction_verify.py) · [Output](correction-40.log)

The exponent-partition enumeration separates \(a=dr\), with \(d\) supported on primes of \(Mb\) and \(r\) coprime to \(Mb\). It enumerates the exponent multisets of \(r\) by bounding their least possible product, obtained by assigning the largest exponent to the smallest available prime. The congruence \(d^6b^{16}r^6+T-2\equiv0\pmod M\) requires one of the 20 possible unit sixth powers. To exclude a full pattern, the program can exhibit a prime \(p>13\) for which every allowed residue of \(r\) forces a shift \(k\) with \(p\mid n-k\). Writing \(g=\gcd(k,M)\), it verifies \((pg)^2<n-k\) by a lower bound uniform over the pattern, and \(4\tau(g)>k+2\). Every divisor of \(pg\) and its complementary divisor in \(n-k\) then give the required violation. Remaining endpoints are checked by removing exact prime powers and lower-bounding the divisor count of the leftover cofactor. [Enumeration](correction_verify.py)

## Prime-power roots with unbounded base

For every prime \(q>13\) and every \(1\le e\le933866418731546050558\), the integer \(n=q^{2e}+2e-1\) fails the original inequality. Thus throughout this exponent range, a prime-power root \(D=q^e\) cannot give a witness that relies on the square correction, however large \(q\) is. The theorems `no_prime_power_tie` and `correction_redundant` certify both statements. [Lean proof](PrimePower.lean) · [Kernel replay](prime-replay.log)

Set \(x=2e\). For \(n>100000\), Tölö's theorem gives \(360360\mid q^x+x-1\). Whenever \(d\mid360360\) and \(\varphi(d)\mid x\), Euler's theorem gives \(q^x\equiv1\pmod d\) and hence \(d\mid x\). Starting with \(2\mid x\), this gives successively all the factors \(8,9,5,7,11,13\) of \(360360\). Consequently \(360360\mid x\). At shift \(x\), the tested integer is \(m=q^x-1\). For each of the 66 primes \(p\) with \(p-1\mid360360\), let \(w_p\) be the greatest exponent with \(\varphi(p^{w_p})\mid360360\), and let \(W=\prod p^{w_p}\). Euler's theorem gives \(p^{w_p}\mid m\) whenever \(p\ne q\). If \(p=q>13\), then \(w_p=1\), so in all cases \(W\mid qm\). The finite product has \(\tau(W)=1867732837463092101120\). [Independent arithmetic](prime_power.py) · [Output](prime-count.log)

The bounds \(W^2<2^{4096}\le q^x\le qm\) give \(\tau(qm)\ge2\tau(W)\) by pairing divisors. Since \(q\) is prime and coprime to \(m\), this gives \(\tau(m)\ge\tau(W)>2e+2\) in the stated range. For \(n\le100000\), one has \(x<6\), and the same shift fails since \(12\mid q^x-1\), \(12^2<q^x-1\) and \(2\tau(12)=12>x+2\). [Full proof](PrimePower.lean)

For a general correction-dependent root, the shift immediately after the tie always requires \(\tau(D^2-1)\le\tau(D^2)+1\). The first of the two modular candidates through \(10^{30}\) meets this necessary condition: it has \(\tau(D^2-1)=448\) and \(\tau(D^2)=83657\). The independent check verifies the six distinct odd prime factors of \(D^2-1\) by division up to their integer square roots. This candidate fails at shift 1. [General necessary bound](PrimePower.lean) · [Factor verification](prime_power.py)

Run `bash prime-replay.sh` from this directory after `bash replay.sh`. The script verifies the SHA-256 of the workspace's cached Tölö source, rebuilds the required structural theorem, compiles the exclusion and replays both artifacts with `leanchecker`. [Replay script](prime-replay.sh)

## What a fixed period can see

For every fixed level \(A\) and every even class \(2r\in S(A)\), there are arbitrarily large prime powers \(D=q^e\) and integers \(D^2<n<(D+1)^2\) in that same class which **fail the original inequality at shift 1**. Each exhibits an exact tie in the corrected score at its own root. This includes the zero class for every \(A\), since \(2\tau(k)\le k+2\) for all positive \(k\). [Lean theorems `fixedLevelTies` and `zero_mem`](SquareShell.lean)

To construct these examples, take \(L=P_A\), \(e=r+2L\), and \(k=2e-1\). Choose an arbitrarily large prime \(q\equiv1\pmod{Lk}\), put \(D=q^e\) and \(n=D^2+k\). Then \(n\equiv2e\equiv2r\pmod L\). The prime-power divisor formula gives \(C_D(D^2)=\tau(D^2)=2e+1=k+2\), while \(2B_D(D^2)=k+3\). But \(n-1\equiv0\pmod k\). Taking \(q>k>1\) yields four distinct divisors of \(n-1\), including \(k\) and \((n-1)/k\). Fixed-level membership therefore permits false positives in every admissible even class beyond the sufficient size range. [Lean proof](SquareShell.lean)

From this directory, run the following commands to reproduce both searches and the independent boundary calculation.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -Werror correction.cpp -o build/correction
./build/correction 30
python3 -B correction_verify.py 30 correction-candidates.txt
python3 -B correction_verify.py 40 --sieve
python3 -B boundary.py
~~~
