# Thirteen necessary prime cofactors

Let
$$
K=\{1,2,3,4,5,6,8,9,10,12,18,20,24\}.
$$
For a positive integer $n>62520$ divisible by 2520 and $k\in K$, let $D_k$ be the product of the *full* prime powers in $n-k$ supported on primes dividing $k$. Put $D_1=1$ and $c_k=(n-k)/D_k$.

**Lemma.** The thirteen inequalities $\tau(n-k)\le k+2$ for $k\in K$ hold if and only if $2\tau(D_k)\le k+2$ and $c_k$ is prime for every $k\in K$.

Each $k\in K$ divides 2520. Hence $k\mid D_k$ and $\gcd(D_k,c_k)=1$. For every $k\in K$, $4\tau(k)>k+2$. It follows that the inequality implies $\tau(c_k)\le3$.

Here are the possible denominators when *all thirteen* inequalities hold. The last column bounds $D_k$ for the exceptional case $c_k=1$, using just the single inequality at $k$. The possible exponents follow from $2520=2^3 3^2 5\cdot7$. If $v_p(k)<v_p(2520)$, the exponent of $p$ in $n-k$ equals $v_p(k)$. Otherwise that exponent is at least $v_p(k)$. To get the last column, maximize $\prod p^{a_p}$ over those exponents subject to $\prod(a_p+1)\le k+2$.

| $k$ | $D_k$ | Pure smooth maximum |
|---:|:---|---:|
| 1 | 1 | 1 |
| 2 | 2 | 2 |
| 3 | 3 | 3 |
| 4 | 4 | 4 |
| 5 | 5, 25 | 15,625 |
| 6 | 6 | 6 |
| 8 | 8, 16 | 512 |
| 9 | 9, 27, 81 | 59,049 |
| 10 | 10, 50 | 6,250 |
| 12 | 12 | 12 |
| 18 | 18, 54, 162 | 39,366 |
| 20 | 20, 100 | 62,500 |
| 24 | 24, 96 | 12,288 |

The largest sum of $k$ and the last column is 62520, ruling out $c_k=1$. The other composite possibility with at most three divisors is a prime square. The inequality $3\tau(D_k)\le k+2$ can hold only when $D_k=k$ and $k\in\{1,5,9,10,18,20,24\}$. This follows directly from the same exponent bounds. For $k=1,9,18$, the integer $n/k$ is divisible by 4. For $k=5,10,20,24$, it is divisible by 3. Thus $c_k=n/k-1$ is either 3 modulo 4 or 2 modulo 3, ruling out the square. This proves necessity. The converse follows from multiplicativity.

At $k=24$ alone the denominator 48 would also satisfy $2\tau(D_{24})\le26$. It would require $v_2(n)=3$. In that case shift 8 forces $v_2(n-8)=4$, so $n\equiv24\pmod{32}$, making $32\mid n-24$. The budget at 24 now forces $v_2(n-24)=5$. In particular the two branches are $16\mid n$ and $n\equiv56\pmod{64}$.

## Consequences for constructing candidates

- Every solution in the scope of the lemma has $11\cdot13\mid n$. The elements of $K$ represent every nonzero residue modulo 11 and modulo 13. For each of these primes $p$, a nonzero residue of $n$ would give $p\mid n-k$, hence $p\mid c_k$. But $c_k>13$ by the denominator bounds.
- The conditions $2\tau(D_k)\le k+2$ select 2,750 of the 5,400 multiples of 2520 modulo $2^6 3^5 5^3 7=13,608,000$. They give 40 distinct denominator lists. For the 2-part, five residues modulo 64 survive. For the 3-part, $n/9$ modulo 27 may take any residue except 1 or 2. For the 5-part, $n/5$ modulo 25 may take any residue except 1, 2 or 4. The counts multiply to $5\cdot25\cdot22=2750$. The modulus fixes every surviving exponent, since an exponent hitting the cap already exceeds the relevant budget. The elementary enumeration is in [structure.py](structure.py).
- On each of these classes, the thirteen cofactors are an admissible set of affine linear forms. The primes 2, 3, 5 and 7 divide none of them. For $p=11,13$, choose the class parameter to give $n\equiv0\pmod p$. Every larger prime has at most 13 forbidden residues. This admissibility leaves simultaneous primality open.
- On the branch $16\mid n$, shift 16 forces a fourteenth prime. Write $n-16=2^a c$ with $a\ge4$ and $c$ odd. Then $\tau(c)\le18/(a+1)\le3$. Modulo 7, $c\equiv -16/2^a$ is a quadratic nonresidue because 2 is a square and $-1$ is a nonsquare. This excludes both 1 and a square, leaving only a prime. On $n\equiv56\pmod{64}$, shift 16 has $a=3$ and permits two distinct odd prime factors. The search primarily uses this branch.

## Starting the general interval search

For the contiguous interval, [base.py](base.py) independently checks that a solution with $n>6,350,464$ must satisfy $2520\mid n$. For each residue $r$ modulo $M=2^6 3^4 5^2 7^2$ and $1\le k\le64$, the prime exponents in $\gcd(r-k,M)$ give a divisor-count lower bound. If all four exponents fall below their caps, the remaining cofactor is coprime and greater than one because $n-k>M$, allowing the lower bound to be doubled. The successive lifts have 7, 63, 315 and 2,205 surviving residues. All final survivors are multiples of 2520. The same modular reduction appears in the published computational work. [Earlier GPU search](https://github.com/veljjanoski/erdos647)

The thirteen shifts themselves occur as divisor-budget filters in the published GPU search. The equivalence above explains why a divisor of a normalized form is enough to remove the entire residue, including cases that would otherwise need a separate square check. The published seven-prime chain reduction and its density results provide additional context. [GPU method](https://github.com/veljjanoski/erdos647) · [Hughes's proof chain](https://github.com/scottdhughes/erdos647-proof-chain)
