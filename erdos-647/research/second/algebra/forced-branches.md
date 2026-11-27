# Six necessary shapes at shift 21

Write $M=360360$. Passing every shift through 24 for $n>10^5$ forces
$M\mid n$. A short independent certificate checks every nonzero residue
modulo $M$. For each residue it finds a shift $1\le k\le24$ and a
divisor $d\mid M$ with $d\mid n-k$, $d^2+k<10^5$ and
$2\tau(d)>k+2$. The divisors of $d$ and their complementary divisors
in $n-k$ give the violation. [Verifier](descent.py) · [Output](descent.log)

Write $n-21=3\cdot7^e R$ with $7\nmid R$. Then $e\ge1$, $3\nmid R$
and $R\equiv-1\bmod3$ since $9\mid n$ and $7\equiv1\bmod3$.
Thus $R$ is neither 1 nor a square. The shift-21 budget is
$2(e+1)\tau(R)\le23$. If $R$ is a prime, $1\le e\le4$. If it is
composite, $e=1$ and $\tau(R)\le5$, so it is a product of two distinct
primes or a prime cube. The resulting six shapes cover every full
candidate above $10^5$. [Prior shift-21 reduction](../../frontier/README.md#the-cubic-cofactor-at-shift-21)

| Shapes | Parameters |
| --- | --- |
| $n=21(1+7^j q)$, $j=0,1,2,3$ | Prime $q\notin\{3,7\}$ |
| $n=21(1+p q)$ | Distinct primes $p,q\notin\{3,7\}$ |
| $n=21(1+q^3)$ | Prime $q\notin\{3,7\}$ |

For **each** of the six shapes and each fixed $K$, Schinzel's Hypothesis H
gives infinitely many parameters passing every $k\le K$. For the four
linear shapes the weaker Dickson conjecture suffices. This directly
precludes a fixed-window contradiction on any of the six branches under
the stated hypothesis.

## The four linear shapes

Fix $j$ and let $b_j=21(7^j-1)$. For the parameter $q$, impose the
7-adic center $-1$ and the center $-1/7^j$ at all other primes through
$K+7$. These are units at the indicated primes. The corresponding centers
for $n$ are $-b_j$ at 7 and 0 elsewhere. Choose the prime powers larger
than $K+b_j+1$ and take the CRT progression. For $k\le K$ its fixed factor
in $n-k$ is exactly
$$D_j(k)=7^{v_7(k+b_j)}\,k/7^{v_7(k)}.$$
The affine forms $q$ and $(n-k)/D_j(k)$ are units at the prescribed
primes. At any other prime all slopes are units and there are at most
$K+1$ roots. Delete repeated forms if necessary. Dickson gives prime
values simultaneously, so $\tau(n-k)\le2\tau(D_j(k))$.

For $1\le k<2^{16}$ the [integer checks](check.py) give
$2\tau(D_j(k))\le k+2$ in all four cases.
For $2^m\le k<2^{m+1}$ and $m\ge16$, we have
$k+b_j<2^{m+2}$, $v_7(k+b_j)+1\le m+2$ and
$2\tau(D_j(k))\le4(m+2)\sqrt{k}\le k$.
The last inequality holds at $m=16$ and continues by induction.

## The semiprime and cubic shapes

Choose $n=21u^2$. Requiring $u-1$ and $u+1$ both prime gives
$(n-21)/21=(u-1)(u+1)$. On $u=K!t$, adjoin those two polynomials to
the [normalized factor tuple](README.md#from-polynomial-factors-to-fixed-windows)
for $21u^2-k$. Their constant terms are $-1$ and $1$. Reducibility
occurs precisely at $k=21b^2$, $b$ a positive integer, because 21 is
squarefree. At these shifts $4\tau(k)\le k+2$: none belongs to
$\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$. At all other shifts the
bound is $2\tau(k)\le k+2$. Hypothesis H gives the required square
subfamily with both prime factors growing. For the cubic shape apply the
[odd-exponent classification](README.md), or use the [direct cubic proof](../../frontier/README.md#the-cubic-cofactor-at-shift-21).

In fact **every** full candidate $n=21u^2>10^5$ would give such a twin
prime pair. We may take $u>0$. From $M\mid21u^2$ one gets
$8580=2^2\cdot3\cdot5\cdot11\cdot13\mid u$.
The odd integers $u-1,u+1$ are coprime, prime to 3, and both exceed
$7^3$. If 7 divides either, the linear cases with $e\ge2$ require
the other to contribute the entire prime $R$, leaving only
$7^{e-1}\le7^3$ for the first, a contradiction. Thus $e=1$ and
$4\tau(u-1)\tau(u+1)\le23$, which forces both to be prime.

## Search in the square subfamily

Every $n=21u^2>24$ with $1\le u\le10^{14}$ fails, through
$n=2.1\cdot10^{29}$. Small $n\le10^5$ are checked directly. Write
$u=8580t$ for the rest and let $A=21\cdot8580^2$.
At a shift with $4\tau(g)>k+2$, $g=\gcd(A,k)$, a prime
$17\le p\le997$ dividing $n-k$ supplies the divisor $pg$. Since
$(pg)^2<A-k\le n-k$, complementary divisors give the strict violation.
All the primes of $A$ are at most 13. The trial shifts can be found
within $k<4\tau(A)$, since $\tau(g)\le\tau(A)$. A prime dividing
$u-1$ or $u+1$ also rules out $u$ by the preceding theorem.

Of the 11,655,011,655 positive multiples of 8580, exactly 823,648,010
survived primes 17, 19 and 23. After primes through 997 only 3,925
remained. An independent C++ implementation tests each retained index
individually after sieving on 17, 19, 23 and 29. It found the same 3,925
and gave a failing shift **at most 25** for every one. The Python
implementation uses a segmented sieve and certifies them all at shifts
through 189. A partially factored
positive integer with known prime powers of divisor product $T$ and
remaining coprime cofactor $r>1$ has at least $2T$ divisors.
[Python verifier](twin_square_search.py) · [Enumeration output](twin-square.log)
· [C++ verifier](square_check.cpp) · [Independent output](square-check.log)

Run from the workspace root.

~~~sh
python3 -B research/second/algebra/check.py
python3 -B research/second/algebra/descent.py
python3 -B research/second/algebra/twin_square_search.py 100000000000000
c++ -std=c++17 -O3 research/second/algebra/square_check.cpp -o research/second/algebra/square-check
research/second/algebra/square-check
~~~
