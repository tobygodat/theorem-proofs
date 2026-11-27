# Which squarefree parts force twin primes?

Every positive integer has a unique expression $n=cu^2$ with $c$
squarefree and $u>0$. The following classification uses
$\tau=\sigma_0$. All obstructions are unconditional. The existence
statements are for each fixed window and assume Schinzel's Hypothesis H.

| Squarefree part $c$ | Consequence for $n=cu^2$ |
| --- | --- |
| $c=1,2,3,5,6,10$ | Every $n>10^5$ fails. |
| $c=7,14,15,21,30,42$ | Every full candidate above $10^5$ has $u-1,u+1$ both prime. Each fixed window can pass with both prime. |
| Every other squarefree $c$ | Each fixed window can pass with $u+1$ the square of an unbounded prime. It can also pass with $u-1,u+1$ both prime. |

Thus the six coefficients in the middle row are exactly the squarefree
parts for which sufficiently long fixed windows can require two
neighboring primes without already ruling out the square family, under H.
[Unconditional Lean proof](Powers.lean) · [Kernel output](kernel.log)

## Necessity

The first row has $4\tau(c)>c+2$ and follows from the
[unconditional power obstruction](README.md#a-uniform-unconditional-bound).
The middle row consists of the squarefree $c$ satisfying
$4\tau(c)\le c+2<6\tau(c)$. Any $c$ with $6\tau(c)>c+2$
has $c<144$ by $\tau(c)\le2\sqrt c$. Direct enumeration below that
bound gives exactly the twelve entries in the first two rows.

For any squarefree $c$, if $A$ is composite and $A>c p^2$ for every
prime $p\mid c$, then $\tau(cA)\ge3\tau(c)$. If $\gcd(c,A)=1$, this
is multiplicativity and $\tau(A)\ge3$. Otherwise choose a prime
$p\mid\gcd(c,A)$. Squarefreeness gives $2\tau(cp)=3\tau(c)$.
Since $A/p>cp$, the divisors of $cp$ and their $(A/p)$-multiples
give at least $2\tau(cp)$ divisors of $cA$.

For a middle-row coefficient, $c p^2\le2058$. If $cu^2>10^5$ passes
its first 24 shifts, $360360\mid cu^2$. This forces $u$ even since
$8\mid360360$ and $8\nmid c$. It also forces $u>2060$: checking
$0\le u\le2060$ for the six coefficients gives only $u=0$. Both
arithmetic claims are checked in Lean. Hence $u-1,u+1$ are coprime
and greater than 2058. Take $A$ to be either factor and $B$ the
other. Since $B>c$ and $\gcd(A,B)=1$, $B\nmid cA$. Consequently
$\tau(cAB)\ge2\tau(cA)$. If $A$ were composite, then
at shift $c$ we would have
$$\tau(n-c)=\tau(cAB)\ge6\tau(c)>c+2.$$
Thus a window through $\max(24,c)$ suffices to force both primes.

## Conditional constructions

For $c$ in the second or third row, use $u=K!t$ and ask for $u-1,u+1$
to be prime together with the normalized factors of $cu^2-k$. The
quadratic has a rational root only when $k=cb^2$ with $b$ an integer,
since the reduced denominator of $k/c$ divides squarefree $c$.
At such shifts $4\tau(k)\le k+2$ because $c$ does not belong to
the divisor-closed exceptional set $\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$.
All other shifts have $2\tau(k)\le k+2$. The [normalization at an
integer root](README.md#from-polynomial-factors-to-fixed-windows)
proves the twin-prime construction.

It remains to show that the twin conclusion can fail for every coefficient
in the third row. Take a prime $q$ and set $u=q^2-1$ and $n=c(q^2-1)^2$.
Normalize the polynomial factors at $q=1$, a root of $n$, and include
the prime form $q$ itself. We have $6\tau(c)\le c+2$ and $c\ge11$.
For $r=k/c$, the monic shifted quartic is
$$X^4-2X^2+1-r.$$
It is irreducible unless $r=b^2$ for an integer $b\ge1$. A rational
root would make $r$ a rational square. In a product of two monic
quadratics with opposite linear coefficients, the missing linear term
forces either both linear coefficients zero or equal constant terms.
In the first case $r$ is a rational square. In the second case $1-r$
is a rational square. For $r>1$ it is negative. For $0<r<1$ it lies
strictly between 0 and 1 and its reduced denominator divides squarefree
$c$, so it cannot be a square. Finally a rational square $k/c$ must
be an integer square, by the same denominator argument.

The irreducible shifts cost at most $2\tau(k)$. At $b=1$ the shifted
polynomial is $cq^2(q^2-2)$, giving at most $6\tau(c)\le c+2$.
For $b\ge2$ the factors are $X^2-(1+b)$ and $X^2+b-1$. The latter
is irreducible. At $b=2$ both are irreducible and $4\tau(4c)\le4c+2$.
For $b\ge3$ there are at most three irreducible factors, and
$$
8\tau(cb^2)\le \tfrac43(c+2)(2b-1)
   \le \tfrac53c(2b-1)\le c b^2 .
$$
Here $\tau(b^2)\le2b-1$ by divisor pairing and $5(2b-1)\le3b^2$ for
$b\ge3$. Hypothesis H now gives arbitrarily large prime $q$ passing
the prescribed window with $u+1=q^2$.

## Unconditional search on all six twin-prime branches

Two independent implementations excluded every $cu^2>24$ in the
middle row for $1\le u\le10^{14}$. The largest endpoint is
$42\cdot10^{28}$. Let $s$ be the least integer with $M\mid cs^2$.
Then $M\mid cu^2$ iff $s\mid u$, by prime valuations. Write $u=st$
and $A=cs^2$. For $t\ge2$, the [modular exclusion](forced-branches.md#search-in-the-square-subfamily)
uses $(p\gcd(A,k))^2<4A-k$; the case $t=1$ and all $cu^2\le10^5$
are tested directly. A failure for an eliminated $u\pm1$ is certified
by the twin-prime theorem using shifts through $\max(24,c)$.

| $c$ | $s$ | Multiples of $s$ | Survivors through prime 997 | Largest individually needed shift in C++ |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 8,580 | 11,655,011,655 | 1,991 | 28 |
| 14 | 4,290 | 23,310,023,310 | 8,067 | 40 |
| 15 | 12,012 | 8,325,008,325 | 2,286 | 26 |
| 21 | 8,580 | 11,655,011,655 | 3,925 | 25 |
| 30 | 6,006 | 16,650,016,650 | 24,082 | 40 |
| 42 | 4,290 | 23,310,023,310 | 32,516 | 26 |

Across all six rows, a shift at most 42 suffices for every $cu^2>24$ in
the range. Both implementations returned the same survivor counts with
zero unresolved. The Python search tests three trial-prime cutoffs in
sequence and can find a later failing shift first. [Python results](twin-square.log)
· [C++ results](square-check.log)

~~~sh
python3 -B research/second/algebra/twin_square_search.py 100000000000000 --all
c++ -std=c++17 -O3 research/second/algebra/square_check.cpp -o research/second/algebra/square-check
research/second/algebra/square-check
~~~
