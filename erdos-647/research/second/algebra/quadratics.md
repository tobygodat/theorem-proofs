# A complete fixed-window classification for scaled squares minus a constant

Exactly nine coefficients
$$
               c\in\{1,2,3,4,6,8,16,25,32\}
$$
have the following unconditional exclusion: every integer $n=c(x^2-1)>24$
fails the Erdős–Selfridge divisor inequality. For **each other positive
integer** $c$, Schinzel's Hypothesis H implies that for every fixed $K$ there
are infinitely many primes $x$ for which $c(x^2-1)$ passes all shifts
$1\le k\le K$. This classifies eventual fixed-window obstructions. The
conditional conclusion allows the required parameter to grow with $K$.

## The nine unconditional exclusions

For $n>100000$ use Tölö's $360360\mid n$. In each row of the following
table $k$ divides $360360$, $4\tau(k)>k+2$, $c=A d^2$, and $k=A(b^2-d^2)$.
The integers $b,d$ are positive. Write $B=b^2-d^2$.
[Structural theorem](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318)

| $c$ | $k$ | $A$ | $d$ | $b$ | $X$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 1 | 1 | 2 | 35 |
| 2 | 6 | 2 | 1 | 2 | 71 |
| 3 | 9 | 3 | 1 | 2 | 107 |
| 4 | 12 | 4 | 1 | 2 | 143 |
| 6 | 18 | 6 | 1 | 2 | 215 |
| 8 | 10 | 2 | 2 | 3 | 149 |
| 16 | 9 | 1 | 4 | 5 | 202 |
| 25 | 24 | 1 | 5 | 7 | 1612 |
| 32 | 18 | 2 | 4 | 5 | 404 |

Suppose $x\ge X$. Each row satisfies $dx-b>kB$ and $dx+b>2bkB$. Since
$k\mid n-k=A(dx-b)(dx+b)$, let $g_1=\gcd(dx-b,B)$ and $g_2=B/g_1$.
Then $g_2\mid dx+b$. Set $u=(dx-b)/g_1$ and $v=(dx+b)/g_2$.
We have $n-k=kuv$, $u>k$ and $v>2bk$. If $v\mid ku$, then $v$ divides
both $k(dx-b)$ and $k(dx+b)$, hence divides $2bk$, impossible.
Counting disjoint divisor sets first with $u\nmid k$ and then with
$v\nmid ku$ gives $\tau(n-k)\ge4\tau(k)>k+2$.

For the finite part take
$x\le\max(X-1,\lfloor\sqrt{\lfloor100000/c\rfloor+1}\rfloor)$, omitting
$n\le24$. Across all nine rows this leaves 3,436 pairs. For each, the
[verifier](check.py) tests $360360\nmid n$ when $n>100000$ or finds a
shift $k\le1000$ with more than $k+2$ divisors by integer trial division.
The [output](check.log) gives the count by row. Negative parameters produce
the same $n$ as their absolute values.

## A centered progression for other coefficients

Let $\mathcal B=\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$, the set where
$4\tau(k)>k+2$. On $x=1+K!t$ the [normalization argument](README.md#from-polynomial-factors-to-fixed-windows)
proves the conditional conclusion whenever $cX^2-c-k$ is irreducible for
all $k\in\mathcal B$. At each irreducible shift the budget is $2\tau(k)$,
and at every reducible shift the two distinct factors cost at most
$4\tau(k)$.

Reducibility occurs precisely when $(c+k)/c=(b/d)^2$ in lowest terms.
Then $c=A d^2$ and $k=A(b^2-d^2)$ for some positive integer $A$,
so $b\le b^2-d^2\le k\le24$. Enumerating these possibilities gives

| $c$ | Reducible shifts in $\mathcal B$ |
| ---: | --- |
| 1 | 3, 8, 24 |
| 2 | 6, 16 |
| 3 | 9, 24 |
| 4 | 5, 12 |
| 6 | 18 |
| 8 | 10, 24 |
| 9 | 16 |
| 16 | 9, 20 |
| 25 | 24 |
| 32 | 18 |

## The exceptional coefficient $c=9$

At $k=16$, $9x^2-25=(3x-5)(3x+5)$. The centered progression unnecessarily
forces $16\mid n$. Use the 2-adic center $3x=1$ instead. For a fixed $K$,
take all primes $p\le 2K+3$, including 2 and 3. At each odd $p$ prescribe
$x\equiv1\bmod p^{e_p}$. At 2 prescribe $3x\equiv1\bmod2^{e_2}$.
Choose powers greater than $K+8$. CRT gives a progression $x=x_0+Mt$
with $M=\prod p^{e_p}$. Then for $1\le k\le K$ the part of $9x^2-9-k$
supported at these primes is exactly
$$
                  D(k)=2^{v_2(k+8)}k_{\mathrm{odd}} .
$$
At odd $p$ the shifted value is congruent to $-k$; at 2 it is congruent
to $-(k+8)$. All the valuations are below their caps.

For each primitive irreducible factor $G$ of $9X^2-9-k$, divide
$G(x_0+Mt)$ by its part supported at these primes, using the positive
divisor of $|G(x_0)|$. Every prescribed $p$ gives a unit after this
division, as its valuation was fixed below $e_p$. At each remaining prime
the change of variable is invertible and the primitive polynomials stay
nonzero modulo $p$. Their product, together with the factor $x$ requiring
a prime parameter, has degree at most $2K+1<p$. Thus there is no fixed
prime divisor. The polynomial contents divide $\gcd(9,k)$ and are included
in $D(k)$. Hypothesis H now gives simultaneous prime values and
$\tau(n-k)\le2\tau(D(k))$ at an irreducible shift, or
$\tau(n-k)\le4\tau(D(k))$ at a reducible one.

For every $k$, $2\tau(D(k))\le k+2$. The exceptional set for
$4\tau(D(k))\le k+2$ is exactly
$(\mathcal B\setminus\{16\})\cup\{120\}$. The [integer check](check.py)
covers $1\le k<2^{16}$. For $2^j\le k<2^{j+1}$, $j\ge16$, one has
$$
  4\tau(D(k))\le8(j+2)\sqrt{k}\le k.
$$
Indeed $k+8<2^{j+2}$, and $8(j+2)\le2^{j/2}$ holds at 16 and then
increases more slowly than the right side. None of the exceptional $k$
has $9+k$ square. Hence every reducible shift passes its four-factor bound.

For comparison, a full candidate $n=c(x^{2r}+1)>100000$ with $r\ge1$
requires $2772\mid c$. The forced part $9\cdot7\cdot11$ cannot divide a
square plus one at any of its prime bases, and a square plus one contains
at most one factor of 2. Thus $4\cdot9\cdot7\cdot11$ must divide $c$.
