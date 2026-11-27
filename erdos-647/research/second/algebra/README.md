# Power families for the Erdős–Selfridge divisor barrier

A full candidate is an integer $n>24$ with $\tau(n-k)\le k+2$ at every shift
$1\le k<n$. A passing window of length $K$ requires the first $K$ inequalities.
For any fixed $c\ge1$ and odd integer $d\ge3$, the following classifications
concern arbitrarily large parameters. All obstructions are unconditional.
Existence for each fixed window in the remaining cases assumes Schinzel's
Hypothesis H.

| Family | Necessary and conditionally sufficient for every fixed window |
| --- | --- |
| $n=cx^d$, integer $x$ | For every $g>1$ dividing $d$, let $c_g$ be the $g$-th-power-free kernel of $c$. Require $2^{\tau(g)}\tau(c_g)\le c_g+2$. |
| $n=c(q^d-1)$, prime $q$ | Every $c$ qualifies. |
| $n=c(q^d+1)$, prime $q$ | Require both $(d+1)\tau(c)\le c+2$ and $2^{\tau(d)}\tau(2c)\le 2c+2$. |

For $c=21,d=3$ the two left sides in the last row are $16,32$, against budgets
$23,44$. For $c=211,d=105$ the lower bound of $212$ fits the shift-$211$
budget of $213$, but shift $422$ has at least $1024>424$ divisors for every
odd $q>845$. The [quadratic classification](quadratics.md) gives nine
coefficients $c$ for which **every** $n=c(x^2-1)>24$ fails, with $x$ arbitrary.
The [classification for all exponents](even-powers.md) shows which additional coefficients fail when 4 or 8 divides the exponent. The full unbounded problem remains open in these results. Erdős gave the
conditional fixed-window observation for unrestricted integers.
[Erdős, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

The [shift-21 analysis](forced-branches.md) treats six necessary shapes
that together cover every candidate above $10^5$. Each shape admits every
fixed window under H. The [squarefree-part classification](square-kernels.md)
identifies exactly six squarefree coefficients $c$ for which a finite
window can force both $u-1$ and $u+1$ prime at $n=cu^2$ without already
excluding the family, assuming H for existence. Lean verifies the
unconditional twin-prime implication. Two independent computations rule
out every $cu^2>24$ for all six coefficients and $u\le10^{14}$.

The [descent result](descent.md) gives a simultaneous obstruction under
Dickson's conjecture. Arbitrarily long prescribed windows can pass at
$n=360360q$, $q$ prime, while every proper divisor above 24 fails.
For any prescribed finite list of polynomial relations $P(n,m)=0$,
one can also ensure that every related integer $24<m<n$ either fails
at a bounded shift or is a constant root of a relation.

The [prescribed-factor theorem](prescribed-factors.md) allows arbitrary
prime powers above an absolute threshold. For every fixed product $A$
of such powers, Dickson gives every fixed window at $360360Aq$ with
$q$ prime. Unconditionally there are infinitely many integers in
that same prime family whose every failing shift would require two
prime factors above a growing bound.

## A uniform unconditional bound

For $S>0$ and positive $u\nmid S$, one has $\tau(Su)\ge2\tau(S)$. The
divisors of $S$ and their $u$-multiples form disjoint sets of divisors of
$Su$. If $u_1,\ldots,u_r>S$ are pairwise coprime, it follows that
$\tau(S\prod u_i)\ge2^r\tau(S)$. At each step the next $u_i$ cannot divide
$S\prod_{j<i}u_j$. Also $\tau(cx^d)\ge(d+1)\tau(c)$ for $x>c>0$, since the
$x^j$-multiples of the divisors of $c$ occupy disjoint intervals for
$0\le j\le d$. In particular, a candidate $n=h+cx^d$, $h>0$, $x>c$, must
have $(d+1)\tau(c)\le h+2$.

**Cyclotomic bound.** For every $c,d\ge1$ and $x>2c+1$,
$$
  \tau\big(c(x^d-1)\big)\ \ge\ 2^{\tau(d)}\tau(c).
$$
When $x,d$ are odd and $x>4c+1$, the right side increases to
$2^{\tau(d)}\tau(2c)$. Both thresholds are uniform in $d$.

Factor $x^d-1=\prod_{j\mid d}\Phi_j(x)$. For $j>2$, all prime divisors of
$\Phi_j(x)$ give multiplicative order $j$ for $x$ modulo that prime, with one
possible exception. The greatest prime factor $P$ of $j$ can occur to
exponent one as an imprimitive factor.

For an odd prime $p\nmid x$, put $f=\operatorname{ord}_p(x)$. The valuation
of $x^n-1$ vanishes unless $f\mid n$ and at $n=ft$ is
$v_p(x^f-1)+v_p(t)$. Indeed the binomial expansion preserves the valuation
when the exponent is multiplied by a number coprime to $p$, and increases it
by one when the exponent is multiplied by $p$. The contributions to this
valuation from the cyclotomic factors are $v_p(x^f-1)$ at index $f$, one at
each $fp^a$ for $a\ge1$, and zero elsewhere. These contributions sum to the
given valuation for every $n$, so induction proves the formula. Since
$f\mid p-1$, $p$ is the greatest prime factor of each $fp^a$. For odd $x$,
the contributions of 2 are $v_2(x-1)$ at 1, $v_2(x+1)$ at 2, and one at
every higher power of two. This follows by repeatedly factoring $x^{2m}-1$,
since odd powers preserve the valuation of $x-1$ and $x^{2a}+1\equiv2\bmod8$
for $a\ge1$. For even $x$ there is no factor of 2.

Delete that single imprimitive prime from $\Phi_j(x)$ when it occurs. The
remaining $U_j$ are pairwise coprime for $j>2$ and are coprime to $x^2-1$.
Taking absolute values over the primitive $j$-th roots gives
$$
 U_j>\frac{(x-1)^{\phi(j)}}{\phi(j)+1}\ge\frac{(x-1)^2}{3}>c.
$$
Here $P-1\le\phi(j)$, $\phi(j)\ge2$, and $a^t/(t+1)$ increases for
$a\ge2$, $t\ge2$. Use $x-1,x+1$ at indices 1 and 2 when $x$ is even.
For odd $x$, use $(x-1)/2,(x+1)/2$, which are consecutive and exceed $c$.
Include just the indices dividing $d$. The resulting coprime factors prove
the first bound. If $x,d$ are odd and $x>4c+1$, reserve the unused factor 2
in $x-1$ for $2c$. Every retained factor exceeds $2c$.

Let $B=\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$. These are precisely the
$k\ge1$ with $4\tau(k)>k+2$. Above 63, pairing divisors gives
$4\tau(k)\le8\sqrt{k}\le k$, and the rest is a finite table. The set $B$ is
closed under positive divisors.

For $c\in B$ and every exponent $e\ge2$, the representation $n=cx^e$ is
impossible for a full candidate above $10^5$. Tölö's divisibility
$360360\mid n$ gives $1001\mid x$ since $7,11,13$ divide none of the
coefficients. Thus $x>2c+1$ and shift $c$ fails. The [Lean proof](Powers.lean)
proves this result independently of cyclotomic theory and also proves the
general shifted-power obstruction.
[Structural theorem](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318)

## Counting irreducible factors

For positive rational $r\ne1$ let $h$ be the greatest common divisor of the
absolute nonzero prime valuations of $r$. Put $g=\gcd(d,h)$ and $e=d/g$.
For odd $d$, the polynomial $X^d-r$ has exactly $\tau(g)$ irreducible factors
over the rationals, each of multiplicity one. The same holds for $X^d+r$ by
substituting $-X$. For $r=1$ use $g=d$ and the ordinary cyclotomic factors.

Write $r=v^g$. For each $j\mid g$, choose a primitive $j$-th root $\zeta$.
In $\mathbb Q(\zeta)[X]$, consider $X^e-v\zeta$. For a monic factor of
degree $m>0$ and constant term $z$, taking absolute values of its roots
gives $z\bar z=v^{2m/e}$. Every automorphism of the cyclotomic field commutes
with complex conjugation. It takes the factor to a monic factor of
$X^e-v\zeta'$ whose roots have the same absolute value. Thus $z\bar z$ is
rational. The valuations of $v$ have greatest common divisor $h/g$,
coprime to $e$. Consequently $e\mid2m$, and since $e$ is odd, $e\mid m$.
This proves irreducibility over $\mathbb Q(\zeta)$. A root $\alpha$ satisfies
$\zeta=\alpha^e/v$, hence has degree $e\phi(j)$ over $\mathbb Q$. There is
exactly one rational irreducible factor for each $j\mid g$.

Suppose $g>1$ is odd and $k$ is a positive multiple of $b^g-a^g$ or
$b^g+a^g$ for coprime $b>a\ge1$. If $2^{\tau(g)}\tau(k)>k+2$, then
$g=3$, the sum is $2^3+1^3=9$, and $k\in\{9,18\}$. Indeed $k\ge2^g-1$
while $\tau(k)\le2\sqrt{k}$ implies $k<2^{2\tau(g)+2}$. For $g\ge25$,
$g\ge4\sqrt{g}+3\ge2\tau(g)+3$. Checking the odd $3\le g<25$ leaves 3
and 5. Both have $\tau(g)=2$, so $k\in B$. Below 25 the positive cube
differences are 7 and 19, neither dividing an element of $B$. The only
coprime positive cube sum with unequal bases below 25 is 9. Fifth powers
give no relevant sums or differences. [Integer checks](check.py)

## From polynomial factors to fixed windows

Hypothesis H asserts simultaneous primality infinitely often for a finite
family of distinct nonconstant irreducible integer polynomials with positive
leading coefficients whose product has no fixed prime divisor. Let $F$ have
an integer root $x_0$. Factor $F(X)-k$ as a signed integer content times
primitive irreducible polynomials $G_i(X)$ with positive leading coefficients
and exponents $m_i$. Each $|G_i(x_0)|$ divides $k$ because $F(x_0)-k=-k$.
Set $x=x_0+K!t$ and divide each $G_i(x)$ by $|G_i(x_0)|$. For $k\le K$
the resulting polynomials are integral, irreducible and have values $\pm1$
at $t=0$. Delete duplicates. Hypothesis H gives infinitely many simultaneous
prime values, and $\tau(ab)\le\tau(a)\tau(b)$ gives
$$
               \tau(F(x)-k)\le\tau(k)\prod_i(m_i+1).
$$
If $x_0=\pm1$, include the polynomial $x$ to require prime parameters.

For $F(x)=cx^d$, each $g>1$ dividing $d$ gives $n=c_g y^g$, with
$y=(c/c_g)^{1/g}x^{d/g}$. The cyclotomic bound at shift $c_g$ proves
necessity. Conversely take $x_0=0$ and use the above $g$ for $r=k/c$.
If $g=1$, then $2\tau(k)\le k+2$ since every proper divisor is at most
$k/2$. Otherwise $k=c_g b^g$ for some $b\ge1$. At $b=1$ use the stated
budget. For $b>1$, put $Y=b^g\ge8$. The budget implies $c_g\ge7$ since
$4\tau(c_g)\le c_g+2$. Thus
$$
  2^{\tau(g)}\tau(k)\le(c_g+2)\tau(Y)
       \le(c_g+2)(Y/2+1)\le c_gY+2.
$$

For $F(q)=c(q^d-1)$ choose $x_0=1$. At shift $k$ the rational number
$1+k/c>1$ equals $(b/a)^g$ for coprime $b>a$. Thus $a^g\mid c$ and
$b^g-a^g\mid k$. The difference case above gives the budget for $g>1$.
The irreducible case always passes.

For $F(q)=c(q^d+1)$ choose $x_0=-1$. Shifts $c,2c$ give $cq^d,c(q^d-1)$.
The uniform lower bounds prove necessity for primes $q>4c+1$, and the two
budgets suffice on the Hypothesis H progression at these shifts. Elsewhere
put $r=|k/c-1|\ne0,1$. For $k<c$ a nontrivial $g$ gives $a^g-b^g\mid k$
with $a>b$. For $k>c$ it gives $a^g+b^g\mid k$ with unequal coprime bases.
The sole possible obstruction is $g=3$, $\{a,b\}=\{1,2\}$ and $k=9$ or 18.
Writing $c=Aa^3$ gives $k=9A$, hence $c$ is one of $1,2,8,16$. Each
violates the first budget since $d+1\ge4$. This proves the table.

## What the prime chains can force

Assume Dickson's conjecture for linear forms. Fix a length $K$, finitely many
integer shifts $h$, and a coefficient bound $C$. Infinitely many integers
pass all $K$ shifts while admitting **none** of the representations
$n=h+cx^e$ for those $h$, $1\le c\le C$, $e\ge2$, even with integer $x$.

Enlarge the window to $J$ to include all positive $h$ and put $n=J!t$.
Require $n/j-1$ prime for every $1\le j\le J$. For each nonpositive $h$ take
a different prime $p_h>C+J+|h|+1$. Use CRT to set
$n\equiv h+p_h\bmod p_h^2$. These primes are coprime to $J!$ and divide
none of the linear forms on the new progression. At every other prime $t$
can be zero modulo that prime, so all forms can have residue $-1$. Dickson
applies. For positive $h$, the factorization $n-h=h(n/h-1)$ contains a
prime exceeding $C$ to exponent one for all sufficiently large $n$.
For nonpositive $h$ use $p_h$. This proves the assertion for all exponents.

There is an unconditional restriction on attempts to find a failing shift
by solving a fixed equation. Suppose $n=F(t)$ tends to infinity and is
polynomially bounded in the positive integer $t$. Fix finitely many nonzero
polynomials $P_i(T,U)$ over the integers. For all sufficiently large $t$,
**every** failing shift $k$ satisfying some $P_i(t,k)=0$ belongs to a fixed
finite set. Write $P_i(T,k)=\sum_j a_j(k)T^j$. If all coefficients
vanish, $k$ is a root of a fixed nonzero coefficient polynomial. Otherwise
a positive integer root $t$ is at most $1+\max_j |a_j(k)|$ by the root
bound and integrality of the nonzero leading coefficient. Hence
$t\ll(1+k)^D$ for fixed $D$. But a failing shift has
$k<\tau(n-k)\ll_\epsilon n^\epsilon$ for every $\epsilon>0$, a
contradiction for small $\epsilon$. The last divisor estimate follows by
bounding $a+1\le p^{\epsilon a}$ at large primes and taking the finite
product of the local maxima at the others.

## Replay

From the workspace root:

~~~sh
python3 research/second/algebra/check.py
python3 research/second/algebra/even_check.py
bash research/frontier/kernel/replay.sh research/second/algebra/Powers.lean
~~~

[Finite arithmetic output](check.log) · [Lean 4.33.1 axiom reports](kernel.log)
