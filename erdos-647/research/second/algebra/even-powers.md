# All exponents in the minus-power family

Fix positive integers $c$ and $d\ge2$. Consider $n=c(q^d-1)$ for prime
parameters $q$ tending to infinity. The following are exactly the cases
with an eventual fixed-window obstruction, assuming Hypothesis H for the
existence direction. All the stated failures are unconditional.

| Condition on $d$ | Additional excluded coefficients $c$ |
| --- | --- |
| $2\mid d$ | $1,2,3,4,6,8,16,25,32$ |
| $4\mid d$ | $9$ |
| $8\mid d$ | $5,7,10,12,14,24$ |

The rows accumulate. For every other pair $(c,d)$ and every fixed $K$,
Hypothesis H gives infinitely many prime $q$ passing the first $K$ shifts.
This includes every coefficient when $d$ is odd and every exponent when
$c>32$. The [odd exponent proof](README.md) and [quadratic proof](quadratics.md)
give the two starting cases.

## Why the exclusions occur

When $2\mid d$, substitute $q^{d/2}$ for the parameter in the nine
[quadratic exclusions](quadratics.md). The structural implication used there
follows already from shifts up to 24: these are the only shifts used by
the successive doubling arguments in Tölö's proof through
the divisibility $360360\mid n$. [Pinned source](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L83-L323)

When $4\mid d$ and $c=9$, every odd prime $q$ gives $16\mid n$ since
$q^4\equiv1\bmod16$. With $y=q^{d/2}$ the polynomial at $k=16$ is
$(3y-5)(3y+5)$. Apply the two-factor proof in the quadratic note with
$k=B=16$, $b=5$ and $d$ there equal to 3; its size tests hold for $y\ge852$.

When $8\mid d$, let $y=q^{d/8}$ and $k=15c$. Then
$$
 n-k=c(y^8-16)
 =c(y^2-2)(y^2+2)(y^2-2y+2)(y^2+2y+2).
$$
The four factors are pairwise coprime for odd $y$. They are odd, the first
pair differs by 4, and the second pair differs by $4y$ and is coprime to
$y$. The two cross differences involving $y^2+2$ are $\pm2y$. For
$y^2-2$, a common odd prime divisor of a cross pair implies
$y\equiv\pm2$, hence would divide $2$. For $q>5$, $q^d\equiv1\bmod15$.
Divide each of the four factors by its gcd with 15. The resulting pairwise
coprime positive factors have product $(q^d-16)/15$ and each exceeds $15c$
for sufficiently large $q$. The divisor-block bound gives
$\tau(n-15c)\ge16\tau(15c)>15c+2$ for all six coefficients in the last row.

## A uniform bound on the number of factors

At shift $k\ge1$ write $r=1+k/c$, let $h$ be the gcd of its nonzero
prime valuations in absolute value, $g=\gcd(d,h)$, and $e=d/g$.
Write $r=(b/a)^g$ with coprime $b>a\ge1$, so $c=Aa^g$ and
$k=A(b^g-a^g)$. Let $R$ be the number of rational irreducible factors of
$X^d-r$. All factors occur once. The modulus of the constant term of a
monic rational factor of degree $m$ is $(b/a)^{m/e}$. It is rational, so
$e\mid m$ and $R\le g$, since $\gcd(e,h/g)=1$.

For each $j\mid g$, factor $X^e-(b/a)\zeta_j$ over the field of a
primitive $j$-th root. The [constant-term argument](README.md#counting-irreducible-factors)
shows that every factor degree $m$ satisfies $e\mid 2m$. Thus each $j$
gives at most two rational factors of $X^d-r$. Indeed the rational orbit
of a root projects transitively to the conjugates of $\zeta_j$, and over
each fiber its intersection is an orbit over $\mathbb Q(\zeta_j)$.
At $j=1,2$ the constant term itself is rational, hence $e\mid m$, so
these indices each give just one factor. For odd $e$ every index gives
one. In particular
$$
 R\le\min\{g,\,2\tau(g)-1-\mathbf1_{2\mid g}\},\qquad
 R=\tau(g)\quad(e\ \text{odd}).
$$

When $(a,b)=(1,2)$ improve the bound further to
$R\le\tau(g)+\#\{j\mid g:4\mid j\}$. Indeed if $4\nmid j$, put
$m$ equal to its odd part. The field is $\mathbb Q(\zeta_m)$. Splitting
would give a factor of degree $e/2$ with constant term $\sqrt2\,w$ for
a root of unity $w$, by multiplying its roots. Then $w^2$ lies in
$\mathbb Q(\zeta_m)$ and has order dividing $2m$. This follows since the
presence of a root of order $t$ would imply
$\phi(\operatorname{lcm}(m,t))=\phi(m)$. Thus $w$ belongs to
$\mathbb Q(\zeta_{4m})$, which would contain $\sqrt2$. An automorphism of
$\mathbb Q(\zeta_{8m})$ with exponent 5 modulo 8 and 1 modulo $m$ fixes
$\mathbb Q(\zeta_{4m})$ and negates $\sqrt2=\zeta_8+\zeta_8^{-1}$.

## The finite arithmetic behind the list

On the progression $q=1+K!t$, the normalization proof gives the budget
$2^R\tau(k)$. For $g=1$ it always fits. For $g\ge2$, given any upper bound
$s$ on $R$, the possible exceptions satisfy
$$
 2^g-1\le\Delta=b^g-a^g\le k<2^{2s+2},\qquad
 b^{g-1}\le\Delta,\qquad
 A\le\left(\frac{2^{s+1}\tau(\Delta)}{\Delta}\right)^2.
$$
These follow from $\tau(k)\le2\sqrt k$ and
$\tau(A\Delta)\le2\sqrt A\,\tau(\Delta)$. Since
$s\le2\tau(g)\le4\sqrt g$, no $g\ge100$ can contribute. The
[verifier](even_check.py) loops over the resulting finite ranges of
$g,b,a,A$, applying the displayed bounds before testing
$2^s\tau(A\Delta)>A\Delta+2$. For $v_2(d)=1,2$ it uses
$v_2(g)\le v_2(d)$ and uses odd $e$ whenever equality holds. For
$8\mid d$ it uses the general upper bound with no restriction on
$v_2(g)$. The only potential exception with $c=9$ is $g=2,k=16$.
The six extra coefficients for $8\mid d$ occur only at $g=4,k=15c$.
[Complete coefficient lists](even-check.log)

## Recovering $c=9$ when $v_2(d)=1$

Write $d=2r$ with $r$ odd. At 2, choose $3q^r\equiv1\bmod2^E$.
Such an odd unit exists since exponentiation by odd $r$ is a bijection
on a finite group of units of order a power of two. At the odd primes
use $q\equiv1$ as in the [quadratic proof](quadratics.md#the-exceptional-coefficient-c9).
Include every prime through $dK+3$, so that every other prime exceeds
the total degree of the forms. With sufficiently large prime powers,
the product of the fixed parts at shift $k$ equals
$D(k)=2^{v_2(k+8)}k_{\rm odd}$. The simultaneous prime specialization
under H costs at most $2^R\tau(D(k))$.

The quadratic computation shows $2\tau(D(k))\le k+2$ everywhere, and
$4\tau(D(k))\le k+2$ except at the thirteen shifts in $\mathcal B$
other than 16 and the shift 120. At these fourteen shifts $(9+k)/9$
is no rational perfect power of exponent greater than one: reduce the
fraction and take the gcd of its prime valuations. Thus $R=1$ there.
The only remaining check is for $R\ge3$, which requires $g\ge3$. Then
$a^g\mid9$ forces $a=1$ and $k=9(b^g-1)$. When $b$ is even, both $k$
and $k+8$ are odd, giving $D(k)=k$; the only previous centered exception
had $g=2$. For odd $b\ge3$, let $j=\lfloor\log_2 k\rfloor$. One has
$\tau(D(k))\le 2(j+2)\sqrt k$ once $k\ge8$.

For $g\ge256$, $j\ge g$, so $R\le4\sqrt j\le j/4$ and
$2(j+2)\le2^{j/4}$, giving the budget. For $g<256$ and $4\nmid g$,
use $s=\tau(g)$ for even $g$ and $s=\min\{g,2\tau(g)-1\}$ otherwise.
All $j$ after the first $J\ge4$ satisfying
$[2^{s+1}(J+2)]^2\le2^J$ pass, since that inequality persists as $j$
increases. The finite verifier tests the 17 odd-base pairs with
$9(b^g-1)<2^J$ that remain. Every pair passes.
