# Finite-window descent tests

Assume Dickson's conjecture for affine prime tuples. Fix a window length
$K$ and a finite collection of rational functions $f$ such that
$f(x)\to+\infty$ and $f(x)<x$ for all sufficiently large $x$. Infinitely
many $n=360360q$, $q$ prime, have all three properties:

1. Every shift $1\le k\le K$ passes.
2. Every proper divisor of $n$ greater than 24 violates the inequality at
   some shift at most 24.
3. For each $f$ whose value $f(n)$ is integral, that value violates the
   inequality at a shift bounded in terms of the collection, independently
   of $K$.

The same holds for the floors or ceilings of any finite list of positive
rational affine functions which eventually grow and remain below $x$
after rounding. More generally one may prescribe any finite list of
polynomial relations $P(n,m)=0$. For the constructed integers, every
related integer $24<m<n$ either fails at a bounded shift or is one of
the explicitly identifiable constant roots of the relations. The
conclusion concerns deductions from fixed windows.
An implication using the full candidate hypothesis has an additional
premise.

## Constructing the progression

Put $M=360360$, $b=229M$ and let $s(m)$ denote the part of $m$ supported
on $2,3,5,7,11,13$. Put $r(m)=m/s(m)$. Use the local center $-b$ at
these six primes and $-4$ at every larger prime. The resulting fixed part
of $n-k$ on a sufficiently fine progression is
$$D(k)=s(k+b)r(k+4).$$
The verified [profile inequality](../../obstruction/obstruction.md#a-fixed-prime-sieve-can-miss-every-shift)
gives $2\tau(D(k))\le k+2$ for every $k\ge1$. We also have
$\tau(D(k))=o(k)$: the two displayed factors are each $O(k)$, and
$\tau(t)=O_\epsilon(t^\epsilon)$ for every positive $\epsilon$.

Fix any window $J\ge K$. Include all primes through $J+4$, every prime
dividing any denominator in the collection, and the first six primes in a
set $P$. Prescribe the centers modulo powers $p^{E_p}>b+J+4$, increasing
the powers if necessary to include the denominators. For every $k\le J$
these prescriptions fix the entire $P$-part of $n-k$ to $D(k)$.
Indeed all prime divisors of $r(k+4)$ are already in $P$. The same
prescriptions give $M\mid n$ and make $n/M$ a unit at every $p\in P$.
At small primes use $\gcd(229,M)=1$, and at all others use $p\nmid4M$.

At finitely many different selected positive shifts $k\le J$, we can
also choose any integers $z_k\ge2$ with
$$2z_k\tau(D(k))\le k+2,$$
and realize the **exact** count $\tau(n-k)=2z_k\tau(D(k))$. For each
one choose its own prime $w_k$ beyond $P$, $J$, and all $D(i)$ for
$i\le J$. Prescribe $n\equiv k+w_k^{z_k-1}\bmod w_k^{z_k}$. Thus
$w_k$ occurs to exponent $z_k-1$ at this one shift, divides none of
the others, and leaves $n/M$ a unit. Write $D'(k)=D(k)w_k^{z_k-1}$
there and $D'(i)=D(i)$ otherwise.

On the CRT progression ask for $n/M$ and all $(n-i)/D'(i)$, $1\le i\le J$,
to be prime. The forms have distinct rational roots. Each is a unit at
every prescribed prime, and all other primes exceed their number and do
not divide their slopes. This is an admissible tuple. Additional high
prime prescriptions which leave all the forms units are harmless.
Dickson gives arbitrarily large simultaneous primes. At such $n$ each
prime cofactor exceeds the fixed factor it multiplies, so all divisor
counts equal $2\tau(D'(i))$.

## Every proper divisor

Take $q>\max(M,10^5)$. A proper divisor of $Mq$ is either a divisor of
$M$ or $q e$ with $e$ a proper divisor of $M$. In the latter case
$M\nmid qe$. The [residue certificate](forced-branches.md) gives a
failing shift at most 24. Among the 192 divisors of $M$, 172 exceed 24.
The same certificate excludes two of them and exact integer checks find
a failing shift at most four for all 170 others. [Verifier](descent.py) ·
[Counts](descent.log)

There is also an unconditional exclusion for shifted divisors. For every
multiple $n$ of $M$ and every $h$ with $M\nmid h$, any divisor
$m>24$ of $n-h>0$ fails at a shift at most 24: $M\nmid m$, so the
residue certificate applies above $10^5$, and an independent sieve
through $10^5$ finds a failure by shift six at every $25\le m\le10^5$.
This includes the entire prime-factor descent from all compulsory
shifts below $M$. The large-divisor statement and the exclusion for
$Mq$ have also been [checked in Lean](Powers.lean).

For *any* finite set of positive shifts $h$, including multiples of $M$,
the conditional construction kills every **unbounded** divisor of every
$n-h$. Include these $h$ in $J$ and avoid them when selecting the
special shifts. Then $n-h=D(h)q_h$ with $q_h$ a prime greater than
$D(h)$. The divisors exceeding $D(h)$ are $e q_h=(n-h)/(D(h)/e)$,
one affine function for each $e\mid D(h)$. Include these finitely many
functions in the list. The smaller divisors belong to a fixed finite
set, computable from $h$.

## Affine images

Write an image as $f(n)=(an+B)/d$, $0<a<d$. If $\gcd(a,d)\nmid B$
the value is never integral; otherwise cancel the common divisor and
assume $\gcd(a,d)=1$. The local centers at primes dividing $d$ decide
whether the image can be integral on our progression. Discard the
nonintegral cases. This decision depends only on the map.

If $a>1$, choose $j=1$ or 2 such that $a\nmid dj-B$. This is possible
since $\gcd(a,d)=1$. For this map choose a new prime $w$ large enough
to divide none of $a,d,M,dj-B$, and none of the nonzero integers
$dj-B-ai$, $1\le i\le J$. Keep it distinct from every other auxiliary
prime. Prescribe $an+B\equiv dj\bmod w^{j+2}$. All the prime forms
from the construction remain units at $w$. At the integral image,
$w^{j+2}\mid f(n)-j$, giving at least $j+3$ divisors.

For $a=1$, take $k=dj-B>0$ for a large $j$. The integrality at the
centers ensures $d\mid D(k)$. For $d=2$, select the parity of $j$
so $k\equiv-b\bmod4$; integrality implies $B$ is even, so this is
possible. We obtain $4\mid D(k)$. Put
$$T=\tau(D(k)),\qquad V=\tau(D(k)/d).$$
For $d\ge3$, $T/V\le\tau(d)\le d-1$. For $d=2$ the choice of parity gives
$T/V\le3/2$. In either case write this bound as $\rho<d$.
The interval
$$\frac{j+2}{2V}<z\le\frac{k+2}{2T}$$
has length at least $[(d-\rho)j-B+2-2\rho]/(2T)$, which tends to infinity
since $T=o(j)$. Choose $j$ and an integer $z\ge2$ in this interval,
avoiding the previously selected $k$. In the construction prescribe
$z_k=z$. This makes $n-k$ pass with exactly $2zT$ divisors. Dividing by
$d$ gives $f(n)-j$ with exactly $2zV>j+2$ divisors.

## Translations, rational functions and rounding

For all translations $f(n)=n-h$ in the list, it suffices to construct
one equality $\tau(n-k)=k+2$ at a fixed $k>\max h$. Choose a prime
$\ell\equiv1\bmod60060$ sufficiently large and set $k=2\ell-4$.
Primes in this progression are unbounded by Dirichlet's theorem, or by
the usual elementary proof with $\Phi_{60060}$. Then $k+b$ has
small-prime part 2 and $k+4=2\ell$ has rough part $\ell$.
Thus $D(k)=2\ell$, $2\tau(D(k))=8$, and $8\mid k+2$. Choose
$z_k=(k+2)/8\ge2$. This $k$ can avoid all the others. Every $n-h$,
$1\le h<k$, fails at $j=k-h$. All selected $j$ and $k$ throughout
the proof depend only on the maps. Now take $J$ above all of them and
the requested $K$ and apply the progression construction.

For a rational function tending to infinity and eventually below $x$,
polynomial division gives $f(x)=A x+C+O(1/x)$ with $A,C$ rational
and $0<A\le1$. The values $An+C$ on integers belong to a fixed lattice
$D^{-1}\mathbb Z$. If a nonzero proper rational remainder has absolute
value smaller than $1/D$ and is nonzero, the full value cannot be an
integer. Such a remainder has only finitely many zeros. Thus only affine
functions can be integral on an unbounded sequence. A unit-slope affine
function with integral values and below $n$ is a translation $n-h$ with
$h\ge1$. Finally, $\lfloor(an+B)/d\rfloor$ is always one of the
$d$ values $(an+B-r)/d$, $0\le r<d$, with the analogous formula for
ceilings. These finite lists reduce rounding to the same argument.

## Arbitrary algebraic relations

Let $P_1(X,Y),\ldots,P_t(X,Y)$ be any fixed nonzero rational polynomials.
Factor them over $\mathbb Q[X,Y]$, clearing denominators. Irreducible
factors of $Y$-degree zero vanish for only finitely many $n$. A factor
of degree one in $Y$ gives a rational function in $n$. For nonconstant
rational functions, their eventual sign and growth and those of
$n-f(n)$ determine whether $24<f(n)<n$ can hold for arbitrarily large
$n$. A bounded rational function is either constant or eventually
nonintegral since it converges to a rational limit. The remaining
nonconstant possibilities were covered above. Constant roots
$m=c\in\mathbb Z$, $c>24$, are precisely the horizontal factors $Y-c$.

For an irreducible factor $F(X,Y)$ of degree at least two in $Y$,
Gauss's lemma gives irreducibility over $\mathbb Q(X)$. Hilbert's
irreducibility theorem gives an integer $t>J$ for which $F(t,Y)$
remains irreducible of the same degree. Its Galois group acts
transitively on at least two roots. The average number of fixed points
is one, by counting pairs of group elements and fixed roots, and the
identity has at least two, so some group element fixes no root.
Chebotarev's density theorem supplies arbitrarily large primes at
which Frobenius lies in its conjugacy class. Outside the finite set of
primes dividing the discriminant or leading coefficient, the
factorization degrees modulo the prime are the Frobenius cycle lengths.
Thus there are arbitrarily large primes $w$ for which $F(t,Y)$ has no
root modulo $w$. [Serre, *Topics in Galois Theory*, §§3.3–3.4](https://www.ms.uky.edu/~sohum/ma561/notes/workspace/books/serre_galois_theory.pdf)
· [Lenstra, *The Chebotarev Density Theorem*, §§1–2](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

Choose a distinct such $w>t$ for each factor, avoiding all previously
prescribed primes. Set $n\equiv t\bmod w$. At this prime the forms with
roots $0,1,\ldots,J$ are all units, so the prime tuple remains
admissible. No integer $m$ can satisfy $F(n,m)=0$. This proves the
claim simultaneously for all algebraic relations. In particular, any
finite list of polynomial parametrizations of degree at least two
with integer parameters can simultaneously be avoided on the same
progression. For a polynomial $G(Y)$ use the irreducible relation
$G(Y)-X$.

## Unconditional finite examples

Two independently certified finite configurations also exhibit the
failure of proper-divisor descent.

| Integer | Property of the integer | Proper divisors above 24 | How those divisors fail |
| ---: | --- | ---: | --- |
| $77733076741658784646200$ | Fourteen compulsory prime cofactors | 27,625 | 24,967 by residue; 2,658 at shifts through 8 |
| $13297456963602241630200$ | All shifts $1,\ldots,17$ pass | 17,258 | 15,236 by residue; 2,022 at shifts through 7 |

The [first prime certificate](../../construction/lean/Fourteen.lean)
and the [second full certificate](../../construction/results/prefix17.json)
verify these properties of the integers themselves. The [divisor check](descent.py)
enumerates each divisor exactly from verified prime factorizations and
finds the failures. [Numerical output](descent.log)
