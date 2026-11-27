# Arbitrary prescribed large prime powers

There is an absolute constant $P_0$ with the following property. Fix any
positive integer $A$ all of whose prime factors exceed $P_0$. There is
no bound on their number or exponents. Assuming Dickson's conjecture,
for **every** fixed $J$ there are infinitely many primes $q$ for which
$$n=360360 A q$$
passes every shift $1\le k\le J$. In particular, if $A=t^2$, the
largest square dividing $n$ is **exactly** $(6t)^2$ once $q>360360A$.
This realizes arbitrarily prescribed square factors at the large primes.
The proof gives an absolute threshold by an asymptotic estimate; no
numerical value of $P_0$ is claimed.

There is also an unconditional statement with $q$ genuinely prime. Fix
any finite test set $P$ containing the primes of $360360A$. There are
arbitrarily large such $n$ for which $2\tau((n-k)_P)\le k+2$ at
**every** shift. Here $m_P$ is the part of $m$ supported on $P$. In the
construction below the actual divisor inequality also holds past an
increasing threshold $J$. Violations at $k\le J$ from composite
cofactors outside $P$ remain possible. On an unbounded sequence the
test set can contain all primes through
$c\log\log n\log\log\log n$ for an absolute $c>0$.

## A uniform divisor estimate

Put $b=229\cdot360360$. Write $s(m)$ for the part of $m$ supported on
the six primes through 13 and $r(m)=m/s(m)$. The following bound holds
as $k\to\infty$:
$$
 \tau(s(k+b))\,\tau(r(k+4))
 \prod_{\substack{p\mid k\\p\ge17}}
   \left(1+\frac{\log(2k)}{\log p}\right)=o(k). \tag{1}
$$
To prove it set $L=\log(2k)$ and let $w$ count the primes in the product.
Since $\sum_{p\mid k}\log p\le L$, the logarithm of the product is at most
$$
 w\log L-\sum_{\substack{p\mid k\\p\ge17}}\log\log p+1.
$$
Indeed $\log(1+\log(p)/L)\le\log(p)/L$. The small-prime divisor count
is $O((1+L)^6)$. Also $\log\tau(k+4)=O(L/\log L)$: primes through
$\sqrt L$ contribute $O(\sqrt L\log L)$ to the logarithm, and larger
primes contribute at most $O(L/\log L)$ by $e+1\le2^e$ and the
size of $k+4$.

If $w\le L/(2\log L)$ the total logarithm is at most $L/2+o(L)$.
Otherwise $L/\log L<2w$, so $L=O(w\log w)$ and $w\to\infty$.
For all but $O(\sqrt w)$ of the $w$ distinct primes we have
$p\ge\sqrt w$. Consequently their log-log sum is at least
$w\log\log w-O(w)$. The total logarithm in (1) is now at most
$w\log w+O(w)$.

On the other hand,
$$\frac{L-w\log w}{w}\longrightarrow+\infty$$
uniformly as $w\to\infty$. If $p_i$ is the $i$-th prime then
$p_i/i\to\infty$ by the elementary zero-density bound for primes
(Chebyshev's estimate $\pi(x)=O(x/\log x)$ also suffices).
Given any $C>0$, the product of the first $w$ primes is at least
a constant depending on $C$ times $e^{(C+2)w}w!$. This product
is at most the product of any $w$ distinct primes, so
its logarithm is a lower bound for $L$. Using
$\log(w!)\ge w\log w-w$ proves the assertion and hence (1).

## Local choices for all prescribed valuations

At $p\le13$ take the center $a_p=-b$. At each prescribed
$p^e\parallel A$ take $a_p=-p^e$. At every other $p\ge17$ take
$a_p=-4$. Let $D_A(k)=\prod_p p^{v_p(k-a_p)}$. This is finite:
the possible prime divisors lie among those of $360360A(k+4)$.
For $p\mid A$, any contribution requires $p\mid k$, and
$$v_p(k+p^e)\le\log(2k)/\log p.$$
When $p^e\le k$ use $k+p^e\le2k$; otherwise the valuation is
$v_p(k)<e$. The left side of (1) therefore bounds $\tau(D_A(k))$
uniformly in **all** $A$ with prime divisors at least 17.

Choose $K_0$ such that (1) is at most $k/2$ for $k>K_0$, and choose
$P_0>K_0+4$, $P_0\ge13$. For $1\le k\le K_0$, all the modified primes
then exceed $k+4$ and contribute nothing. Thus
$D_A(k)=s(k+b)r(k+4)$ in this finite range. The [certified profile
inequality](../../obstruction/obstruction.md#a-fixed-prime-sieve-can-miss-every-shift)
gives $2\tau(D_A(k))\le k+2$ there. The same inequality now holds
for **all** positive $k$, simultaneously for every qualifying $A$.

## Prime specialization

For the fixed window $J$ enlarge $P$ to include all primes through
$J+4$. Take a CRT progression $n\equiv a_p\bmod p^{E_p}$ where
$p^{E_p}>J+b+4+\max_{p^e\parallel A}p^e$ (omit the maximum for $A=1$).
Thus $\bigl(n-k\bigr)_P=D_A(k)$ throughout the window, and all these
valuations are strictly below their caps. Also $360360A\mid n$
and $n/(360360A)$ is a unit at every $p\in P$. On the progression
the affine forms $n/(360360A)$ and $(n-k)/D_A(k)$ for $1\le k\le J$
are all units at these primes. At every other prime the slopes are
units and the number of forms is smaller than that prime. Their roots
over the rationals are distinct. Dickson therefore gives arbitrarily
large simultaneous primes, proving the first assertion.

For the unconditional assertion, keep $P$ fixed and let $J$ grow. Use
the least powers satisfying the same strict bound. Their product is
$O_{P,A}(J^{|P|})$. Writing $n=360360Aq$, the congruences reduce to
a single reduced residue for $q$ modulo a divisor of that product:
divide locally by the exact power of $p$ in $360360A$ and invert the
remaining unit. By Linnik's least-prime theorem there is a positive
prime in this class with $q=O_{P,A}(J^{L_0|P|})$ for an absolute
constant $L_0$. These $n$ are unbounded, since $2^{E_2}\mid n+b$ and
$2^{E_2}>J$. At $k\le J$ the $P$-part divides $D_A(k)$. For every
$J<k<n$, apply $\tau(n-k)\ll_\epsilon n^\epsilon$ with fixed positive
$\epsilon<1/(2L_0|P|)$. For large $J$ this gives even
$2\tau(n-k)\le J$. This proves the all-shift assertion about the
finite test set with $q$ prime.
[Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)

For an explicit growing range of test primes, take $P$ to be the primes
through $y$, for $y$ larger than all factors of $360360A$, and write
$d=\pi(y)$. Set $J=\lceil\exp(\exp(Cd))\rceil$ for a sufficiently large
absolute $C$. The logarithm of the CRT modulus is at most
$d\log(J+b+4+\max p^e)+d\log y\le2d\log J$ for all sufficiently
large $y$ (with $A$ fixed). Linnik now gives
$$J<n,\qquad \log n\le C_1d\log J$$
for an absolute $C_1$. The lower bound uses $n+b\ge2^{E_2}>J+b$.
The divisor estimate proved above supplies an absolute $C_2$ with
$$
 \log\tau(m)\le C_2\frac{\log n}{\log\log n}
       \le \frac{C_1 C_2}{C}\log J\qquad(1\le m\le n).
$$
Take $C>2C_1C_2$. Thus all $k>J$ even have $2\tau(n-k)\le J$.
For $k\le J$ the same exact local control applies. Meanwhile
$\log\log n\le Cd+\log d+O(1)$, and Chebyshev's prime-counting
upper bound gives $y\gg d\log d$. Every actual failing shift on this
unbounded sequence consequently has **at least two prime factors,
counted with multiplicity, above $c\log\log n\log\log\log n$**.

One can instead make any one prescribed predecessor attain its exact
passing divisor count unconditionally. Fix $h\ge1$ and include all
prime divisors of $D_A(h)$ and of $360360A$ in $P$. In the same CRT class
write $n=h+D_A(h)\ell$. At primes dividing $D_A(h)$, divide the
congruences by the exact valuation; at the others, invert $D_A(h)$.
The resulting residue for $\ell$ is a unit at every prime in $P$.
Apply Linnik to $\ell$. Along the resulting sequence $\ell$ is prime,
$\tau(n-h)=2\tau(D_A(h))\le h+2$, all the prescribed valuations of
$n$ hold, and the growing-prime obstruction persists. Taking $h=1$
gives $n-1$ prime. This last version prescribes the valuations at the
primes of $360360A$ and leaves the other factors of $n$ free.
