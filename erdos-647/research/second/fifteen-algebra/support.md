# How many complete-prime-cofactor tests can supplementary primes force?

For \(1\le h<n\), let \(D_y(n-h)\) be the full part of \(n-h\) on the primes
through \(y\), including valuations of every height. Write
\[
B=\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}.
\]
There are two unbounded sequences of pairs \((y,n)\), both with
\(y\sim\log n\), on which the following statements hold at **every** \(1\le h<n\).

* \(2\tau(D_y(n-h))\le h+2\).
* \(4\tau(D_y(n-h))>h+2\) holds precisely at \(B\) on the first sequence,
  and precisely at \(B\cup\{36\}\) on the second.

The first sequence has residue zero throughout the original twelve-prime
wheel. The second has residue \(-2\) at 19 and zero at all the other wheel
prime powers. These belong to the exceptional and complementary branches,
respectively. At \(h=36\) in the second case the reference divisor is
\(36\cdot19\), with 18 divisors. The fourteen common labels include branch 16.

Thus the number of four-divisor tests can stay at fourteen or fifteen as both
the set of supplementary primes and the range of tested shifts increase.
This addresses the tests based on the supported part alone. On these
integers a violation outside the displayed labels would need a remaining
cofactor with at least five divisors. The constructions do not establish
that the required fourteen or fifteen quotients are prime, or that a
constructed integer passes the original divisor inequalities.

## Two reference divisor functions

Use \(c=0\) or \(c=-2\) as the local center at 19, and zero at all other
primes. The reference value is the integer
\[
d_c(h)=h\,19^{v_{19}(h-c)-v_{19}(h)}.
\]
At every \(h\ge2^{14}\),
\[
4\tau(d_c(h))\le8\sqrt h\,(1+\log_{19}(h+2))\le h.
\]
For the second inequality write \(2^t\le h<2^{t+1}\). Then
\(8(1+\log_{19}(h+2))\le 2t+12\le2^{t/2}\) for \(t\ge14\).
Direct divisor pairing for \(1\le h<2^{14}\) gives exactly the two sets
above, and \(2\tau(d_c(h))\le h+2\) throughout. [Reference checker](templates.py)
· [Output](templates.log)

## Realizing the reference tests at every shift

Let \(y\) tend to infinity through integers and put \(L=\log y\) and
\(Q=19^{\lfloor\sqrt L\rfloor}\). Among the primes \(p\le y\) other than
19, distinguish those satisfying either of the following two conditions.

1. \(p\le y/L^{1/3}\).
2. \(Q\mid bp+2\) for some integer \(1\le b\le L^2\).

For each distinguished prime let \(a_p\) be the least positive exponent
such that \(p^{a_p}\ge yL^3\). For every other ordinary prime use
\(a_p=1\). Take \(a_{19}=\lceil\sqrt y\rceil\) and put
\(U=\prod_{p\le y}p^{a_p}\). Choose the unique \(U\le n<2U\) satisfying
\(n\equiv c\bmod 19^{a_{19}}\) and \(n\equiv0\bmod p^{a_p}\) elsewhere.

The prime number theorem yields \(\log U=y+o(y)\). In detail, the first
set of distinguished primes has cardinality \(O(y/L^{4/3})\). In the
second set \(b\) must be a unit modulo \(Q\), so at most
\(L^2(y/Q+1)\) integers \(p\le y\) can occur. Each extra exponent costs
\(O(L)\) in \(\log U\) by minimality. Together they cost \(o(y)\), and
the extra powers of 19 cost \(O(\sqrt y)\). In particular \(\log n\le2y\)
for large \(y\).

Fix \(h\) and call an ordinary prime *free at \(h\)* if \(p^{a_p}\mid h\).
All other ordinary valuations in \(n-h\) equal those in \(h\).
Let \(j\) count the free ordinary primes. At such a prime
\[
 1+v_p(n-h)\le 1+2y/\log p.
\]
Dividing this upper bound by \(p^{v_p(h)}\) gives \(O(L^{-3})\) for a
distinguished prime, and \(O(L^{-2/3})\) otherwise. In the latter case
\(p>y/L^{1/3}\) and \(\log p\ge L/2\). Every ordinary nonfree
factor \(1+v_p(h)\) is at most \(p^{v_p(h)}\).

At 19 the divisor factor is at most \(1+\log_{19}(h+2)\) unless
\(19^{a_{19}}\mid h-c\). In the latter case \(h+2\ge19^{\sqrt y}\)
and the factor is \(O(y)=O((\log(h+2))^2)\). Thus the uniform bound for
this factor is \(O((1+\log(h+2))^2)\).

For all sufficiently large \(y\), the following estimates imply
\(4\tau(D_y(n-h))\le h\) for all \(h\) above an **absolute** threshold.
Constants are independent of \(y,h,j\).

* If \(\log h\ge8(j+1)L\), the free factors together contribute at most
  \(y^{2j}\le h^{1/4}\). The remaining ordinary factors contribute at
  most \(\tau(h)\ll h^{1/4}\), using the elementary divisor bound
  \(\tau(h)\ll_\epsilon h^\epsilon\). The 19 factor is \(O(h^{1/4})\).
  Their product is \(O(h^{3/4})\).
* Suppose \(\log h<8(j+1)L\). If \(j=0\), use
  \(\tau(h)\,O((1+\log(h+2))^2)=o(h)\). If \(j\ge4\), divide the
  product of local bounds by \(h\); the result is at most
  \(C(j+1)^2 L^2(C' L^{-2/3})^j=o(1)\) uniformly in \(j\ge4\).
* If \(1\le j\le3\) under the same bound on \(\log h\), the 19 cap is
  never reached and its factor is \(O(L)\). Two or three free primes
  give \(O(L^{1-4/3})=o(1)\) for the ratio to \(h\). One distinguished
  free prime gives \(O(L^{-2})\).
* There remains one free prime \(p\) with \(a_p=1\) from the
  undistinguished primes. Write \(h=pb\), allowing \(p\mid b\).
  The ordinary factors away from \(p\) contribute at most \(\tau(b)\).
  If \(b>L^2\), the ratio to \(h\) is at most
  \(C L^{1/3}\tau(b)/b\le2C L^{1/3}/\sqrt b=o(1)\).
  If \(b\le L^2\), then \(Q\nmid bp+2\) by construction. At center
  \(-2\), the 19 factor is \(O(\sqrt L)\). At center zero its factor is
  at most \(1+\log_{19} b=O(\sqrt L)\), since \(p\ne19\).
  The ratio is \(O(L^{-2/3}\sqrt L)=o(1)\).

Finally, at the finitely many \(h\) below the absolute threshold,
every prime divisor of \(h(h+2)\) eventually lies below \(y\) and every
relevant exponent is strictly below its cap. Thus \(D_y(n-h)=d_c(h)\)
there. This finishes the unbounded construction.

## Finite windows with genuine prime values, assuming Dickson

Fix an arbitrary \(K\ge36\), a finite prescribed set of primes, and a
lower bound \(Z\) for additional prime divisors. Enlarge the set to \(P\)
by including all primes through \(\max(K,37)\). In each of the two
branches there are, assuming Dickson's conjecture, arbitrarily large \(n\)
passing every original inequality at \(1\le h\le K\) such that
the entire prime-to-\(P\) part of \(n-h\) is prime **precisely** at
the fourteen or fifteen indicated shifts. At every other shift in that
window it is a product of two distinct primes exceeding \(Z\).

Choose powers of the primes of \(P\) beyond \(K+2\) and at least as
high as those in the original wheel. Impose the two centers as above,
so that \((n-h)_P=d_c(h)\) for \(1\le h\le K\). For each shift
outside the indicated set choose a distinct private prime
\(\ell_h>\max(K,Z,\max P)\), and additionally impose
\(n\equiv h+\ell_h\bmod\ell_h^2\). Let \(n=A+Vt\) parametrize the
resulting CRT progression.

For an indicated shift take the affine form \((n-h)/d_c(h)\).
For every other shift take \((n-h)/(d_c(h)\ell_h)\).
All forms take unit values at primes of \(P\). At a private prime the
corresponding form is a unit by its exact valuation, and the other
shifts differ by fewer than \(\ell_h\). At every remaining prime each
form has at most one root and there are only \(K\) forms, fewer than the
prime. The forms have positive slopes and distinct rational roots.
Dickson gives simultaneous primes larger than \(Z\) and all private
primes. The divisor counts are then exactly \(2\tau(d_c(h))\) at the
indicated shifts and \(4\tau(d_c(h))\) elsewhere. The reference
inequalities prove the claim.

The window \(K\) in this last result is fixed before \(n\) is chosen.
The upper bound on \(n\) in the preceding unconditional construction is
a separate ingredient.
