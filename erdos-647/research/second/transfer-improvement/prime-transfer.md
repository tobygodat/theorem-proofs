# An averaged transfer with a genuinely prime first shift

Write \(V=\log X,\ L=V^\delta,\ D=\lfloor e^L\rfloor\). For **every fixed \(0<\delta<1/2\)** there are arbitrarily large \(X\) and \(X^{1-o(1)}\) integers \(X<n\le2X\) for which \(n-1\) is prime and

\[
 c_k\tau((n-k)_{\le D})\le k+2\qquad(1\le k<n). \tag{1}
\]

Here \(c_k=2\) at \(J=\{1,2,3,4,5,6,8,9,10,12,18,20,24,120\}\) and \(c_k=4\) elsewhere, on the shift-120 branch. One can also use the ordinary zero-centered branch with all \(c_k=2\). The stronger result is a level of distribution **up to every \(X^\sigma,\ \sigma<1/2\)** for the critical-prefix event on these primes, for external moduli supported above \(D\). This yields power-of-\(X\) localizations at the second and other shifts. [Power cutoff and genuine middle window](power-window.md)

The two changes to the interval transfer are a base modulus with logarithm \(o(\sqrt V)\), and expansion of a valuation mark along its nested congruences. The latter bounds the number of representations **at each fixed modulus**. It allows the exponentially accurate averaged prime theorem to be used where a pointwise prime progression estimate loses an additional factor in the exponent. The notation for the profile, independent-prime model and Bonferroni transfer is in the [underlying transfer note](../transfer.md).

## Prefix and allowable base modulus

Fix \(b\in(0.9,1)\) and arbitrarily small \(\eta>0\) with \(\delta(1+\eta)<1/2\). Put

\[
 H=\lfloor L^b\rfloor,\quad y=2H+60,\quad K=\lfloor L^a\rfloor,\quad w=2K,
 \quad\Gamma=L^{1+\eta},\quad T=\lceil e^\Gamma\rceil .
\]

The fixed \(a>4\) can be taken as large as needed. At primes \(p\le y\) prescribe the profile center modulo \(p^{b_p}\) with \(b_p=1+\lfloor\log(K+30)/\log p\rfloor\). The resulting base modulus \(Q_0\) has \(\log Q_0=O_{a,b}(H)=o(\sqrt V)\). The class for \(n-1\) on this progression is reduced. At \(k\le K\) the base-prime contribution \(g_k\) is exactly the part supported on \(p\le y\) of the profile integer \(A(k)\) in the underlying note. In particular \(c_k\tau(g_k)\le k+2\), and \(\tau(g_k)=k^{o(1)}\) uniformly as \(k\) grows.

Cap valuations at \(e_p=\lfloor 6\Gamma/\log p\rfloor\). In the independent-coordinate model for primes \(n-1\), every row with \(p>y\) excludes the residue \(n=1\bmod p\). At \(y<p\le w\), let \(E\) exclude every residue \(n=k\bmod p\) for \(k\le H\). Let \(U_k\) be the capped divisor count on \(w<p\le D\). The event \(F\) asks for \(U_k=1\) at \(k\le H\), and
\[
 c_k\tau(g_k)L^\varepsilon U_k\le k+2\qquad(H<k\le K)
\]
for sufficiently small fixed \(\varepsilon>0\). Write \(P_*=\Pr(EF)\). These two events involve disjoint rows.

We record the model bounds needed below. The middle avoidance costs \(e^{-O(H)}\), since \(y>2H\) and \(\sum_{y<p\le w}1/p=O_{a,b}(1)\). Given \(E\), the middle divisor count at any one label has bounded moments of every fixed order, uniformly in the label. Its \(t\)-th moment is bounded by an Euler product with local factors \(1+O_t(1/p)\). Consequently the sum over \(H<k\le K\) of probabilities that it exceeds \(L^\varepsilon\) is \(O_{t}(L^{a-\varepsilon t})\). This error is relative to \(P_*\) after intersecting with \(EF\).

For the high rows the unchanged negative-association and independent-mark coupling apply, since \(p>2K\). The sum of high-prefix failure probabilities is \(L^{1+\varepsilon+o(1)}\) as an upper bound, both for the actual model and the enlarged independent-mark model. To see this, the first \(H\) labels cost at most \(H\). At the other labels, the number with \(k+2<c_k\tau(g_k)L^\varepsilon u\) is \(O_t((L^\varepsilon u)^{1+t})\) for every fixed \(t>0\). The dominating \(U\) has \(\mathbb EU^{1+t}\ll_t (L/\log w)^{2^{1+t}-1}\). Then let \(t\) decrease to zero. The individual bulk probabilities are \(o(1)\) by the \(1/5\) moment when \(b-\varepsilon>5(2^{1/5}-1)\). Early roughness costs \(e^{-O(H\log L)}\). Taking \(\varepsilon<\eta/4\) gives \(P_*\ge e^{-o(\Gamma)}\), and high-failure count \(Z\) satisfies \(\mathbb E\binom Zr\le L^{(1+\varepsilon+o(1))r}/r!\).

For \(K<k\le T\), the conditional second moment at high rows is \(O((L/\log w)^3)\). At a row \(p>w\), holding the other rows fixed in \(F\) leaves all the \(p-K-1\) or more unused residues available, as in the underlying transfer proof. The conditional middle moment is bounded as above. The independent base lifts inflate the second moment by \(k^{o(1)}\tau(k)^2(\log(2k+30))^4\), since only primes with \(p^{b_p}\mid k-c_p\) can vary there and at most \(O(1+\log k/\log K)\) of them occur. The union of capped test violations in this range has probability at most \(P_*L^{3-a+o(1)}\). Thus both middle and tail losses can be \(O(P_*V^{-A})\) for any specified fixed \(A\) by taking \(a,t\) large.

## Exponential mean value theorem for the good scales

There are arbitrarily large \(X\) for which, for each fixed \(\theta<1/2\),

\[
 \sum_{q\le X^\theta}\max_{(a,q)=1}
 \left|\#\{X-1<p\le2X-1:p\equiv a\bmod q\}-\Pi_X/\phi(q)\right|
 \ll_\theta X e^{-c_\theta\sqrt V},\quad
 \Pi_X=\pi(2X-1)-\pi(X-1). \tag{2}
\]

Here is the conductor argument. The Landau–Page theorem gives arbitrarily large \(Y\) without a real exceptional zero in the narrower region \(1-\beta<c/(4\log Y)\) for conductor at most \(Y\). If one occurs at a proposed \(Y\), enlarge \(Y\) to \(\exp(c/(2(1-\beta)))\). Uniqueness in the wider region retains that zero and excludes every competitor, while the same zero is outside the narrower region. Choose \(X\) so \(Y=\exp(c_1\sqrt V)\) with a sufficiently small absolute \(c_1\). The classical zero-free argument at conductors \(1<r\le R_0=\exp(c_2\sqrt V)\) gives the small-conductor estimate used in (7.2) of Ford–Green–Konyagin–Maynard–Tao without omitting any prime on these scales. More explicitly, truncate the explicit formula at height \(\exp(c_3\sqrt V)\) with fixed small \(0<c_3<c_1/2\). The ordinary zero-free region, together with the good-scale exclusion for the possible real zero, gives a gap \(\gg 1/\sqrt V\) for all these zeros. Their reciprocals in the explicit formula have sum bounded by a fixed power of \(V\), with a possible near-zero real zero handled by reflection. For interval endpoints of size at least \(X^{0.30}\) this gives \(O(t e^{-c_4\sqrt V})\) for nonprincipal prime sums up to \(t\) in this range. After \(c_1,c_3\) are fixed, take \(c_2\) sufficiently small that the saving constant exceeds \(3c_2\). Imprimitive corrections are \(O(\log^2 X)\) per character. [Landau–Page and the small-conductor estimate, §7](https://ford126.web.illinois.edu/wwwpapers/primegaps2.pdf#page=32)

For \(r\in(R,2R]\), \(R\ge R_0\), character orthogonality and summation over inducing moduli cost \(O(\log X)/\phi(r)\) per primitive character, using \(\phi(rs)\ge\phi(r)\phi(s)\). Dividing Vaughan's mean-value bound by \(R\) gives \(O((X/R+R\sqrt X+X^{13/14+\epsilon'})\log^C X)\) for this dyadic range, with fixed \(\epsilon'<1/14\). Summing through \(X^\theta\), combining with the small conductors, and partial summation give (2). One may take maxima over the intermediate endpoints when doing partial summation. Prime powers contribute \(O(X^{1/2+\theta}\log^C X)\). This proves the required power level with exponential accuracy. [Sedunova, Proposition 1.3](https://www.numdam.org/item/JTNB_2019__31_3_635_0.pdf#page=4)

For a fixed integer \(l\), (2) also holds, with a smaller \(c_\theta\), after multiplying each summand by \(\tau_l(q)\). Apply Cauchy–Schwarz, bound each error trivially by \(O(X/\phi(q))\), and use \(\sum_{q\le X^\theta}\tau_l(q)^2/\phi(q)\ll_l (\log X)^{O_l(1)}\). The latter follows from the Euler product.

## A valuation mark as nested congruences

Let \(\mathcal P_X[B]=\phi(Q_0)\Pi_X^{-1}\sum_{X<n\le2X,\ n\equiv n_0\bmod Q_0,\ n-1\ {\rm prime}}1_B\). For fixed \(\sigma<1/2,\ l\ge1\), external integers \(d\le X^\sigma\) have all prime factors \(>D\). Write \(\mathcal D\) for this set, including 1. Let \(G\in[0,1]\) test the capped valuation vectors of \(O(\Gamma)\) selected prefix labels, all \(H\) middle-avoidance labels, and at most one extra label \(k\le T\). Uniformly over those tests and every fixed \(A>0\),

\[
 \sum_{d\in\mathcal D}\tau_l(d)
 \max_{(a_d-1,d)=1}
 \left|\mathcal P_X[G\,1_{n\equiv a_d\bmod d}]
       -\frac{\mathbb E_*G}{\phi(d)}\right|\le e^{-A\Gamma\log L}. \tag{3}
\]

For the proof, call a row above \(y\) active if it hits any of the selected labels modulo \(p\). Its model probability is at most the number of selected labels divided by \(p-1\), and the total row mean is \(O(\Gamma\log L)\). The expansion in subsets of active rows truncated at \(b_0=\lceil C_A\Gamma\log L\rceil\) has error bounded by \(4^{b_0+1}\binom{Y_0}{b_0+1}\), where \(Y_0\) is the number of active rows. Its model expectation is smaller than \(e^{-2A\Gamma\log L}\) for a sufficiently large constant. The same expansion for the factorial moment bounds the arithmetic remainder. Summing its main term over external \(d\) costs only \(\sum_{d\le X}\tau_l(d)/\phi(d)=(\log X)^{O_l(1)}\).

At a participating \(p\), follow the chain of residues \(a\bmod p^i,\ 0\le i\le e_p\), in the tree of prefixes of the tested shift residues. At node \(a\bmod p^i\), the vector of valuations truncated at depth \(i\) is determined. The value of any function at its final mark minus its value at zero is the sum of its successive differences along this path. Once the path leaves the occupied nodes its value stops changing. Thus it suffices to prescribe a congruence **centered at a tested label** at each participating prime power. At each depth there are at most \(j=O(\Gamma)\) such centers. In a product of \(i\) row differences the mixed difference of \(G\) has absolute value at most \(2^i\). This representation also treats multiple labels coinciding modulo a small or middle prime.

At \(p\le y\) the prefix and avoidance data are already fixed. For the extra tail label use the same successive differences starting at the fixed depth \(b_p\), with one possible center at each deeper level. Only \(m=O(1+\Gamma/\log K)\) primes can contribute such a chain. A term may omit any of them. After multiplying by an external modulus the combined modulus is at most
\[
 dQ_0 \exp(6\Gamma(b_0+1+m))\le X^{\sigma+o(1)}.
\]
**At a fixed resulting modulus**, its external part \(d\), the participating primes, and all their final depths are uniquely recovered from its factorization and \(Q_0\). For each of these depths there are at most \(j\) choices of a label center, and just one in a free base lift. Hence total absolute multiplicity per modulus is bounded by \((2j)^{b_0+1}2^{O(m)}=\exp(O_A(\Gamma(\log L)^2))\). The active-count remainder has the same bound. Inconsistent or nonreduced classes contribute zero in both measures. All classes \(n-1\) considered have moduli smaller than \(X-1\), so a prime dividing its modulus cannot equal \(n-1\).

Apply weighted (2). The normalization costs at most \(O(Q_0\log X)\). All these factors and the per-modulus multiplicity are \(e^{o(\sqrt V)}\). Thus the arithmetic discrepancy, including the factorial remainder, is \(e^{-c'\sqrt V}\) beyond the model errors. This proves (3). Expanding a mark into all residues at its terminal depth would destroy this multiplicity bound.

Bonferroni in the high-failure labels alone through adjacent ranks \(r,r+1\) with \(r=10\Gamma+O(1)\) now gives (3), with right side \(o(e^{-4\Gamma})\), for \(G=1_{EF}\) or \(1_{EF}1_{B_k}\). Here \(B_k\) can be a single capped tail violation or a middle-row budget breach. There are \(e^{O(\Gamma\log L)}\) tests, and the model gap is at most \(L^{(1+\varepsilon+o(1))(r+1)}/(r+1)!\). The gap is integrated with the external factors \(1/\phi(d)\) exactly as above. In particular the model for \(EF\) is the same probability \(P_*\) in every prescribed external class.

One can now discard the middle and moderate tail events at total normalized cost \(O(P_*V^{-A})+o(e^{-2\Gamma})\) for any prescribed \(A\), with \(a,t\) chosen accordingly. The valuation caps can be removed by dropping primality and summing over \(k\le T,\ p\le D\). The base congruence costs at most \(p^{b_p}\ll y(K+30)\) in a single tail probability. The total cost with the prime normalization is \(e^{-4\Gamma+o(\Gamma)}\) or smaller. At \(k>T\), the uniform divisor second moment on the base progression costs \(e^{-\Gamma+o(\Gamma)}\) even after dropping primality. The proof is the far-shift estimate in the underlying transfer, with \(Q_0=X^{o(1)}\) and the same profile gcd bound. Thus all \(k>T\) pass even with \(4\tau(n-k)\) in place of the left side of (1). These absolute losses are negligible compared with \(P_*V^{-A}\). This proves (1) and preserves room for the power sieve.
