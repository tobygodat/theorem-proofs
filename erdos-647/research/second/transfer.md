# Simultaneous bounds on the smooth part at a larger cutoff

For \(m\ge1\), let \(m_{\le D}\) be its largest divisor supported on primes at most \(D\). For every fixed \(0<\delta<1/2\), put \(D=\lfloor\exp((\log X)^\delta)\rfloor\). For all sufficiently large \(X\), at least \(X^{1-o(1)}\) integers \(X<n\le2X\) satisfy
\[
 2\tau((n-k)_{\le D})\le k+2\qquad(1\le k<n).                       \tag{1}
\]
One can require that \(n-1\) have two distinct prime divisors greater than \(D\). Thus these endpoints really fail the original problem, and every failure requires at least two prime factors greater than \(D\), counted with multiplicity. Alternatively, for \(0<\delta<1/3\) there are arbitrarily large \(X\) with \(X^{1-o(1)}\) endpoints satisfying (1) and having \(n-1\) genuinely prime.

The same assertions hold with 4 in (1) at every shift outside
\[
 J=\{1,2,3,4,5,6,8,9,10,12,18,20,24,120\} . 
\]
At these fourteen shifts one retains the coefficient 2, with the smooth parts equal to the denominators in the shift-120 branch. A failing shift outside \(J\) then requires at least three prime factors above \(D\). The construction below also makes every shift \(k>\exp((\log D)^{1+\eta})\) pass the actual divisor test for a sufficiently small fixed \(\eta>0\). For smaller shifts, the budget on the cofactor beyond \(D\) is still a genuine restriction.

This also bounds the least positive representative of the **complete** periodic divisor test. For each fixed \(\varepsilon>0\) and all sufficiently large \(D\),
\[
 s(D)\le \exp((\log D)^{2+\varepsilon}).
\]
Take \(1/(2+\varepsilon)<\delta<1/2\), apply (1) with \(X=\exp((\log(D+1))^{1/\delta})\), and use \(B_D(n-k)\le\tau((n-k)_{\le D+1})\) for \(k<n\). When \(k\ge n>2D\) the periodic test holds automatically. The sufficient height for solving the prize question is \((D+1)^2-1\). [Exact criterion and definition of \(s(D)\)](full-divisor-period.md)

## Local conditions and the finite product measure

Set
\[
 L=\log D,\quad K=\lfloor L^4\rfloor,\quad w=\lfloor L^{2+3\eta}\rfloor,\quad
 H=\lfloor L^{0.9}\rfloor,\quad \Gamma=L^{1+\eta},\quad T=\lceil e^\Gamma\rceil .
\]
Choose \(0<\eta<1/50\) with \(2+3\eta<1/\delta\). In the prime variant require \(3+5\eta<1/\delta\). Choose \(0<\epsilon<\eta/20\). Cap the valuation at every \(p\le D\) at \(e_p=\lfloor6\Gamma/\log p\rfloor\), and use \(6\Gamma\) with its displayed value throughout. Set
\[
 b_p=1+\lfloor\log(K+30)/\log p\rfloor,\qquad
 Q_0=\prod_{p\le w}p^{b_p}.
\]
Here \(\log Q_0\asymp w\): the lower bound uses \(\vartheta(w)\), and the upper bound uses \(\vartheta(w)+\pi(w)\log(K+30)\). In the coefficient-2 case require \(n\equiv0\bmod Q_0\). In the fourteen-shift case choose \(n\equiv-8\bmod 2^{b_2}\), \(n\equiv-30\bmod 5^{b_5}\), and zero at the other primes of \(Q_0\). For \(k\le K\) the part supported on \(p\le w\) divides \(A(k)\), which is \(k\) in the first case and
\[
 A(k)=2^{v_2(k+8)}5^{v_5(k+30)}
       k/(2^{v_2(k)}5^{v_5(k)})
\]
in the second. Equality holds for \(k\le H\). In either case \(h_k\tau(A(k))\le k+2\), where \(h_k\) is the required coefficient 2 or 4. The two-offset inequality and its finite exceptions have a previously checked elementary proof. For all \(k\), \(\tau(A(k))\ll\tau(k)(\log(2k+30))^2=k^{o(1)}\) as \(k\to\infty\). [Derivation of the fourteen-shift profile](../prime-branches/obstruction.md#sharpness-for-any-fixed-set-of-sieve-primes)

Use independent uniform coordinates \(r_p\bmod p^{e_p}\) subject to the specified congruences for \(p\le w\). In the prime variant also forbid \(r_p=1\bmod p\) for \(p>w\), since \(n-1\) will be prime. For \(p\le w\) its base residue is already different from 1 modulo \(p\) in both profiles. In the nonprime variant optionally impose \(n\equiv1\bmod p_1p_2\) with fixed distinct \(D<p_1,p_2\le4D\). The Chinese remainder theorem combines these into a single progression of modulus \(Q\), which equals either \(Q_0\) or \(Q_0p_1p_2\). These extra coordinates lie outside the product measure.

Keep the primes \(w<p\le2K\) out of the prefix event \(F\). At these middle primes separately require that no label \(1,\ldots,H\) is hit, an event \(E\) of probability \(\exp(-O(H))\) since \(\sum_{w<p\le2K}1/p=O(1)\) and \(H=o(w)\). Let \(V_k\) be the product of the divisor factors at the middle primes at label \(k\), with the stated caps. Under \(E\), one has \(V_k=1\) for \(k\le H\), and \(\mathbb E_*[V_k^s\mid E]=O_s(1)\) uniformly at every other label. Indeed the conditional probability of hitting a label modulo \(p^j\) is at most \(1/((p-H-1)p^{j-1})\), independently across middle primes. Therefore
\[
 \sum_{H<k\le K}\mathbb P_*(V_k>L^\epsilon\mid E)=o(1)                \tag{2a}
\]
by taking a fixed \(s>5/\epsilon\).

Write \(U_k=\prod_{2K<p\le D}(1+\min(v_p(r_p-k),e_p))\). Let \(F\) require \(U_k=1\) for every \(k\le H\), and
\[
 h_k\tau(A(k))L^\epsilon U_k\le k+2\qquad(H<k\le K).
\]
Its individual failure indicators are \(I_k\), with \(Z=\sum_{k\le K}I_k\). The slack \(L^\epsilon\) ensures that \(E,F\) and the bounds in (2a) together suffice for every required prefix inequality. The events \(E\) and \(F\) use disjoint primes. Thus (2a) also holds when conditioned on \(E\cap F\).

The sum of the individual failure probabilities of \(F\) is at most \(O(L^{1+\eta/3})\). This estimate also holds when the high-prime hit probabilities are increased from \(1/p\) or \(1/(p-1)\) to at most \(1/(p-K-1)\). Indeed all marks at one label are dominated by a common variable \(U\) with \(\mathbb E U^s\ll_s (L/\log(2K))^{2^s-1}\) for fixed \(s>0\), by multiplying local moments of the geometric lifts and using \(\sum_{p>2K}K/p^2=O(1)\). For any small fixed \(t>0\), the number of \(k\) with \(k+2<h_k\tau(A(k))u\) is \(O_t(u^{1+t})\) by the subpower bound. Apply this at \(u=L^\epsilon U\). Choose \(t\) small enough that \(\epsilon(1+t)+2^{1+t}-1<1+\eta/3\), and allow another \(H\) early terms.

One has
\[
 \mathbb P_*(F)\ge e^{-o(\Gamma)},\qquad
 \mathbb E_*\binom Zr\le (C L^{1+\eta/3})^r/r! .                       \tag{2}
\]
The star denotes the finite product measure. For the first inequality use independent labels and condition on at most one high-prime hit per prime, as in the full-period calculation. In general if the true probabilities of the possible labels in a row are \(q_i\) with sum \(q\), use independent positive-mark probabilities \(q_i/(1-q+q_i)\) before conditioning, with the same positive geometric lifts. For \(p>2K\), the forbidden classes in the prime variant remove label 1 and give each remaining label probability \(1/(p-1)\). Harris's inequality bounds the probability of the decreasing event \(F\) from below by the independent-label product. The early factors cost \(\exp(-O(H\log L))\). The remaining failure probabilities are uniformly \(o(1)\): use the \(1/5\) moment, \(\tau(A(k))=k^{o(1)}\), and \(2^{1/5}-1<(0.9-\epsilon)/5\). Their sum has the bound just proved. For the factorial moment, each high-prime row is negatively associated across labels. For increasing functions of two disjoint sets of coordinates in a row, their increases above their zero-vector values cannot both be positive. Expanding their product proves the covariance is nonpositive. Independent products preserve this property by two applications of conditional expectation. The shifts use disjoint sets of label coordinates, so the probability of a joint failure is at most the product of its marginals. This gives (2). [Full-period coupling](full-divisor-period.md)

For \(K<k\le T\) write \(B_k\) for violation of \(h_k\prod_{p\le D}(1+\min(v_p(r_p-k),e_p))\le k+2\). Conditional on \(E\cap F\) and all other high-prime coordinates, at least \(p-K-1\) classes modulo \(p\) are still available. For any \(j\ge1\) the probability of \(p^j\mid r_p-k\) is at most \(1/((p-K-1)p^{j-1})\). As in the full-period argument, iteration gives high-prime moment \(O_s((L/\log(2K))^{2^s-1})\). The free low-prime lifts affect only primes satisfying \(p^{b_p}\mid k-c_p\), where \(c_2=-8,c_5=-30\) in the second profile and the other centers are zero. Apart from 2 and 5 there are at most \(\log k/\log(K+30)\) such primes. Each free geometric lift inflates the \(s\)-th divisor moment by at most a constant depending only on \(s\). Thus the low-prime moment is \(O_s(\tau(k)^s k^{o(1)}(\log(2k+30))^{2s})\), uniformly in \(k>K\). The low-prime lifts are independent of \(E\cap F\), and the conditional middle-prime moment is \(O_s(1)\) by the proof of (2a). Markov's inequality gives
\[
 \sum_{K<k\le T}\mathbb P_*(E\cap F\cap B_k)
 \ \ll_s\ \mathbb P_*(E\cap F)\,L^{2^s-1}K^{1-s+o(1)}
 =o(\mathbb P_*(E\cap F)) .                                                 \tag{3}
\]
Here \(\tau(k)=k^{o(1)}\) alone suffices in summing the tail. Taking \(s=2\) and \(K=\lfloor L^4\rfloor\) gives a saving \(L^{-1+o(1)}\).

## Transfer to actual integers

Take the uniform measure on \((X,2X]\cap\{n\equiv n_0\bmod Q\}\). The analogous prime measure is treated below. For any fixed set of \(j=O(\Gamma)\) prefix labels, which may include all \(H\) early labels for testing \(E\), and at most one additional label \(k\le T\), compare an arbitrary \([0,1]\)-valued function of their capped valuations with its product-measure expectation. The following explicit bound holds for any fixed \(A>0\), after choosing the truncation constant accordingly:
\[
 \big|\mathbb E_XG-\mathbb E_*G\big|
 \le \exp(-A\Gamma\log L)+X^{-1+o(1)} .                                \tag{4}
\]
The constants may depend on the upper bound on \(j/\Gamma\). If \(k>K\), first expose the free low-prime lifts that can affect it. There are \(O(1+\Gamma/\log K)\) such primes, and their total additional modulus has logarithm \(O(\Gamma^2/\log K+\Gamma)\). Summing over every possible lift at the end costs at most the number of these residue classes on unnormalized rounding errors. This is \(\exp(O(\Gamma^2/\log K+\Gamma))\). All other low-prime data are already determined.

For each \(p>w\), call its coordinate active if it hits one of the selected labels modulo \(p\), and mark it by its precise class modulo \(p^{e_p}\). Zero denotes an inactive coordinate. This representation includes any collisions with the extra tail label. The number \(Y\) of active coordinates has total model mean \(\mu=O(j\log L+\log L)\). Recover any bounded test function on these marks by the expansion over subsets of the active coordinates, with coefficient at a subset \(U\) given by
\[
 \sum_{V\subseteq U}(-1)^{|U|-|V|}G(\text{marked coordinates in }V,\text{ zero elsewhere}).
\]
Its absolute value is at most \(2^{|U|}\). Truncate after \(b=\lceil C\Gamma\log L\rceil\) primes. This is exact if \(Y\le b\). For \(Y>b\), the absolute error is at most \(4^{b+1}\binom{Y}{b+1}\), since \(\binom Yi\le\binom{Y}{b+1}\binom{b+1}i\) for \(i\le b+1\). The model expectation of this bound is at most \((4e\mu/(b+1))^{b+1}\). The arithmetic expectation has the same bound up to a rounding error, by expanding the \((b+1)\)-st factorial moment into congruence classes.

Each monomial of order at most \(b+1\) prescribes one class at each participating prime, hence one Chinese remainder class. Including all choices of primes and marks costs at most \((D e^{6\Gamma})^{b+2}\) terms. Coefficients and the extra low-prime lifts increase its logarithm by at most \(O(b+\Gamma^2/\log K+\Gamma)\). Normalized rounding costs at most \(O(Q/X)\) per lifted class before summation. Since \(\log Q\asymp w\), \(b\Gamma=O(\Gamma^2\log L)=o(w)\) and \(w=o(\log X)\), the total rounding error is \(X^{-1+o(1)}\). This proves (4) for ordinary integers upon taking \(C\) sufficiently large.

Apply adjacent Bonferroni bounds through orders \(r,r+1\), with \(r\) even and \(r=10\Gamma+O(1)\), to \(F=\{Z=0\}\). Multiply the bounds in turn by \(\mathbf1_E\), by \(\mathbf1_E\mathbf1_{V_k>L^\epsilon}\) for each \(H<k\le K\), and by \(\mathbf1_E\mathbf1_{B_k}\) for each \(K<k\le T\). These are bounded functions of the early \(H\) labels and at most one additional label. Each model gap is at most \((C L^{1+\eta/3})^{r+1}/(r+1)!\), by (2), so it is \(o(e^{-4\Gamma})\). There are at most \((2K)^{r+2}=\exp(O(\Gamma\log L))\) terms in either Bonferroni bound. Equation (4) with sufficiently large fixed \(A\) compares each actual probability with its model value to total absolute error \(o(e^{-4\Gamma})\), uniformly in the extra \(k\). Since \(T\le2e^\Gamma\), subtract all the middle and tail exceptions using (2a) and (3). The resulting arithmetic probability is at least \(\exp(-o(\Gamma))\). The argument keeps the whole successful prefix present in every one of these comparisons.

To remove the valuation caps, for \(k\le T\) sum the probability that \(p^{e_p+1}\mid n-k\) over \(p\le D\). For \(p>w\) this is at most \(e^{-6\Gamma}+O(Q/X)\). At \(p\le w\) the first term may be multiplied by \(p^{b_p}\le w(K+30)\). Even after summing over all \(TD\) pairs the cost is \(o(e^{-3\Gamma})\). Beyond \(T\), discard even the endpoints with \(4\tau(n-k)>k+2\). On the \(Q_0\)-progression their proportion is at most
\[
 O\big((\log X)^3 T^{-1}(\log(2T+30))^7\big).
\]
Indeed for each \(k\le X/2\), \(g=\gcd(n_0-k,Q_0)\) has \(\tau(g)\le\tau(A(k))\). After dividing by \(g\), the remaining factor ranges over a reduced class. The elementary \(d_4\) bound for its second divisor moment applies uniformly for \(Q_0\le X^{1/4}\). Sum \(k^{-2}\tau(k)^2(\log(2k+30))^4\) by partial summation using \(\tau(k)^2\le d_4(k)\). For \(k>X/2\), \(4\tau(n-k)\le8\sqrt{2X}<k\) for all sufficiently large \(X\) and \(k<n\). Passing to the optional extra two congruences loses at most \(O(D^2)\), still leaving a cost \(\exp(-\Gamma+o(\Gamma))\). This also bounds ordinary far-shift violations on the same remaining endpoints. [Uniform divisor-moment proof](../dialectic/tail.md#the-tail-on-a-growing-progression)

Since \(Q=X^{o(1)}\) and \(\Gamma=o(\log X)\), the claimed lower count on integers follows.

## Requiring \(n-1\) to be prime

For completeness, it suffices to work on arbitrarily large good scales. The Landau–Page theorem with absolute constant \(c>0\) gives arbitrarily large real \(V\) with no real primitive character of conductor at most \(V\) having a real zero \(\beta\) with \(1-\beta<c/(4\log V)\). To see this, start at any large scale. If it fails this weaker condition because of a zero, enlarge the scale to \(\exp(c/(2(1-\beta)))\). The same zero remains in the wider Landau–Page region and excludes every other such zero there by uniqueness, while it lies outside the weaker region. This argument requires no assumption about Siegel zeros. [Landau–Page theorem, Ford–Maynard–Tao, Lemma 2.1](https://www.ford126.web.illinois.edu/wwwpapers/primegaps_chains.pdf#page=4)

For such \(V\) set \(X=\exp((\log V/C_0)^{1/((2+3\eta)\delta)})\), with a sufficiently large constant \(C_0\). Every modulus \(q\) arising through the ranks in (4), including all free low-prime lifts, is now at most \(V\); moreover \(\log q\asymp\log Q_0\asymp\log V\). Use the model conditional on \(r_p\not\equiv1\bmod p\) for \(p>w\). For actual primes \(n-1\) each fully prescribed reduced residue at modulus \(q\) has prime density relative to the \(Q_0\)-progression equal to its model probability times
\[
 1+O\!\left(\exp(-c'\log X/\log V)+\exp(-c'\log V)\right).
\]
This follows from Gallagher's quantitative Linnik theorem without an exceptional zero, applied at the two endpoints and by partial summation. Prime powers and the bounded endpoint shifts are negligible since \(q=X^{o(1)}\). The lower normalization in the base progression is asymptotic to \((\operatorname{li}(2X)-\operatorname{li}(X))/\phi(Q_0)\). Residues forcing any \(p\le D\) to divide \(n-1\) have measure zero on both sides. [Gallagher](https://doi.org/10.1007/BF01403187) · [Quantitative prime number theorem, Theorem 2(i)](https://terrytao.wordpress.com/2015/02/22/254a-notes-7-linniks-theorem-on-primes-in-arithmetic-progressions/)

Here one must sum relative errors against the **probabilities** of the marked monomials. At order \(i\) their probability sum, before the coefficient bound, is at most \(\mu^i/i!\). All the lifted low-prime classes together have mass one. Thus \(e^{2\mu}\) bounds the total absolute mass of the comparison polynomial. The factorial remainder adds at most \(4^{b+1}\mu^{b+1}/(b+1)!\). The relative prime-counting error multiplied by these factors is \(o(\exp(-A\Gamma\log L))\) for each fixed \(A\), since \(1/\delta-(2+3\eta)>1+2\eta\). This establishes the analogue of (4), sufficient for exactly the same Bonferroni and tail comparisons. For the uncapping and very far intervals, dropping primality costs \(O(\log X)\) in the probability bound. This proves the prime variant.

Equation (1) controls every factor contributed by primes up to \(D\). At shifts below \(T\), two additional large prime factors can still violate the divisor bound. Obtaining an actual endpoint that eliminates these remaining failures would settle the original question.

## The logarithmic factors at the square-root scale

For the coefficient-2 progression, the preceding argument can be sharpened to give an absolute \(C\) such that
\[
 s(D)\le \exp\!\big(C(\log D)^2\log\log D\big)                          \tag{5}
\]
for all sufficiently large \(D\). More precisely (1) holds for \(X^{1-o(1)}\) integers in \((X,2X]\) whenever \(\log X\ge C(\log D)^2\log\log D\) and \(D\) is sufficiently large. In this last count, if \(X\) is arbitrarily larger than \(D\) the proof can first use the larger cutoff calibrated by \(\log X=C(\log D')^2\log\log D'\), and then drop primes between \(D\) and \(D'\). One can use the larger cutoff to retain the optional two primes above \(D\). If \(n-1\) must be prime, there are unbounded good scales with \(\log X\asymp(\log D)^3(\log\log D)^2\).

Take \(L=\log D,\ K=\lfloor L^4\rfloor,\ H=\lfloor L^{0.9}\rfloor\), and now \(w=\lfloor L^2\rfloor\) in the ordinary progression. The base residues are all zero. Use the following choice of labels at each prime \(p>w\). In the prefix event \(F\) count this prime only at the labels \(k\le K\) with \(2k<p\). For \(k\le H\) require no hits. For \(H<k\le w/2\) impose \(2\tau(k)U_k\le k+2\), with \(U_k\) the divisor count at the counted primes. For \(w/2<k\le K\) impose \(2\tau(k)L^{1/20}U_k\le k+2\). Only labels in the last range omit primes above \(w\).

The exact row at \(p\) is still mutually exclusive on its designated labels. Before Harris conditioning the marginal can increase by at most a factor \(1+O(\min(K/p,1))\), with a bounded factor also for the smallest \(p>w\), because at most \(\min(K,p/2)\) labels are designated. This increases the reciprocal-prime sum by \(O(1)\): use \(\sum_{w<p\le2K}1/p=O(1)\) and \(\sum_{p>2K}K/p^2=O(1)\). The same bounds hold with the single forbidden class for \(n-1\) prime. The common dominating \(U\) consequently has \(\mathbb EU^s\ll(L/\log w)^{2^s-1}\) with a uniform constant for \(1\le s\le 3/2\), by the same local product estimate.

The total prefix failure mean in the independent-label array is now \(O(L)\). In the range \(H<k\le w/2\) use \(\#\{k:k/\tau(k)\le t\}\ll t\log(2t)\), giving at most \(O(\mathbb EU\log(2U))=O(L)\). Indeed with \(t=1/\log L\) one has \(u\log(2u)\ll t^{-1}u^{1+t}\), and \((L/\log w)^{2^{1+t}-1}\ll L/\log w\). For \(k>w/2\), Markov at \(s=3/2\) bounds the sum by
\[
 L^{\,2^{3/2}-1+3/40}\sum_{k>w/2}\tau(k)^{3/2} k^{-3/2}
 \ \le\ L^{\,2^{3/2}-2+3/40+o(1)}=o(L).
\]
The individual bulk probabilities are uniformly \(o(1)\), again by taking the \(1/5\) moment. The early no-hit cost is \(\exp(-O(H\log L))\). Thus \(\mathbb P_*(F)\ge e^{-C_1L}\) for an absolute \(C_1\), and the factorial moment of \(Z\) is at most \((C_2 L)^r/r!\). [Divisor-counting asymptotic used here](arithmetic-mean.md#counting-the-relevant-shifts-at-one-divisor-value)

Conditioned on \(F\) and all the other prime coordinates, at least \(p-\min(K,\lfloor p/2\rfloor)-1\) residue classes are still allowed at \(p\), since undesignated hits have no effect on \(F\) at this prime. This gives a uniform conditional bound on every fixed moment of the omitted divisor factors for \(w/2<k\le K\), by multiplying over \(w<p\le2k\). Their probability of ever exceeding \(L^{1/20}\) is \(o(1)\) conditional on \(F\), by a union bound with a fixed exponent greater than 100. The same single-coordinate estimate gives the conditional tail second moment \(O((L/\log w)^3)\) at any \(k>K\). The estimates for free small-prime lifts and the tail sum (3) are unchanged. Here the missing-prime factors can be correlated with the prefix, and the stated conditional bound explicitly accounts for this dependence.

One can now take \(\Gamma=C_3 L\), \(T=\lceil e^\Gamma\rceil\), and caps \(e_p=\lfloor6\Gamma/\log p\rfloor\) with an absolute \(C_3>C_1+5\). Increase it further if two extra forced primes are used. In the Bonferroni comparison take \(r=C_4L+O(1)\) even, choosing \(C_4\) so that \((C_2L)^{r+1}/(r+1)!<e^{-5\Gamma}\). The rank for comparing one test is \(O(L\log L)\). The logarithm of the total number of marked monomials and lifted residue classes is at most \(C_5 L^2\log L\). When \(\log X\ge C L^2\log L\) with \(C\) sufficiently large, the rounding error is \(O(X^{-1/2})\). At \(\log X\asymp L^2\log L\), the optional uncapping and far-tail estimates are still exponentially smaller than \(\mathbb P_*(F)\). The base progression here costs only \(\log Q_0=O(L^2)=o(\log X)\), proving the ordinary assertion and (5).

In the prime variant use \(w=\lfloor L^2\log L\rfloor\). All the moment estimates still apply. Now the logarithms of the base modulus and the largest modulus in a joint test are both of order \(L^2\log L\). Use good scales \(V\) with \(\log V\) a sufficiently large constant times \(L^2\log L\). Take \(\log X\) to be a sufficiently large constant times \(L^3(\log L)^2\). The quantitative Linnik error is \(O(e^{-C_6 L\log L})\) with \(C_6\) as large as needed, including after allowing for the absolute monomial mass. The base prime progression costs \(X^{o(1)}\), as required.
