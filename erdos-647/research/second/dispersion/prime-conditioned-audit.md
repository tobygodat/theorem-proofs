# Audit of the prime-conditioned upper bound

**Verdict.** Equation (2), its uniformity in the shifts and the two stated corollaries follow from the certificate estimates used in equation (6). Choose \(c_1<1/16\) so every high certificate prime is covered by the imposed avoidance. The proof establishes a joint upper count. A relative assertion about a growing prime locus would additionally require its size. The prime-endpoint corollary uses exactly such a lower bound, the prime number theorem in a fixed progression. [Statement and proof](../prime-conditioned.md), [certificate construction](../stopped-transfer.md#from-the-square-root-bound-up-to-logarithmically-many-violations)

**Certificate count.** In a fixed small-prime class, write \(z=e^L,\ H=\lfloor V^2\rfloor\). Equation (6) supplies an unconditioned certificate mean \(\gg L\) uniformly in this class, with each named product at most \(e^{bL}\). Deleting \(J\) labels costs at most \(J\le c_2V/L\le c_2L\). Given avoidance at the distinguished labels, every other row at \(p>H\) has hit probability \(1/(p-J)\). The event that the smallest \(t_k\) hit primes have small enough product is increasing, including \(t_k=0\). Its marginal therefore increases. The one-choice rows remain negatively associated, and are independent over primes.

For \(r\le R+1,\ R\asymp\theta V/L,\ J\le R\), the number of named specifications is at most
\[
 H^r\sum_{q\le e^{brL}}(r+1)^{\omega(q)}\le H^r e^{2brL+O(1)}.
\]
All named primes exceed \(H\), hence \(r+1<p\). The modulus and prime-to-label assignment determine each first-hit list. An unassigned prime excludes the \(J\) distinguished residues plus some of the first-hit-list labels, in all at most \(B=J+R+1\). In logarithmic block \(i\) the sum of excluded local densities is \(O(B)\) and the no-hit probability is \(\ge e^{-O(B)}\) since \(B/H=o(1)\). Adjacent Bonferroni ranks of size \(C_A(B+i+1)\) give relative gap \(O(e^{-AR}2^{-i-2})\). After summing the block gaps, a specification costs \(\exp(O_A(BL))\) expanded congruences. Indeed the log cost is bounded by
\[
 O_A\bigg(\sum_{i=0}^{O(\log L)}(B+i+1)(1+L2^{-i}+\log(B+1))\bigg)
 =O_A(BL).
\]
This remains valid for bounded \(R\). Each term is one CRT class, uniformly in the interval location. Its model main term for the full specification has the factor \(P_E\), since outside avoidance the specification contributes zero.

**Selberg denominator.** The squarefree-union inequality is valid even with repeated primes between the \(J\) auxiliary divisors. The coefficient at \(p\) for a nonempty set of positions is \((1+1/p)^J-1\le (1-J/p)^{-1}-1\). The restriction \(q_i\le Z^{1/J}\) ensures their squarefree union is \(\le Z\). If \(Z^{1/J}\le z^4\), take \(c_7\le1/128\) so the term 1 suffices. Otherwise the full squarefree Euler mass on \((z,(Z^{1/J})^{1/4}]\) is \(\gg V/(JL)\). Its normalized expected log product is at most \((1/4+o(1))\log(Z^{1/J})\), proving the truncation lower bound. The first-range Euler mass retains \(1-o(1)\) at \(d\le Z\) since \(J\log H=o(V)\).

There is a shorter denominator proof which also works in real dimension \(0<h\le J\). For the Selberg primes put \(g(p)=h/p\) and \(y=\exp(V/(128(1+h)))\). Keep the first sifting range and just \(z<p\le y\) in the second, taken empty when \(y<z\). Under normalized weights \(g(p)/(1-g(p))\), the expected log product is at most \(h(\log H+O(1))+h(\log y+O(1))<V/32\). Markov retains at least half the Euler mass below \(D_s=e^{V/16}\). The second Euler product is \(\gg(cV/((1+h)L))^h\), by \(-\log(1-h/p)\ge h/p\) and Mertens, also when \(y<z\) by decreasing \(c\). This avoids raising a one-dimensional asymptotic to a growing power.

For the optimal weights write \(g_d=\prod_{p\mid d}g(p)\), \(h_d=\prod_{p\mid d}g(p)/(1-g(p))\) on squarefree support, \(G=\sum_{d\le D_s}h_d\) and \(G_d(v)=\sum_{e\le v,(e,d)=1}h_e\). The coefficients are
\[
 \lambda_d=\mu(d)\prod_{p\mid d}(1-g(p))^{-1}G_d(D_s/d)/G.
\]
The inequality \(|\lambda_d|\le1\) follows by including in \(G\) every product \(ef,\ e\le D_s/d,\ (e,d)=1,\ f\mid d\). Diagonalization of \(\sum_{d,e}\lambda_d\lambda_e g_{[d,e]}\) gives \(1/G\). Indeed \(g_{[d,e]}=g_d g_e\sum_{r\mid(d,e)}1/h_r\); minimize the resulting sum of squares using \(\lambda_1=1\). The square expands into at most \((\sum_{d\le D_s}\tau_J(d))^2\le D_s^2(1+\log D_s)^{2J}\) congruences counted absolutely. This costs \(X^{1/8+o(1)}\).

**Normalization and final sign.** The small-prime class has \(X/M^*+O(1)\) trial points. Small forbidden primes \(W<p\le z_1\) divide neither \(M\) nor one another, so the surviving fraction of classes is exactly their local product. Multiplying each two-sided high-prime polynomial by the nonnegative sieve square preserves the comparison in either sign. Its model mass factors as \(P_E/G\) times the conditional certificate mass. Choosing \(A,B\) in the thinned Bonferroni estimate first, then \(\theta\), then \(c_1,c_2\), leaves an additive \(e^{-cV}\) per normalized class. This costs less than the target since \(J\log V+R=o(V)\). On at most \(\lambda/4\) violations the thinning product is at least \(e^{-u\lambda/2}\), and its model upper bound is \(e^{-u\lambda}\). Summation over the retained classes proves (2). For the adaptive corollary one pays \(\binom{T}{J}\), which cancels the growing \(J^J\) up to an absolute factor to the \(J\)-th power.

I replayed the three complete-period cases in the [root verifier](../check-prime-conditioned.py). Their conditional sample sizes were 11,520, 7,425 and 4,480. Those cases exercise the conditional congruences and the signed comparisons. The growing-rank and denominator arguments above supply the asymptotic justification.
