# Factoring the unprotected shifts

Write \(V=\log X\) and call a shift rough if \(n-k\) has no prime divisor in \((W,X^{1/16}]\). The [prime-conditioned bound](../prime-conditioned.md) deals with a candidate having at least \(J\) rough shifts in \([1,W]\), even when those shifts are chosen after observing \(n\). The [weighted extension](adaptive-upper.md) also allows the selected shifts to have several medium prime factors. The alternative can be analyzed on two arithmetic families. In the first, factoring the unprotected shifts gives genuine pointwise failures on almost every constructed endpoint. In the second, full factorization leaves an exact simultaneous-primality condition.

## Genuine failures on the prime and almost-prime family

Use the simultaneous construction at the end of the [switched-prime note](../transfer-improvement/prime-switch.md#all-compulsory-cofactors-and-a-longer-genuine-window-on-these-same-endpoints). On its arbitrarily large good scales write \(L=V^{0.49},\ D=\lfloor e^L\rfloor,\ z_0=X^{1/250000}\). Denote the fourteen shifts \(1,2,3,4,5,6,8,9,10,12,18,20,24,120\) by \(B\). Let \({\cal U}\) be the endpoints in that proof on its base progression and critical event \(EF\) satisfying all three conclusions of its simultaneous construction. In particular \(n-1\) is prime, \((n-2)/2\) is prime or a product of two distinct primes above \(X^{1/8}\), all fourteen large cofactors avoid primes up to \(z_0\), and the specified genuine and all-shift smooth-part inequalities hold.

**Consequence.** A proportion \(1-o(1)\) of \({\cal U}\) has **both** the following properties.

1. Every \(k\le V^{1/8}\) outside \(B\) satisfies \(\tau(n-k)>k+2\). Distinct primes in \((D,z_0]\) alone certify each of these failures.
2. Among **all** \(k\le V\), at most \(V^{0.495}\) shifts outside \(B\) have no prime divisor in \((D,z_0]\). Thus for every \(W=\lfloor V^{1-\xi}\rfloor,\ 0<\xi<1/2\), the rough-shift count through \(W\) is \(o(\sqrt V)\). The assertion holds even if the rough shifts are selected after the entire integer is factored.

Here is the normalization required for this conclusion. Let \(\mathbb E_0\) denote arithmetic average on the ordinary base progression, \(b=\Pr_{*,0}(EF)\), and \(\Pr_0({\cal U})\) its actual relative count. The last part of the switched-prime proof gives
\[
                   \Pr_0({\cal U})\gg b(L/V)^{14},\qquad b=e^{-o(\Gamma)}
                                                                    \tag{1}
\]
with its \(\Gamma=L^{1+\eta}\). In detail its lower bound in prime normalization is \(\gg P_*(L/V)^{13}\). The prime-to-ordinary normalization ratio is \(\asymp(\log y_0)/V\), and \(b=P_*\prod_{y_0<p\le D}(1-1/p)\asymp P_*(\log y_0)/L\). Its ordinary external-progression estimate for \(EF\) has main term \(b/q\), with the absolute errors summed against any fixed divisor-function weight through \(X^\sigma,\ \sigma<1\), bounded by \(o(e^{-4\Gamma})\). These two inputs are from that proof. A bare lower count \(X^{1-o(1)}\) would not suffice for the conclusion.

For \(k\notin B,\ k\le V^2\) put \(\omega_k=\#\{D<p\le z_0:p\mid n-k\}\). For fixed \(0\le t<1\), with \(0^0=1\),
\[
         \frac1{|{\cal U}|}\sum_{n\in{\cal U}} t^{\omega_k}
                    \ll_t (L/V)^{1-t}.                                \tag{2}
\]
At each \(D<p\le z_0\) forbid the fourteen residues and independently forbid residue \(k\) with probability \(1-t\). The residues are distinct. Averaging the no-hit indicator over these auxiliary coins gives \(t^{\omega_k}\) at every point of \({\cal U}\). Majorize it by the nonnegative Selberg square, with the local indicator meaning that the residue is forbidden by the coins. In the joint prime-and-coin model its density is \(g(p)=(15-t)/p\). Choose sieve weights optimized for this \(g\), supported on \(d\le X^{1/16}\). The auxiliary coins may be averaged after the pointwise inequality. The CRT terms then involve \(q\le X^{1/8}\) and at most \(45^{\omega(q)}\) contributions per squarefree \(q\), from three divisor assignments and at most fifteen choices of residue per prime. The ordinary external-progression estimate therefore gives upper mean \(b/G+o(e^{-4\Gamma})\). In the Selberg denominator the full normalized Euler product has expected log divisor at most \(15\log z_0+O(1)<V/32\). At least half its mass fits below \(X^{1/16}\), so \(1/G\ll_t (L/V)^{15-t}\). Division by (1) gives (2).

Take \(t=1/2\). Failure of the certificate \(2^{\omega_k}>k+2\) costs at most \(O((k+2)V^{-0.255})\) in relative measure. Summing through \(V^{1/8}\) costs \(O(V^{-0.005})\). This proves the first assertion, including simultaneity. Taking \(t=0\) gives an expected \(O(V^{0.49})\) zero-hit shifts through \(V\). Markov's inequality gives the second assertion with loss again \(O(V^{-0.005})\). The few possible rough shifts in \(B\) add at most fourteen. Thus \(X^{1-o(1)}\) actual integers retain the previous positive conclusions while exhibiting the prime-poor alternative and the displayed pointwise contradictions to being witnesses.

The proof applies to the population satisfying the critical event in the switched-prime construction. Both estimates leave an exceptional set. In particular they do not exclude a single prime-poor candidate.

## An exact complementary-prime reduction

Fix \(1/2<a<1\) and \(0<b<\min(1-a,a/3)\). Set \(T=W=\lfloor V^a\rfloor,\ D=\lfloor\exp(V^b)\rfloor\). For every sufficiently large \(X\) there is an explicit type of residue class modulo \(Q=X^{o(1)}\) with the following properties.

* For **every** \(X<n\le2X\) in the class, the genuine inequalities at all \(k\le T\) are equivalent to simultaneous primality of \(T\) specified linear cofactors. On this class at most fourteen shifts can be rough.
* There are \(X^{1-o(1)}\) integers in the class satisfying the complete periodic divisor test at \(D\). Each even has \(2\tau((n-k)_{\le12D})\le k+2\) for all \(k\le T\). Thus a proof based on choosing a medium divisor at each unprotected shift, then checking these truncated budgets, cannot exclude this family.
* For fixed \(T,D\), Dickson's conjecture gives arbitrarily large integers simultaneously passing the genuine prefix with exactly fourteen rough shifts (fixed \(W=T\)). This conditional finite-prefix consequence asserts no uniform height as \(T\) grows.

Use the profile \(A(k)=2^{v_2(k+8)}5^{v_5(k+30)}k/(2^{v_2(k)}5^{v_5(k)})\). The [verified profile inequality](../../prime-branches/obstruction.md#sharpness-for-any-fixed-set-of-sieve-primes) gives \(2\tau(A(k))\le k+2\) always, and \(4\tau(A(k))>k+2\) exactly at \(k\in B\). Set
\[
      m_k=\left\lfloor\log_2\!\left(\frac{k+2}{2\tau(A(k))}\right)\right\rfloor .
\]
Attach \(m_k\) distinct primes from \((8D,9D]\) to each \(k\le T\), without reusing a prime, and let \(G_k\) be \(A(k)\) times their product. There are \(O(T\log T)\) attachments, and all primes are larger than \(T\). Thus \(2\tau(G_k)\le k+2<4\tau(G_k)\). Impose \(n\equiv k+p\bmod p^2\) for each attached \(p\). At each prime \(p\le w=2T+64\), prescribe the center \(-8\) at 2, \(-30\) at 5 and 0 elsewhere, modulo the smallest \(p^{e_p}>4D+T+50\). This fixes the low-prime part at \(k\le T\) to \(A(k)\). For each \(k\) choose a fresh prime \(\ell_k\in(10D,11D]\) and prescribe \(n\bmod\ell_k\) outside \([1,T]\) with \((n-k)/G_k\) a quadratic nonresidue modulo \(\ell_k\). At least \((\ell_k-1)/2-T>0\) choices remain. Existence of enough primes in each of the two fixed-ratio intervals follows from the prime number theorem. The CRT gives one class with
\[
                       \log Q=O(T\log(T+2)\log D)=o(V).
\]

For every trial point in this class \(u_k=(n-k)/G_k\) is coprime to \(G_k\), is a nonsquare, and satisfies \(u_k\ge X^{1-o(1)}\) uniformly. Hence \(\tau(n-k)\le k+2\) is exactly \(\tau(u_k)\le\lfloor(k+2)/\tau(G_k)\rfloor\in\{2,3\}\), equivalent to \(u_k\) prime. At \(k\notin B\) at least one medium prime was attached. If all cofactors are prime, each exceeds \(X^{1/16}\), so there are exactly \(m_k\) medium prime divisors at \(k\), with exactly fourteen zero counts. For fixed parameters the linear forms are primitive and admissible. At \(p\mid Q\) each has a fixed nonzero value modulo \(p\), since every prime exponent in \(G_k\) is strictly below its exponent in \(Q\). At \(p\nmid Q\) we have \(p>T\), and at most \(T\) roots. Distinct shifts give nonproportional forms. This proves the conditional assertion.

For completeness, the count of truncated survivors uses only interval CRT counting. On the base class let \(E\) require each prime \(w<p\le12D,\ p\nmid Q\) to miss all \(T\) shifts. Its model mass \(P=\prod(1-T/p)\ge \exp(-C T\log V)=X^{-o(1)}\). Adjacent Bonferroni ranks \(h,h+1\) with even \(h\asymp C' T\log V\) approximate this mass to relative \(o(1)\), since the sum of the forbidden probabilities is \(O(T\log V)\) and the gap is bounded by \((e\sum T/p/(h+1))^{h+1}\). The absolute number of CRT classes used is at most \(\exp(O(h\log(12DT)))=X^{o(1)}\). On \(E\), the \(12D\)-smooth part is exactly \(G_k\) for every \(k\le T\). The same comparison after specifying \(d\mid n-k,\ (d,Q)=1\) gives an upper probability
\[
    (1+o(1))\frac P d \prod_{\substack{p\mid d\\w<p\le12D,\ p\nmid Q}}
                   (1-T/p)^{-1}+X^{-1+o(1)}.                           \tag{3}
\]
Incompatible classes give zero. Removing specified primes only improves the relative Bonferroni error. Each expanded term costs \(O(Q/X)\) regardless of \(d\).

For \(T<k\le4D\) the part at \(p\le w\) divides \(A(k)\). Let \(v\) be the part supported on \(w<p\le D\), a range coprime to \(Q\). Use \(\tau(v)^2\le d_4(v)\le4\sum_{d\mid v,\,d\le(2X)^{3/4}} d_3(d)\), by singling out a largest factor in an ordered factorization into four. Applying (3), the conditional second moment on \(E\) is \(\ll(\log D)^3\), uniformly in \(k\). The Euler factors have leading term \(3/(p-T)\) and the correction to the logarithm from replacing \(p-T\) by \(p\) is \(O(\sum_{p>w}T/p^2)=O(1)\). The total rounding before division by \(P\) is \(X^{-1/4+o(1)}\). Therefore the conditional probability of any \(4\tau((n-k)_{\le D})>k+2\) in this range is at most
\[
                O((\log D)^3)\sum_{k>T}\frac{\tau(A(k))^2}{(k+2)^2}
                     \le V^{3b-a+o(1)}=o(1).
\]
Here \(\tau(A(k))=k^{o(1)}\) as \(k\to\infty\). For \(k>4D\) the complete small-divisor count \(B_D\le D\) is sufficient deterministically, including the periodic continuation. This proves the \(X^{1-o(1)}\) assertion. The height remains far above \((D+1)^2\).

Finally, the true prefix in this saturated class can itself be upper-sifted through dimension \(T\). Take \(w<p\le\exp(V/(128T))\), omitting \(p\mid Q\), and Selberg weights supported at \(d\le X^{1/16}\). All \(T\) residues must be avoided if the cofactors are prime. The expected log divisor in the denominator is \(<V/32\), so at least half the Euler mass fits. The omitted base primes above \(w\) have reciprocal sum \(O(T\log T/D)=o(1)\), and absolute rounding costs \(X^{-1+1/8+o(1)}\) relative to the progression. Thus the prefix count is
\[
           \ll \frac XQ \exp(-(1-a+o(1))T\log V).
\]
This bound still grows. Off this class the cofactors need not have saturated budgets. On the class a composite \(u_k\) gives a decisive violation, but the sieve supplies no such cofactor at every location. The signed CRT count in the [square interval](ordered.md#cancellation-in-the-original-square-interval) counts one prime in each ordered block and does not determine these individual residual primalities.
