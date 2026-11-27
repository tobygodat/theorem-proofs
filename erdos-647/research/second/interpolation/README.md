# What interpolation forces at a divisor-bounded endpoint

Write \(D(x)=\max_{1\le m\le x}\tau(m)\), and call \(h\) a failure at \(n\) if \(1\le h<n\) and \(\tau(n-h)>h+2\). The convention at \(h=n\) contributes no failure. For \(K^2/4\le n\le2K^2\), at least \(K/(131072\log K)\) distinct primes divide \(\binom{n-1}{K}\) and hit only passing shifts greater than \(K/16384\), uniformly for large \(K\). A version allowing all of Konyagin's growing rational denominators gives \(\gg K^{4/5}\) such primes. The existence of a survivor above 24 remains open. [Sifted reciprocal proof](sifted.md) · [Growing-denominator proof](binomial.md)

## The primes supplied by the two theorems

Put \(E(K)=\exp((\log K)^2/(20\log\log K))\). Fix an exponent \(\theta\in(2/5,3/5)\) for which \((K,K+K^\theta)\) contains \(\gg_\theta K^\theta/\log K\) primes for every sufficiently large \(K\). One may take \(11/20\). Van Doorn and Tang prove that if \(2K<N\le E(K)\), at least one prime in \((K,K+3K^\theta)\) divides the product of the \(N-j\), \(1\le j\le K\). Their proof gives more when \(K^{2-\theta}/2<N\le E(K)\). Among the integers \(d\in(K,K+K^\theta)\), only \(o(K^\theta/\log K)\) satisfy \(\|N/d\|<K^{\theta-1}\). Here \(\|\cdot\|\) is distance to the nearest integer. The larger range of the existence theorem includes a separate elementary case. [Van Doorn and Tang, November 17 revision, §§2–6](https://arxiv.org/html/2606.19863v2#S3)

For a prime outside that exceptional set, \(j=N\bmod p\) satisfies

\[
 pK^{\theta-1}\ \le j\le p-pK^{\theta-1} < K,\qquad j>K^\theta. \tag{1}
\]

The last upper bound uses \(p-K<K^\theta<pK^{\theta-1}\). In particular, the proof produces \(\gg_\theta K^\theta/\log K\) distinct primes hitting shifts **beyond** \(K^\theta\). Its exceptional-set estimate is an upper bound for the very set that could hit \(j\le K^\theta\).

For \(\theta=11/20\), large shifts can also be selected in the paper's remaining elementary case \(2K<N\le K^{2-\theta}/2\). Write \(tK<N\le(t+1)K\), \(2\le t\le K^{1-\theta}/2\). If \(N\ge tK+tK^\theta\), take \(K<p<K+K^\theta/2\), giving \(K^\theta\le N-tp\le K\). Otherwise take \(p=K+x\) with \(tK^\theta/(t-1)<x<(t/(t-1)+1/2)K^\theta\). Then \(K/4<N-(t-1)p<K\), since \((t+(t-1)/2)K^\theta<3K/4\). Both intervals are inside the outer band, and both contain \(\gg K^\theta/\log K\) primes by subdividing into intervals with exponent \(0.525<\theta\). This establishes large-shift availability in the elementary range. [Baker–Harman–Pintz, quantitative lower bound on p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31)

For #1095 let \(g(K)\) be the least \(m>K+1\) for which every prime divisor of \(\binom mK\) exceeds \(K\). Konyagin proved \(\log g(K)\gg(\log K)^2\). The arithmetic input is different. For \(m=N-1\), Legendre's formula shows that \(p\nmid\binom{N-1}{K}\) entails

\[
 (N-1)\bmod p^e \ \ge K\bmod p^e\qquad(e\ge1).
\]

Indeed each difference of the three floor terms at \(p^e\) is zero or one. If \(wp=K+s\) with \(0<s<p\), the unit-digit condition gives \(N\bmod p=0\) or \(p-s<N\bmod p<p\). Consequently \(N/(wp)\) lies within \(s/(wp)\) of a rational of denominator \(w\). Konyagin exploits many \(u=wp\) in a short interval with \(w\le K^\gamma\). The allowed denominator comes from this same digit inequality. [Konyagin, original theorem](https://doi.org/10.1112/S0025579300007555) · [Trifonov, §4.3, proof of the rational-approximation step](https://www.math.bas.bg/serdica/1998/1998-319-338.pdf#page=18) · [Ecklund, Erdős and Selfridge, original definition](https://www.renyi.hu/~p_erdos/1974-01.pdf)

## A necessary size for a failure after rescaling

Suppose \(n=aN+b\), with \(a\ge1\), \(b\ge0\). A hit \(p\mid N-j\) maps to \(h=b+aj\), with \(n-h=a(N-j)\). For all such hits,

\[
 \tau(n-h) \le 2\tau(a)D(N/K). \tag{2}
\]

This follows from \(\tau(xy)\le\tau(x)\tau(y)\), even when \(p\) divides the remaining cofactor. For a prime from (1) to produce a failure, it is necessary that

\[
 2D(N/K)>\frac{a K^\theta+b+2}{\tau(a)}\ge K^\theta. \tag{3}
\]

Let \(m(t)=\min\{v:\tau(v)>t\}\). In particular \(N>K\,m(K^\theta/2)\) is necessary. The maximal-order upper bound for the divisor function gives, along any such sequence of failures,

\[
 \liminf_{K\to\infty}
 \frac{\log N}{\log K\,\log\log K}\ \ge\ \frac{\theta}{\log 2}. \tag{4}
\]

To see this, if \(\log(N/K)\le c\log K\log\log K\) for some \(c<\theta/\log2\), monotonicity and the maximal-order upper bound give \(D(N/K)\le K^{c\log2+o(1)}\), contradicting (3). This includes every fixed polynomial \(N\le K^A\). In that range **every** prime picked by (1) lands at a provably passing shift, uniformly in the positive integer scaling and nonnegative translation. [Nicolas and Robin, explicit divisor bound and Wigert's maximal order](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D424A2915C0A748C93CF4962D0120B94/S0008439500065188a.pdf/majorations_explicites_pour_le_nombre_de_diviseurs_de_n.pdf)

There is a necessary factorization condition throughout the larger range \(N\le E(K)\). Write \(N-j=uv\), with all prime factors of \(u\) at most \(K\) and all prime factors of \(v\) greater than \(K\). Counting prime factors with multiplicity gives

\[
 \tau(v)\le 2^{\Omega(v)}
 \le 2^{\log N/\log K}
 \le K^{\,(\log2)/(20\log\log K)}.
\]

Any failure at the mapped shift from (1) therefore requires

\[
 \tau(u)>
 \frac{a}{\tau(a)}K^{\,\theta-(\log2)/(20\log\log K)}. \tag{5}
\]

This accounts for **all** primes above \(K\) dividing the term, including their powers. Pairing the guaranteed prime with a divisor-rich part at that *same* shift is the missing arithmetic condition. The compulsory prime forms fit (2)–(5) with \(a\) equal to their respective denominators.

There is a direct lower cutoff in the original endpoint variable. For any sequence of actual failures with \(n=aN+b,\ h=aj+b,\ a\ge1,\ b\ge0,\ j\ge K^\theta,\ N\le E(K)\),

\[
 \liminf_{n\to\infty}
 \frac{\log h}{\sqrt{\log n\,\log\log n}}\ \ge\ \theta\sqrt{10}. \tag{5a}
\]

Indeed \(h<D(n)=n^{o(1)}\) bounds both \(a\le h\) and \(b\le h\). Hence \(\log N=(1-o(1))\log n\). Writing \(S=\log K\), the size hypothesis gives \(S^2\ge20\log N\log S\), first implying \(S\ge\sqrt{20\log N}\) and then \(S^2\ge10\log N\log(20\log N)\) for large \(n\). Now \(h\ge K^\theta\) proves (5a). In particular no nonnegative integral rescaling moves this guaranteed family of primes into any fixed power of \(\log n\). Other primes in the same band may hit an early shift.

## The size forced by having many nearly saturated shifts

Here is an elementary bound for an individual interval. Take \(W\) consecutive positive integers \(m_i\le n\), \(2\le Y\le W\), and \(T>1\) with \(\log_2 T>\log n/\log Y\). Then

\[
 \#\{i:\tau(m_i)\ge T\}
 \ \le\ \pi(Y)+
 \frac{\Omega((W-1)!)}{\log_2 T-\log n/\log Y}. \tag{6}
\]

For each prime \(p\le Y\), remove one index at which \(v_p(m_i)\) is maximal. For every \(p^e\) dividing a remaining term, its multiples in the original interval are spaced \(p^e\) apart and include the removed \(p\)-maximum. At most \(\lfloor(W-1)/p^e\rfloor\) such multiples remain. Thus the product of the parts supported on primes \(\le Y\) of all remaining terms divides \((W-1)!\). Each term has at most \(\log n/\log Y\) prime factors above \(Y\), counted with multiplicity. Since \(\tau(m_i)\le2^{\Omega(m_i)}\), summation proves (6). Also \(\Omega((W-1)!)\le W\sum_{p\le W}1/(p-1)\ll W\log\log(3W)\).

In particular, fix \(\eta,c,\rho>0\). If at least \(\eta K\) of \(K\) consecutive integers at most \(n\) have \(\tau(m)\ge c K^\rho\), then

\[
 \boxed{\displaystyle
 \log n\ \ge\ \frac{\rho}{\log2}(\log K)^2
                   -O_{\eta,c,\rho}(\log K\,\log\log K).} \tag{7}
\]

Indeed take \(W=Y=K\). After the removal at least \(\eta K-\pi(K)\) such terms survive. At one of them the part on primes at most \(K\) has \(\Omega=O_{\eta}(\log\log K)\). The other part has \(\Omega\le\log n/\log K\), which proves (7), including when the denominator in (6) would be nonpositive.

To see the relevance to the residue interval, suppose one attempts to exclude prime \(p\in(K,K+3K^\theta)\) from the shift \(h\) using a known \(d_h\mid n-h\), with \(p\nmid d_h\), \(p d_h<\sqrt{n-h}\), and \(4\tau(d_h)>h+2\). A hit at \(h\) would indeed give \(\tau(n-h)\ge 2\tau(p d_h)=4\tau(d_h)>h+2\), by pairing divisors with complements. If even a fixed positive fraction of the shifts in \([K/2,K]\) have such a background divisor, then \(\tau(n-h)>K/8\) at all of them. Equation (7) forces \(\log n\ge(\log K)^2/\log2-O(\log K\log\log K)\). This lies strictly **above** the entire range \(n\le E(K)\) of the proposed interpolation argument. In particular, such certificates cannot cover almost every residue in \([1,K]\) there, for any endpoint.

More locally, if \(n\le E(K)\), then in **every** \(W\)-term subinterval with \(W=\lfloor K^\gamma\rfloor\), \(\gamma>0\) fixed, all but \(O_{\gamma,\rho}(W\log\log K/\log K)\) terms have \(\tau(m)<K^\rho\). Apply (6) with \(Y=W\) and \(T=K^\rho\). This controls the frequency of large values. A single exceptional value can still certify failure.

Conversely, an exact conditional transfer is available. If for every \(1\le j\le K\) a shift \(h=u+j\) has a divisor \(d_h\mid n-h\) coprime to every prime in \((K,K+3K^\theta)\), with \((K+3K^\theta)d_h<\sqrt{n-h}\) and \(4\tau(d_h)>h+2\), then a survivor with \(n-u>2K\) must satisfy \(n-u>E(K)\) for \(K\) sufficiently large. Apply the prime-product theorem to \(N=n-u\) and pair divisors as above. In the range \(K^{2-\theta}/2<N\le E(K)\) one can permit uncovered labels, but must have \(\gg_\theta K^\theta/\log N\) of them if \(n\) survives. The primes from (1) must all use these labels, and each \(N-j\) admits at most \(\log N/\log K\) distinct prime divisors exceeding \(K\). Equation (7) explains why actually obtaining the near-total background coverage for unshifted \(n\le E(K)\) is incompatible with the size range.

## Two local comparisons

For an individual divisor \(d\), write \(r\in[1,d]\) for the least positive residue of \(n\bmod d\). When \(d^2+r<n\), the complemented-divisor test forbids \(1\le r\le2\tau(d)-3\). At least \(d-O(\sqrt d)\) residues remain, since \(\tau(d)\le2\sqrt d\). At \(d=p^e\) the forbidden interval ends at \(2e-1\). In #1095 the unit-digit condition at \(p\) near \(K/w\) confines the **allowed** residues to \(0\) and the last \(wp-K-1\) residues. Multiplication by an invertible residue preserves the number of allowed classes in each test. After the branch is fixed, the fourteen prime forms remove at most fourteen residues at a prime exceeding all their shifts and denominators, provided the prime values themselves exceed that prime. This bound is local to the chosen prime. [Fourteen required forms and denominator bounds](../../prime-branches/obstruction.md)

If a single common factor \(a\) is used in an affine rescaling, the complemented-divisor count from \(ap\) alone is at most \(2\tau(ap)\le4\tau(a)\). Among all positive \(h=b+aj\) there are at most \(\lceil4\tau(a)/a\rceil\le4\) shifts where that count can exceed \(h+2\), regardless of the sign of \(b\). This is independent of the possibility of additional divisors, which (5) quantifies. Explicit integer configurations, the treatment of arbitrary affine placements, and an exact fourteen-prime check follow in [Configurations](configurations.md).
