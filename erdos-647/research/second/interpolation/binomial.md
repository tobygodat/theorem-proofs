# Many binomial prime factors whose shifts all pass

**Pointwise theorem.** For every sufficiently large integer \(K\) and every integer \(K^2/4\le n\le2K^2\), there are \(\gg K^{4/5}\) distinct primes \(p\) dividing \(\binom{n-1}{K}\) for which

\[
 p\mid n-h,\quad 1\le h\le K
 \quad\Longrightarrow\quad h>K^{4/5}\quad\hbox{and}\quad \tau(n-h)\le h+2.
\]

This includes any hypothetical survivor, with no distribution hypothesis on the fourteen early primes. The proof uses the short-interval prime input used by van Doorn and Tang and an elementary exponential-sum estimate. It checks Konyagin's rational denominators explicitly. [Van Doorn and Tang, short-interval hypothesis and Theorem 1.1](https://arxiv.org/html/2606.19863v2#S1) · [Konyagin, binomial theorem](https://doi.org/10.1112/S0025579300007555)

Put \(m=n-1\), \(L=K^{4/5}\), \(\delta=K^{-1/5}\), and \(W=\lfloor K^{1/50}\rfloor\). Count integers \(u\in(K,K+L)\) of the form \(u=wp\) with \(2\le w\le W\), \(p\) prime. At a fixed \(w\), the prime interval starts at \(x=K/w\) and has length \(\Delta=L/w\). Uniformly, \(\Delta/x^{11/20}\ge K^{1/4-(9/20)(1/50)}\). Subdivide it into disjoint intervals of length comparable to \(x^{11/20}\) to obtain \(\gg\Delta/\log K\) primes. Summing \(1/w\) gives \(\gg L\) products. Two different \(p>K^{49/50}\) cannot divide the same \(u<2K\), and the interval has length less than each \(p\), so these products also use distinct primes.

We show that at most \(O(LK^{-2/25})\) integers \(u\in(K,K+L)\) satisfy

\[
 \left|m/u-v/q\right|\le\delta \quad\text{for some integers }v,\quad 1\le q\le W. \tag{13}
\]

Let \(R=\lfloor K^{1/10}\rfloor\) and \(e(t)=\exp(2\pi i t)\). If (13) holds for a given \(q\), then \(\|qm/u\|\le q\delta\le 1/(2R)\) for large \(K\). On this interval the Fejér kernel \(R^{-1}|\sum_{j=0}^{R-1}e(jt)|^2\) is at least \(4R/\pi^2\), by its sine quotient. Expanding this square bounds the count for one \(q\) by

\[
 O\left(\frac L R+\frac1R\sum_{r=1}^{R-1}
       \left|\sum_{K<u<K+L} e(rqm/u)\right|\right).
\]

The inner phase has positive second derivative comparable to \(\lambda=rq/K\), uniformly since \(K^2/5<m<2K^2\). The second derivative estimate gives \(O(L\sqrt\lambda+1/\sqrt\lambda)\). For completeness, when \(\lambda\le1/16\), discard the portions where the monotone first derivative is within \(2\sqrt\lambda\) of an integer. There are \(O(1+L\lambda)\) such portions, each of length \(O(1/\sqrt\lambda)\), since \(f''\asymp\lambda\). On each remaining portion the consecutive differences \(f(j+1)-f(j)\) are monotone within one unit interval and remain at distance at least \(\sqrt\lambda\) from its ends, after discarding the boundary terms. Summation by parts using \(1/(1-e(f(j+1)-f(j)))\) gives \(O(1/\sqrt\lambda)\) per portion because its real part is constant and its imaginary part is a monotone cotangent with variation \(O(1/\sqrt\lambda)\). Combining the portions proves the estimate. Here \(r q/K\ll K^{-22/25}\).

Summing over \(q\le W\), the count in (13), divided by \(L\), is at most a constant times

\[
 W/R+W\sqrt{RW/K}+W\sqrt K/L=O(K^{-2/25}).
\]

For each of the remaining \(\gg L\) products \(u=wp\), use \(q=w\) in (13). Its failure implies \(\|m/p\|>w\delta\). Write \(t=m\bmod p\) and \(s=wp-K\), so

\[
 t>u\delta>K^{4/5},\qquad p-t>u\delta>K^{4/5}>s.
\]

The first positive shift hit by \(p\) equals \(h_0=t+1\), and \(h_0\le p-s\). Thus \(p\) divides all \(w\) numerator terms at \(h_0,h_0+p,\ldots,h_0+(w-1)p\). The denominator \(K!\) has \(p\)-adic valuation exactly \(w-1\), since \(K=wp-s\), \(0<s<p\), and \(p^2>K\). This proves binomial divisibility. All its affected shifts exceed \(K^{4/5}\). Since \(n\le2K^2\) and \(D(n)=n^{o(1)}\), each passes. The value \(D(x)\) denotes the maximum of \(\tau\) through \(x\).

The same argument gives a necessary size for any failure found by a non-approximating \(wp\) at larger \(n\). Whenever \(\|(n-1)/p\|>wK^{-\beta}\), \(wp>K\), and \(w\le K^\gamma\), any affected shift satisfies \(h>K^{1-\beta}\) for \(K\) large and \(\gamma<\beta\). The inequality \(\tau(n-h)\le2D(n/p)\) now implies

\[
 n> K^{1-\gamma}\,m(K^{1-\beta}/2),\qquad
 \liminf\frac{\log n}{\log K\log\log K}\ge \frac{1-\beta}{\log2}
\]

along any such failures, where \(m(t)\) is the least integer with more than \(t\) divisors. This is the binomial counterpart to (3)–(4) of the [main note](README.md).

**All the input primes at almost every scale.** Put \(X=\sqrt n\). For all but \(X^{41/50+o(1)}\) integers \(K\in[X,2X]\), *none* of the primes from *any* eligible \(wp\), including exceptions in (13), divides any \(n-h\) with \(1\le h\le D(n)\). The same holds simultaneously for all primes in \((K,K+3K^{11/20})\). Indeed every relevant prime for either problem exceeds \(X^{49/50}/2\). Only \(O(D(n))=X^{o(1)}\) such primes divide the product of all \(n-h,\ 1\le h\le D(n)\), by the product's size. For each of them and each \(w\le(2X)^{1/50}\), the interval \(wp-(2X)^{4/5}<K<wp\) contributes \(O(X^{4/5})\) possibilities. The outer band adds \(O(X^{11/20})\) possibilities per prime. These counts prove the stated exponent. Thus, under qualitative Dickson for a fixed admissible prefix, there are arbitrarily large endpoints with all fourteen cofactors prime and with every input prime in both interpolations harmless at almost every such in-range scale. For a genuine survivor the counting statement holds unconditionally.
