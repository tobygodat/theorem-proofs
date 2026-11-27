# A positive proportion of binomial prime factors hit large, passing shifts

For every sufficiently large \(K\) and every integer \(K^2/4\le n\le2K^2\), at least

\[
 \frac{K}{131072\log K}
\]

distinct primes \(p\le K\) divide \(\binom{n-1}{K}\), and every shift \(1\le h\le K\) with \(p\mid n-h\) satisfies \(h>K/16384\) and \(\tau(n-h)\le h+2\). These primes are in a fixed small interval immediately above \(K/2\). The order \(K/\log K\) is maximal for the number of distinct primes at most \(K\). At the van Doorn–Tang scale \(p\in(K,K+K^{11/20})\), the same argument puts \(\gg K^{11/20}/\log K\) of their hits in a fixed interior fraction of the shift window. Both assertions hold pointwise in \(n\).

## Sieve bound for a reciprocal

Let \(m\asymp K^2\), \(I\subset[cK,CK]\) be an interval of length \(L\), and \(R\ge2\) be a fixed integer. For \(2\le z\le K^{1/8}\), set \(G(z)=\sum_{r\le z}\mu^2(r)/\varphi(r)\). Uniformly as \(K\) tends to infinity,

\[
 \#\left\{p\in I\text{ prime}:\|m/p\|\le(2R)^{-1}\right\}
 \le \frac{\pi^2}{4R}\frac{L}{G(z)}
      +O_{c,C,R}\big(\sqrt K\,z^2\log^2(2z)\big). \tag{14}
\]

The implicit constant also depends on the fixed comparison constants for \(m\asymp K^2\). Define \(y_r=\mu(r)/(\varphi(r)G(z))\) for \(r\le z\), and \(\lambda_d=d\sum_{d\mid r,\ r\le z}\mu(r/d)y_r\). Möbius inversion gives

\[
 \lambda_1=1,\quad
 \sum_{r\mid d,\ d\le z}\frac{\lambda_d}{d}=y_r,\quad
 \sum_{d,e\le z}\frac{\lambda_d\lambda_e}{[d,e]}
  =\sum_{r\le z}\varphi(r)y_r^2=\frac1{G(z)} .
\]

The last diagonalization uses \((d,e)=\sum_{r\mid(d,e)}\varphi(r)\). The weights vanish off squarefree \(d\). For squarefree \(d\), their absolute value is at most \(d/\varphi(d)\le\tau(d)\), by writing \(r=ds\) and bounding the resulting subsum of \(G(z)\) by \(G(z)\). Hence \(\sum_{d\le z}|\lambda_d|\ll z\log(2z)\).

Let \(F_R(t)=R^{-1}|\sum_{j=0}^{R-1}\exp(2\pi ijt)|^2\), and \(\alpha=\pi^2/(4R)\). The nonnegative kernel \(\alpha F_R(t)\) is at least 1 for \(\|t\|\le1/(2R)\). The nonnegative weight \((\sum_{d\mid v,\ d\le z}\lambda_d)^2\) equals 1 at every prime in \(I\) for \(K\) large. Multiply these two majorants and sum over all integers \(v\in I\).

For \(\ell=[d,e]\le z^2\), evaluate the kernel on \(v=\ell t\). Its constant Fourier coefficient is \(\alpha\), giving \(\alpha L/\ell+O(1)\). A nonconstant frequency \(1\le j<R\) has phase \(jm/(\ell t)\), whose second derivative has magnitude \(\asymp j\ell^2/K\) on \(\ell t\in I\). The elementary second-derivative bound on this interval of length \(O(K/\ell)\) is \(O_R(\sqrt K)\), uniformly in \(\ell\). The proof by the first-derivative test is in [the bounded-denominator calculation](binomial.md). The same bound holds for negative frequencies by complex conjugation. The constant terms sum to \(\alpha L/G(z)\), while all errors are bounded by \(O_R(\sqrt K)(\sum|\lambda_d|)^2\). This proves (14).

We will use \(G(z)\ge(\log z)/8\) for large \(z\). At least \(t/4\) integers through each positive integer \(t\) are squarefree, since \(\sum_{j\ge2}j^{-2}\le 1/4+\int_2^\infty x^{-2}dx=3/4\). Partial summation gives the bound using \(\mu^2(r)/\varphi(r)\ge\mu^2(r)/r\).

## Application to #1095

Take \(R=4096\), \(\delta=1/(2R)\), \(z=\lfloor K^{1/10}\rfloor\), and

\[
 I=(K/2,(1+\delta/4)K/2),\qquad L=\delta K/8=K/65536 .
\]

For large \(K\), \(G(z)\ge (\log K)/90\), and \(90\pi^2/(4R)<1/10\). Apply (14) to \(m=n-1\). Its error is \(O_R(K^{7/10}\log^2 K)=o(L/\log K)\). The ordinary prime number theorem gives \((1+o(1))L/\log K\) primes in \(I\). At least \(L/(2\log K)\) of these primes satisfy \(\|m/p\|>\delta\).

Write \(t=m\bmod p\), \(s=2p-K\), so \(0<s<\delta K/4<\delta p\). We have \(t>\delta p\) and \(p-t>\delta p>s\), so \(h=t+1\le p-s\). Exactly two multiples occur in the numerator, at \(h\) and \(h+p\le K\), versus \(v_p(K!)=1\). Both shifts exceed \(\delta K/2=K/16384\), and all integers up to \(2K^2\) have \(K^{o(1)}\) divisors. This proves the stated result. The binomial no-carry condition is the input in Konyagin's proof of the #1095 bound. [Konyagin's original paper](https://doi.org/10.1112/S0025579300007555)

The integer checker also evaluated the fixed \(R=4096\) binomial construction at \(K=10^{11},\ n=K^2+\lfloor K/3\rfloor\). Of the 62,113 primes in its interval, 62,099 passed the angular test and had two certified passing shifts. The exact maximum divisor count through \(n\) was 552,960. The checker independently verifies the Selberg quadratic-form identity over rational numbers at cutoffs 11, 23, and 47. [Reproducible calculation](check.py) · [Output](checks.json)

## Application to the consecutive product

Take \(I=(K,K+K^\theta)\), \(\theta=11/20\), \(m=n\), and \(z=K^{(\theta-1/2)/4}\). The error in (14) is \(o(K^\theta/\log K)\). The short-interval prime input in van Doorn and Tang gives a constant \(c_\theta>0\) with \(\#\{p\in I\}\ge c_\theta K^\theta/\log K\). Since \(G(z)\gg_\theta\log K\), choose a fixed \(R\) so that the main term of (14) is at most half this lower bound. Thus \(\gg_\theta K^\theta/\log K\) primes have \(\|n/p\|>1/(2R)\). Their shifts \(h=n\bmod p\) satisfy \(c'K<h<(1-c')K\) for some fixed \(c'>0\) and all sufficiently large \(K\), because \(p=K+o(K)\). All these shifts pass #647 as above. This strengthens the localization (1) for the quadratic size range. The theorem in the larger range \(n\le E(K)\) has a separate hypothesis and a different bound. [Van Doorn and Tang, Theorem 1.1](https://arxiv.org/html/2606.19863v2#S1)
