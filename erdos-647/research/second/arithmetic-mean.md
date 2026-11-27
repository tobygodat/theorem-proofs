# The mean number of violating shifts on an actual progression

Let \(N(n)=\#\{1\le k<n:\tau(n-k)>k+2\}\). Put \(L=\log X\), \(W=\sqrt L\), \(K=\lfloor L^{3.1}\rfloor\) and \(y=L/(\log L)^4\). There is a modulus \(M\), given below, for which
\[
 \frac1W\sum_{\substack{X<n\le Xe^W\\M\mid n}}\frac M n\,N(n)
       =(\kappa+o(1))L,\qquad
 \kappa=e^{-\gamma}\big[4\log 2-1-(2\log2)\log(2\log2)\big]
       =0.74100159\ldots .
\tag{1}
\]
In particular \(\liminf N(n)/\log n\le\kappa\). The mean over unrestricted integers in a dyadic interval is \((1+o(1))\log X\), by exchanging the order of counting \(m=n-k\) and the integers in its interval of length \((\tau(m)-3)_+\). For that calculation the contribution from the endpoints is \(X^{o(1)}\), since \(\max_{m\le2X}\tau(m)=X^{o(1)}\).

Equation (1) counts genuine divisors at all shifts of the same integer. Its proof uses linearity to calculate the mean. A solution to #647 requires establishing that the distribution puts positive mass at zero, or proving that zero is impossible above 24.

## The progression and distribution in one residue class

Set \(Q_*=\prod_{p\le y}p^{1+\lfloor\log K/\log p\rfloor}\). Its logarithm is \((4+o(1))y\), since \(K^{1/4}=o(y)\) and primes between \(K^{1/4}\) and \(y\) occur to exponent four. Apply the Landau–Page theorem with upper modulus \(Q_*\). If the possible exceptional primitive conductor divides \(Q_*\), omit its largest prime \(p_0\) from the product, including all its powers. Otherwise omit nothing. Denote the resulting set of primes by \(\mathcal P\), the resulting product by \(M\), and \(\phi(M)/M\) by \(v\). In the omission case \(p_0\to\infty\). Thus \(v\sim e^{-\gamma}/\log y\). For all relevant moduli \(q=M/g\), \(g\le K\), one has \(\log q\sim\log Q_*\), and real characters modulo \(q\) have no real zero closer than \(c/\log q\) to 1. [Ford–Maynard–Tao, Lemma 2.1 and Corollary 1](https://www.ford126.web.illinois.edu/wwwpapers/primegaps_chains.pdf#page=4)

Write \(g_k=\prod_{p\in\mathcal P}p^{v_p(k)}\). For \(k\le K\), \(g_k\mid M\) and \(q_k=M/g_k\) contains every prime in \(\mathcal P\). For \(M\mid n\), put \(u=(n-k)/g_k\). Then \(u\equiv -k/g_k\bmod q_k\) is a reduced class, and \(\tau(n-k)=\tau(g_k)\tau(u)\) exactly.

For any fixed \(A>0\), any \(x\) in \([X/(3K),2Xe^W]\), any \(x\le h\le2x\), \(q=q_k\), reduced \(a\bmod q\), and any \(F:\mathbb N\to[0,1]\), one has
\[
 \sum_{\substack{x<u\le h\\u\equiv a\bmod q}}F(\tau(u))
 =\frac1{\phi(q)}\sum_{\substack{x<u\le h\\(u,M)=1}}F(\tau(u))
       +O_A\!\left(\frac{x}{q L^A}\right).
\tag{2}
\]
The uniformity in \(F\) permits the divisor threshold to depend on the shift.

To prove (2), take \(Z=\exp(L/(C\log L))\) for a sufficiently large fixed \(C=C(A)\). The number of \(u\) in the progression whose prime factors are all at most \(Z\) is \(O_A(x/(qL^{A+2}))\). Indeed, apply Shiu's theorem with the Rankin weight \(u^\eta\), \(\eta=1/\log Z\), supported on those integers. The weight can be set to zero at prime powers exceeding \(2x\), with multiplicative extension, to give uniform Shiu constants. Its prime values are at most \(e\), and for each \(\epsilon>0\) its values are \(O_\epsilon(u^\epsilon)\) uniformly, because \(\eta\to0\) and the prime powers in the finitely bounded initial range have bounded size. Further,
\[
 x^{-\eta}=L^{-C+o(1)},\qquad
 \sum_{p\le Z}\frac{p^\eta}{p}=\log\log Z+O(1).
\]
The second estimate follows from \(p^\eta-1\ll\eta\log p\) for \(p\le Z\). The factor \(q/\phi(q)\ll\log y\) fits in the indicated saving. The same argument with modulus 1 bounds the smooth integers in the right side of (2). The total number of \(u\le2x\) divisible by \(p^2\) for some \(p>Z\) is \(O(x/Z)\), negligible even after multiplication by \(q\). [Shiu, Theorem 1](https://doi.org/10.1515/crll.1980.313.161)

Every remaining \(u\) has a unique factorization \(u=bp\) with \(p>Z\) prime and \(p>P^+(b)\), where \(P^+(1)=1\). For each fixed \(b\) the weight equals \(F(2\tau(b))\), the allowed primes form an interval, and their residue must be \(ab^{-1}\bmod q\). In the unrestricted coprime sum they range over the same interval. The quantitative Linnik theorem gives prime equidistribution at each endpoint \(t\ge Z\) with an error \(O_D(t/(\phi(q)L^D))\) for every fixed \(D\), since \(\log Z/\log q\gg_C(\log L)^3\) and \(\log q\asymp y\). More explicitly, its relative errors for the von Mangoldt sum are \(O(\exp(-c\log t/\log q)+(\log q)^2/q)\). Partial summation on \([\sqrt t,t]\), the trivial bound on \([1,\sqrt t]\), and removal of prime powers give the stated estimate for counts of primes. The same calculation for unrestricted primes follows from the prime number theorem with its classical error. On summing the endpoint errors over \(b\le2x/Z\) one loses at most \(\sum_{b\le2x}1/b\ll L\). This proves (2). [Gallagher](https://doi.org/10.1007/BF01403187) · [Quantitative Linnik theorem, Theorem 2(i)](https://terrytao.wordpress.com/2015/02/22/254a-notes-7-linniks-theorem-on-primes-in-arithmetic-progressions/)

## Pooling the shifts

For \(k\le K\), set \(F_k(t)=\mathbf1_{\tau(g_k)t>k+2}\). In the harmonic average the substitution above gives \(M/n=(q_k/u)(1+O(K/X))\). The interval for \(u\) lies inside
\[
 U_+=(X/(2K),Xe^W]
\]
and contains \(U_-=(X,Xe^W/(2K)]\) for large \(X\). The common inner and outer intervals both have logarithmic length \(W+O(\log K)\). Using dyadic intervals and partial summation in (2), the contributions for \(k\le K\) are sandwiched, up to \(o(1)\) in the normalized mean, between
\[
 \frac1{vW}\sum_{\substack{u\in U_\pm\\(u,M)=1}}
       \frac{f_{\mathcal P}(\tau(u))}{u},\qquad
 f_{\mathcal P}(t)=\#\{1\le k\le K:t\tau(g_k)>k+2\}.
\tag{3}
\]
Indeed the error in one weighted dyadic interval per shift is \(O_A(L^{-A})\). There are \(O(W+\log K)\) intervals and \(K\le L^{3.1}\) shifts. The relative substitution error is negligible even if each indicator is bounded by 1.

For \(U=U_-\) or \(U_+\), the total mass of (3) when \(f_{\mathcal P}(t)\) is replaced by \(t\) is
\[
 \frac1{vW}\sum_{\substack{u\in U\\(u,M)=1}}\frac{\tau(u)}u
       =(1+o(1))vL .
\tag{4}
\]
For verification, write \(\tau(u)=\sum_{ab=u}1\) and require \(a,b\) both coprime to \(M\). Möbius inversion gives \(\#\{a\le T:(a,M)=1\}=vT+O(2^{\pi(y)})\). At \(T=\sqrt x\) the coprime harmonic sum is \(v(\log T+\gamma+\sum_{p\mid M}\log p/(p-1))+O(X^{-1/2+o(1)})\), using \(\operatorname{rad}(M)=X^{o(1)}<T\). The hyperbola formula therefore gives the main term
\[
 x v^2\left(\log x+2\gamma-1+2\sum_{p\mid M}\frac{\log p}{p-1}\right)
\]
with error \(X^{1/2+o(1)}\), uniformly over the stated scales. Partial summation proves (4).

Under the probability measure proportional to \(\tau(u)/u\) on these coprime integers, \(\log \tau(u)/\log y\) converges in probability to \(b=2\log 2\). For each fixed \(\eta_0>0\) the exceptional probability is \(O_{\eta_0}(L^{-c_{\eta_0}})\). Indeed, for fixed \(s>0\), Shiu applied on dyadic intervals to \(\tau^s\mathbf1_{(\cdot,M)=1}\) bounds the normalized mass of \(\tau(u)^s\) by \(O_s((L/\log y)^{2^s-1})\). Under the tilted measure use exponents \(s=1+t\) and \(1-t\) with fixed small \(t>0\). The linear term of \(2^{1+t}-2\) is \(bt\), and \(\log y/\log L\to1\). Markov's inequality gives the stated power savings.

## Counting the relevant shifts at one divisor value

Let \(f_y(T)\) denote \(f_{\mathcal P}(T)\) with every prime \(\le y\) included. For \(T=y^w\), uniformly on any compact subinterval of \(1<w<2\) containing \(b\),
\[
 \frac{f_y(T)}{T\log y}=2w-1-w\log w+o(1).
\tag{5}
\]
Here is a short reduction to \(A(t)=\#\{j:j/\tau(j)\le t\}\sim t\log t\). This last asymptotic follows by the Dirichlet series \(\sum_j(\tau(j)/j)^s=\zeta(s)^{2^s}G(s)\), \(G(1)=1\), and the integrated Wiener–Ikehara argument in the constructive report. [Proof of the asymptotic, Step 1a](../dialectic/construction.md)

First use the non-strict cutoff \(k\le T\tau(g_k)\) and omit the additive 2. Every contributing \(k\) is at most \(T y^{o(1)}<\min(K,y^2)\) by the elementary divisor bound. Thus there is at most one prime \(p>y\) in \(k\), with exponent one. Removing that prime's factor 2 from \(\tau(k)\) gives the exact correction
\[
 A(T)+\sum_{y<p\le2T}\big[A(T/p)-A(2T/p)\big].
\]
For a term \(k=pj\) counted in this identity one has \(p\nmid j\) and \(j\) has no prime \(>y\). This also follows for all terms introduced by either \(A\) in the correction, since \(j\le (2T/p)y^{o(1)}<y\). For \(p\le T y^{-\epsilon}\), the asymptotic for \(A\) holds uniformly and the bracket is \(-(1+o(1))(T/p)\log(T/p)\). For \(Ty^{-\epsilon}<p\le2T\), the total absolute contribution is \(O(\epsilon T\log y+T)\), by \(A(t)\ll t\log(2t)\) for \(t\ge1\) and the bounded sum of \(1/p\) on this range. Mertens' formula and then \(\epsilon\downarrow0\) give the normalized correction \(-\int_1^w(w-z)\,dz/z\). To restore the strict threshold and \(+2\), sandwich using \(T/(1+\epsilon)\) and \(T\), apart from \(O_\epsilon(1)\) small \(k\). This proves (5).

Omitting \(p_0\), if necessary, changes \(f_y(T)\) by at most \(\sum_{j\ge1}A((j+1)T/p_0^j)\ll T\log(2T)/p_0\) for \(T\) in this central range. Indeed any changed \(k\) is divisible by \(p_0^j\) exactly and satisfies \(k\le T\tau(k)\). For every \(T\ge1\), including the tails, \(f_{\mathcal P}(T)/T\le\sum_{k\le K}\tau(k)/k\ll(\log K)^2\).

Use the power saving in tilted probability to discard \(T=\tau(u)\) outside a fixed neighborhood of \(w=b\) in (3). Its contribution is \(o(L)\) even with this last bound. By (4), (5), and continuity, and then shrinking the neighborhood, either common interval in (3) contributes
\[
 (vL)\log y\, [2b-1-b\log b+o(1)]=(\kappa+o(1))L.
\]
Finally, the previous progression tail bound with \(s=2\) makes the normalized mean number of failures for \(k>K\) at most \(O(L^3(\log K)^3/K)=o(1)\), by applying it on each dyadic interval of \(n\). This proves (1). The full mass of the progression is \(W^{-1}\sum M/n=1+o(1)\) and \(\log n=(1+o(1))L\), giving the liminf assertion. [Progression tail bound, equation (1)](../dialectic/tail.md)

## Violations that require a particular large prime

Fix \(1/2<\theta<1\). Count a shift in \(N_\theta(n)\) if \(m=n-k\) has a prime \(p>n^\theta\) and
\[
 \tau(m/p)\le k+2<\tau(m).
\]
Any divisor \(d\mid m\) that certifies this violation through \(\tau(d)>k+2\) must contain \(p\). In the same harmonic average as (1),
\[
 \frac1W\sum_{\substack{X<n\le Xe^W\\M\mid n}}\frac Mn\,N_\theta(n)
    =\big(\kappa[-\log\theta-(1-\theta)]+o(1)\big)L .
\tag{6}
\]
Letting \(\theta\downarrow1/2\) shows a lower asymptotic mean of at least \(0.14312236\ldots\,L\) for violations whose every divisor \(d\) with \(\tau(d)>k+2\) contains a prime larger than \(\sqrt n\). Each of these same violations also has a certificate by divisor pairing using the complementary factor \(b=m/p<n^{1-\theta}\). Indeed \(b^2<m\) and \(2\tau(b)=\tau(m)>k+2\). Once \(b\mid m\) and \(b^2<m\) are known, the pairing lower bound \(2\tau(b)\) needs no primality test.

For \(k\le K\) such a prime occurs to exponent one and belongs to \(u\). Its removal divides the divisor count by exactly two. The function in (3) consequently becomes \(f_{\mathcal P}(T)-f_{\mathcal P}(T/2)\), together with the large-prime restriction on \(u\). Equation (2) still applies with any additional fixed lower bound on \(P^+(u)\) above \(Z\), since this only changes a prime interval's lower endpoint. Squeeze \(n^\theta\) between \(X^\theta\) and \((Xe^W)^\theta\) when using the two common intervals. Both bounds have logarithm \((\theta+o(1))L\).

Under the \(\tau(u)/u\) tilted measure in (4), the mass fraction with \(P^+(u)>X^{\theta+o(1)}\) tends to
\[
 2\int_0^{1-\theta}\frac{t}{1-t}\,dt=2[-\log\theta-(1-\theta)].
\tag{7}
\]
To see this, put \(B=X^{\theta+o(1)}\) and \(D_M(z)=\sum_{b\le z,(b,M)=1}\tau(b)\). Uniformly for \(x\) in the pooled ranges \(B^2>x\), and the coprime tilted counting function with a prime \(>B\) is exactly
\[
 2\sum_{\substack{b\le x/B\\(b,M)=1}}\tau(b)
          [\pi(x/b)-\pi(B)] .
\]
The subtracted term is \(O(xv^2)\) by the hyperbola estimate for \(D_M(x/B)\). Replace \(\pi(x/b)\) by \(x/(b\log(x/b))\) with uniform relative error \(O_\theta(1/L)\). For fixed small \(\epsilon>0\), the part \(b\le x^\epsilon\) is \(O_\theta(xv^2\epsilon^2 L)\). Indeed the coprime harmonic divisor sum there is at most the square of the coprime harmonic sum up to \(x^\epsilon\), which is \(O(v^2(\epsilon L+\log y)^2)\). On \(x^\epsilon<b\le x/B\), the hyperbola estimate gives \(D_M(z)=(1+o(1))zv^2\log z\) uniformly. Partial summation, followed by \(\epsilon\downarrow0\), gives (7) first for the counting function divided by \(xv^2L\), then for the harmonic average by partial summation.

The tilted concentration already proved also controls the restricted sum, by positivity. Equation (5) gives half the previous leading factor for \(f_{\mathcal P}(T)-f_{\mathcal P}(T/2)\). Combining it with (7) proves (6), with the same negligible late-shift error as before.
