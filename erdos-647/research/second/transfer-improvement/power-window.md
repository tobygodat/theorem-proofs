# A power cutoff at the first two shifts and a growing window of genuine divisor bounds

Let \(V=\log X,\ L=V^{49/100},\ D=\lfloor e^L\rfloor\). For arbitrarily large \(X\) there are \(X^{1-o(1)}\) integers \(X<n\le2X\) on the shift-120 branch with all of the following properties simultaneously.

* \(n-1\) is prime. The odd integer \(v=(n-2)/2\) is squarefree, has at most three prime factors, and has least prime factor greater than \(X^{11/50}\). In particular the complete divisor test \(2B_{\lfloor X^{11/50}\rfloor}(n-k)\le k+2\) holds at both \(k=1,2\).
* The full inequality \(4\tau(n-k)\le k+2\) holds for every integer in the interval starting at \(\lceil V^{47/100}\rceil\) and containing \(\lfloor V^{1/50}\rfloor\) consecutive shifts. It also holds for every \(e^{L^{1+\eta}}+1<k<n\), for a sufficiently small fixed \(\eta>0\).
* At all shifts \(1\le k<n\), \(c_k\tau((n-k)_{\le D})\le k+2\), with \(c_k=2\) at the fourteen compulsory shifts and \(c_k=4\) at the others.

Here \(B_z(m)=\#\{d\le z:d\mid m\}\), and \(m_{\le D}\) uses every prime-power contribution from primes at most \(D\). The first and the third conclusions, as well as the far-shift conclusion, hold with any fixed \(0<\delta<1/2\) in place of \(49/100\). If only roughness is required, \(11/50\) can be replaced by any fixed \(\zeta<1/4\). The three-factor claim below uses \(\zeta=11/50\).

## Sifting the second shift

Use the normalized prime count \(\mathcal P_X\), base class \(Q_0\), events \(E,F\) and probability \(P_*=\Pr_*(EF)\) of the [averaged transfer](prime-transfer.md). Write \(\mathcal B\) for the critical event \(EF\) on the base progression with \(n-1\) prime. For all \(k\le H=\lfloor L^b\rfloor\), \(n-k=g_k v_k\), where \(g_k\) is fixed, \(\tau(g_k)\le\tau(A(k))\), and \(v_k\) has no prime factor at most \(D\). This splitting is exact on \(\mathcal B\), because avoidance at an early shift is detected modulo \(p\), and the valuations at base primes are fixed. In particular \(g_2=2\) and \(v_2=v\). We take \(b=24/25\) when proving the window assertion.

For squarefree \(d\) supported on primes \(>D\), the event \(d\mid v\) prescribes the reduced class \(n-1=1\bmod d\). Hence the main term in the count on \(\mathcal B\) is \(P_*g(d)\), with \(g(p)=1/(p-1)\). Up to level \(X^\theta\), every fixed \(\theta<1/2\), the sum of the absolute errors, including fixed divisor-function weights, is \(o(e^{-4\Gamma})\), by the last Bonferroni estimate of the averaged transfer. With \(z=X^a\),
\[
 W(z)=\prod_{D<p\le z}(1-g(p))=(1+o(1))\frac{\log D}{\log z}\asymp L/V .
\]
The dimension-one sieve hypothesis holds uniformly, including after omitting any set of primes from the sifting product. This follows from Mertens' product estimate on every subinterval above \(D\), with initial error \(1+o(1)\). For every \(a<1/4\) choose \(2a<\theta<1/2\). The linear lower sieve gives a positive constant times \(P_*W(z)\) for \(P^-(v)>z\). We use the upper and lower sieve with bounded weights supported up to the stated level. [Jurkat–Richert linear sieve, Wu, Lemma 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/72EAECCAFD5999EB571250462322EF91/S144678871800023Xa.pdf/on_values_taken_by_the_largest_prime_factor_of_shifted_primes.pdf#page=6)

For the sharper bound on the number of prime factors, set
\[
 a=11/50,\qquad b'=53/200,\qquad \theta=49/100,\qquad y'=X^{b'} .
\]
On squarefree \(v\) with \(P^-(v)>z\), use the weight
\[
 R(v)=1-\frac{1}{4-1/b'}\sum_{z<p<y',\ p\mid v}
              \left(1-\frac{\log p}{\log y'}\right).
\]
When \(\Omega(v)\ge4\), adding the nonpositive terms at \(p\ge y'\) shows that the prime sum is at least \(4-\log v/\log y'\ge4-1/b'\), since \(v<X\). Thus \(R(v)\le\mathbf1_{\Omega(v)\le3}\) on squarefree sifted values. All sifted integers with a square divisor \(p^2\), \(p>z\), have absolute count \(O(X/z+\sqrt X)\). Since \(R(v)\le1\), this also bounds any overcount from them. Its normalized contribution is \(o(P_*W(z))\).

In the first term of \(R\) apply the lower sieve at level \(X^\theta\). For each \(z<p<y'\) in the second term apply the upper sieve at level \(X^\theta/p\) to the sequence with \(p\mid v\). The other sifting primes are all at most \(z\). At a fixed combined modulus the prime \(p\) is uniquely identifiable, so the averaged transfer bounds the total error. Partial summation over \(p\) gives a lower bound \((C+o(1))P_*W(z)\), with
\[
 C=f(\theta/a)-\frac1{4-1/b'}\int_a^{b'}
                 (1-t/b')F((\theta-t)/a)\frac{dt}{t}.
\]
Here \(2<\theta/a<4\) and \(1<(\theta-b')/a\le(\theta-a)/a<3\). In these ranges \(f(s)=2e^\gamma\log(s-1)/s\) and \(F(s)=2e^\gamma/s\). Direct integration yields
\[
 \frac{C}{2e^\gamma}=
 \frac a\theta\log(\theta/a-1)
 -\frac a{4-1/b'}\left(
    \frac{\log(b'/a)}\theta+
    (\theta^{-1}-(b')^{-1})\log\frac{\theta-a}{\theta-b'}\right)
 \in(0.02987,0.02989).
\]
The total cost of imposing the all-shift smooth test and the far-shift test inside \(\mathcal B\) is \(O(P_* V^{-2})+o(e^{-2\Gamma})=o(P_*W(z))\), by choosing \(K=L^{a_0}\) with sufficiently large fixed \(a_0\) in the transfer. The interval contains \(\asymp X/\log X\) primes before the base normalization and \(\phi(Q_0)=X^{o(1)}\), \(P_*=X^{-o(1)}\).

## A moment estimate in a second residue on the same sifted sequence

For \(0<s\le1\) let \(c_s=\tau^s*\mu\) under Dirichlet convolution. This is multiplicative with \(0\le c_s(p^i)=(i+1)^s-i^s\le1\) for \(i\ge1\). Give each divisor \(d\mid m\) probability \(c_s(d)/\tau(m)^s\). At \(p^e\parallel m\) the expected exponent is
\[
 e-\sum_{i=1}^e (i/(e+1))^s\le e s/(1+s).
\]
Indeed the \(i\)-th order statistic of \(e\) independent uniform variables on \([0,1]\) has expectation \(i/(e+1)\). Jensen's inequality and summing over all order statistics give a lower bound \(e/(1+s)\) for the displayed sum. Consequently the expected \(\log d\) is at most \(s\log m/(1+s)\). For \(s=1/3\) and \(m\le2X\), Markov's inequality therefore gives, uniformly,
\[
 \tau(m)^{1/3}\ll\sum_{d\mid m,\ d\le X^{0.26}}c_{1/3}(d). \tag{1}
\]
The implied constant is absolute, since \(0.26>1/4\).

Fix a shift \(3\le k\le H\), and write \(s=1/3\). On \(\mathcal B\), all divisors \(d\) of \(v_k\) in (1) have \(P^-(d)>D\). The added divisibility condition is \(n=k\bmod d\). This gives a reduced class for \(n-1\), since \(k-1<D\). To bound the simultaneous event \(P^-(v)>z\), apply an upper sieve with level \(X^{0.225}\) in the residue \(n=2\bmod p\). Any sifting prime dividing \(d\) can be dropped because \(0<k-2<D\) prevents it from dividing \(v\). The resulting product differs from \(W(z)\) by a factor at most
\[
 \prod_{D<p\mid d}(1-g(p))^{-1}=1+o(1)
\]
uniformly, since \(\omega(d)\ll V/L\). The upper sieve has fixed parameter \(0.225/0.22>1\) and a bounded main-term factor. Its combined modulus \(dq\) is bounded by \(X^{0.485}\), with \((d,q)=1\). The number of choices of \((d,q)\) at fixed modulus is bounded by its divisor count. The absolute errors in the upper sieve and in the external \(d\)-sum are therefore controlled jointly by the averaged transfer. Finally,
\[
 \sum_{d\le X^{0.26},\ P^-(d)>D}\frac{c_s(d)}{\phi(d)}
 \ \ll_s\ (V/L)^{2^s-1}.
\]
This follows by enlarging to the positive Euler product up to \(X\), whose factor at \(p>D\) is \(1+(2^s-1)/p+O_s(p^{-2})\). We obtain uniformly
\[
 \mathcal P_X[\mathbf1_{EF}\mathbf1_{P^-(v)>z}\tau(v_k)^s]
 \ll P_*W(z)(V/L)^{2^s-1}+o(e^{-4\Gamma}). \tag{2}
\]

For \(k\) in the claimed window, \(k\le H\) for large \(X\), since \((49/100)(24/25)=0.4704>0.47\). Also \(\tau(g_k)=V^{o(1)}\). By (2), a single violation of \(4\tau(n-k)\le k+2\) costs at most
\[
 P_*W(z) V^{-0.47/3+0.51(2^{1/3}-1)+o(1)}+o(e^{-3\Gamma}).
\]
Since \(0.47/3-0.51(2^{1/3}-1)>0.0241\), summing over \(\lfloor V^{0.02}\rfloor\) consecutive labels gives \(o(P_*W(z))\). Subtracting this from the positive weighted lower bound proves all assertions on the same endpoints.

More generally, a window starting near \(V^u\), of length \(V^\nu\), works if \(u<b\delta\) and \(\nu<su-(1-\delta)(2^s-1)\), when \(s/(1+s)<1/2-\zeta\). Take a divisor cutoff just above \(s/(1+s)\) and an upper-sieve level just above \(\zeta\). Their exponents must sum to less than \(1/2\). The proof permits any fixed positive multiplier of \(\tau(n-k)\) in the window.

For an actual #647 endpoint on this branch, shift 2 requires \(v\) itself to be prime. Also, the all-shift cutoff \(D\) is subpolynomial away from the separately controlled shifts. Neither conclusion about a full witness follows from these lower bounds. [Exact complete-divisor criterion](../full-divisor-period.md)
