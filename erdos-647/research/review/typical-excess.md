# Review of the typical Erdős–Selfridge excess

**Verdict. Both the natural-density law and the uniform exceptional-set bound are valid.** For every fixed \(\varepsilon>0\), a set of integers of natural density one satisfies

\[
(\log n)^{\alpha-\varepsilon}\le E(n)\le(\log n)^{\alpha+\varepsilon},
\qquad \alpha=2.988206297808162550\ldots .
\]

For every fixed \(0<\gamma<\alpha\), the second theorem bounds the number passing the first \(H=\lfloor(\log X)^\gamma\rfloor\) inequalities with allowance \(H\) by \(X\exp(-(\log X)^b)\) for some \(b>0\), uniformly in the location of an interval of \(X\) consecutive integers, counting only \(n>H\). For \(\gamma=2\), \(b=1/10\) works. The one numerical correction is that \(I_{4/5}(3)=1.765267519946958\ldots\), or \(I_{4/5}(3)\approx1.76527\). The note's equality with \(1.76527\ldots\) has an incorrect last digit. This has no effect on either inequality for \(b\). [Reviewed TeX note, Theorems 1–2](../density/typical-excess.tex)

## The exponent and the upper tail

Fix \(s>1\). The multiplicative function \(g=\tau^s*\mu\) satisfies \(g(1)=1\) and \(g(p^j)=(j+1)^s-j^s\ge0\) for \(j\ge1\). Writing \(\tau^s=1*g\) and bounding \(\lfloor Y/d\rfloor\le Y/d\) gives

\[
\sum_{m\le Y}\tau(m)^s\le Y\prod_{p\le Y}\left(1+\sum_{j\ge1}g(p^j)p^{-j}\right)
\ll_s Y(\log Y)^{2^s-1}.
\]

The coefficient of \(1/p\) is \(2^s-1\), and the remaining local sum is \(O_s(p^{-2})\), uniformly down to \(p=2\). The last bound follows from Mertens' theorem. For any real \(v>0\), the possible positive integer displacements \(k\) with \(\tau(m)-k>v\) number at most \((\tau(m)-v)_+\le \tau(m)^s/v^{s-1}\). Thus for \(Y=2X\) and \(v=(\log X)^{\alpha+\varepsilon}\), the exceptional proportion on \([X,2X]\) is \(O_s((\log X)^{-(s-1)\varepsilon})\) at the minimizing \(s\).

The numerator of the derivative of \((2^s-1)/(s-1)\) is \(2^s((s-1)\log 2-1)+1\). It increases from \(-1\) to infinity on \(s>1\), since its derivative is \(2^s(s-1)(\log 2)^2>0\). At the unique minimum, \(t_0=2^s\) satisfies \(t_0(1+\log 2-\log t_0)=1\) and \(\alpha=t_0\log2\). Numerically \(t_0=4.311070407001005\ldots\) and \(s=2.108046124335412\ldots\).

## What follows from prior work

Goudout's Theorem 1 gives the lower density bound directly. Put \(L=\log X\), \(u=\log L\), and \(Q(t)=t\log t-t+1\). Choose fixed \(t>\max(1,\gamma/\log2)\) with \(Q(t)<\gamma\). This is possible because \(Q(1)=0\), and \(v\log2-Q(v)>0\) for \(1\le v<t_0\). For \(j=\lceil tu\rceil\), the density \(\delta_j(X)\) of integers with \(\omega(m)=j\) is \(L^{-Q(t)+o(1)}\). Thus \(H\delta_j(X)\to\infty\), and Goudout gives such an \(m\) in almost every \((x,x+H]\) with \(X\le x\le2X\). For integer \(H\), interval counts are constant on each real unit interval \([a,a+1)\). Taking \(x=n-H-1\) gives \(n-H\le m\le n-1\), with at most \(O(H)\) dyadic endpoint losses. Then \(\tau(m)\ge2^j>2H\), so \(E(n)>H\). Choosing \(\max(0,\alpha-\varepsilon)<\gamma<\alpha\) absorbs the floor and the replacement of \(\log X\) by \(\log n\) on \([X,2X]\). Summing dyadic intervals gives natural density one. [Goudout, Theorem 1 and the estimate for \(\delta_j\) immediately preceding it](https://arxiv.org/pdf/1607.08666#page=2)

The density law is consequently a corollary of published short-interval theory and the elementary moment bound. Goudout's stated theorem treats almost all starting points in a dyadic range. The uniform exceptional-set estimate below requires additional information. Mantovanelli's Theorem 1.3 uses exactly the same minimum and constant to bound the hitting time of the subtractive divisor orbit. Erdős defined the excess and discussed its possible pointwise divergence. Neither paper establishes the uniform exceptional-set rate in Theorem 2. I found no earlier statement of that rate in the sources checked. [Mantovanelli, Theorem 1.3](https://arxiv.org/html/2604.25446v3#S1.Thmtheorem3) · [Erdős, p. 72](https://users.renyi.hu/~p_erdos/1979-23.pdf#page=2)

## The independent-prime estimate and its transfer

Fix \(0<\theta<1\) and \(t>1\) as in Theorem 2. For the primes \(H<p\le \exp(L^\theta)\), the mean of one shift count \(W\) is
\(\mu_P=\theta u-\log(\gamma u)+o(1)\). With \(j=tu+O(1)\), the note correctly obtains

\[
q=\Pr_m(W\ge j)=L^{-I_\theta(t)+o(1)},\qquad
I_\theta(t)=t\log(t/\theta)-t+\theta.
\]

In detail, \(\log\mathbb E_m\rho^W=(\rho-1)\mu_P+O_\rho(1/H)\). The upper Chernoff multiplier is \(\rho=t/\theta\). For the lower bound, fix \(\delta>0\) and use \(\rho=(t+\delta)/\theta\). Under this tilt the Bernoulli means are \(\rho/(p+\rho-1)\), the sum has mean \((t+\delta+o(1))u\) and variance \(O(u)\). Chebyshev gives tilted probability \(1-o(1)\) in \([j,(t+2\delta)u]\). Undoing the tilt gives a lower bound for \(\liminf u^{-1}\log q\) of \((\rho-1)\theta-(t+2\delta)\log\rho\). Letting \(\delta\downarrow0\) gives \(-I_\theta(t)\). This argument also covers the strict threshold \(2^W>2H\) in the original proposal when \(t=\gamma/\log2>\theta\), since its integer cutoff is \(tu+O(1)\).

Let \(F\) denote the joint event for a subset of \(r\) shifts and write \(z=\exp(L^\theta)\). The Boolean polynomial truncation and the CRT count give

\[
|\mathbb E_I F-\mathbb E_m F|
\le 2(1+3^T)(r\mu_P)^T/T!+(10rz)^{T+1}/X.
\]

Each compatible monomial selects one class modulo its squarefree product. Its frequency on all \(X\) integers in \(I\) differs from its model probability by at most \(1/X\). Thresholds and shift labels affect neither the coefficient bound nor this discrepancy. The condition \(n>H\) enters only when converting a prime hit into a divisor bound. [Derivation of the comparison](growing-window.md#comparison-with-an-arbitrary-interval)

For the proposed *second-moment* proof, take \(r=1,2\). For each fixed target \(A\), choose \(T=\lceil Cu\rceil\) **after** choosing \(A\). Since \(\mu_P\le2u\), the first error is at most \(4(12e/C)^T\). The second is \(X^{-1+o(1)}\) because \(uL^\theta=o(L)\). Taking \(A>2\gamma\) gives error \(O(L^{-A})\) per event. If \(S\) counts all \(H\) violations and their marginal model probability is \(q\), the first and second moments transfer with errors \(O(HL^{-A})\) and \(O(H^2L^{-A})\), respectively. The difference between the squared means is also \(O(H^2L^{-A})\). Negative association in the model gives
\(\operatorname{Var}_I(S)\le Hq+o(1)\). When \(\gamma>I_\theta(t)\), \(Hq\to\infty\), and Chebyshev proves \(\Pr_I(S=0)=o(1)\).

## The exponential exceptional-set bound

For each \(0<\gamma<\alpha\), use the strict gap \(Q(t)<\gamma\) above to choose \(\theta<1\) sufficiently close to 1 that \(I_\theta(t)<\gamma\). Fix any
\[
0<b<\min(\gamma-I_\theta(t),\,1-\theta).
\]
All parameters stay fixed as \(X\to\infty\). With \(M=\lceil2L^b/q\rceil\) we have \(M=L^{b+I_\theta(t)+o(1)}\le H\) eventually and \(2L^b\le\lambda=Mq<2L^b+q\). Use the first \(M\) labels. A hit has \(2^W\ge2^{\lceil tu\rceil}\ge L^{t\log 2}>2H\), by strictness of \(t\log2>\gamma\).

Take the least even \(R\ge10\lambda\) and \(T=\lceil100(1+\gamma)Ru\rceil\). At each prime at most one tested label can occur. The independent product of these negatively associated vectors is negatively associated, as are the threshold indicators on disjoint columns. Hence the model no-hit probability is at most \(e^{-\lambda}\), and its \((R+1)\)-st binomial moment is at most \(\lambda^{R+1}/(R+1)!\). [Negative association argument](growing-window.md#negative-association-in-the-model)

For all \(1\le r\le R\), the factorial term in the transfer bound is at most \(4(6e/100)^T=O(e^{-T})\). The note's looser \(12e/100<e^{-1}\) works as well. The number of shift sets through order \(R\) has logarithm at most \((R+1)\log(H+1)\le(1/100+o(1))T\). The CRT term has exponent controlled by

\[
(T+1)\log(10Rz)=O(L^{b+\theta}u)=o(L).
\]

Including every shift set, the total comparison error is \(O(e^{-T/2})+X^{-1+o(1)}\). The even Bonferroni upper bound and adjacent odd model lower bound give

\[
\Pr_I(S=0)\le e^{-2L^b}+(e/10)^{R+1}+O(e^{-T/2})+X^{-1+o(1)}
\le e^{-L^b}
\]

eventually. Here \(R\ge20L^b\), \(T/L^b\to\infty\), and \(b<1\). No estimate used the starting point of \(I\). In the numerical example \(3\log2=2.07944\ldots>2\), \(\gamma-I_\theta(3)=0.23473248\ldots\) and \(1-\theta=0.2\), both greater than \(0.1\).

**Scope.** The uniform result bounds the number of unusually *small* excesses. A translated upper-tail law would be false. For fixed \(X\) and exponent \(\beta>0\), take \(m=D^j\), with \(D\) squarefree and \(\omega(D)>\beta\). Then \(\tau(m)=(j+1)^{\omega(D)}\), so for large \(j\), every \(m<n\le m+X\) has \(E(n)\ge\tau(m)-X>(\log n)^\beta\). The density law and the translated lower-tail estimate both allow isolated full solutions to the prize problem.
