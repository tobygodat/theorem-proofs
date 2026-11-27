# CRT representatives below the quadratic logarithmic height

Write \(L=\log D,\ X=e^{uL}\) and let \(D\) tend to infinity. The height \(X=\exp(L^{2-\delta})\) has \(u=L^{1-\delta}\). We give three obstructions to transferring arbitrary local tests from independent prime residues to positive search locations \(n\le2X\). The second uses two consecutive shifts and detects a failure of the joint distribution even when both single-shift tests are individually transferable. The third persists after prescribing the small-prime progression. The [ordered-intersection theorem](ordered.md) proves a positive signed-average result for different weights, including an asymptotic inside the square interval \([D^2,(D+1)^2)\) for moduli exceeding every power of \(D\).

The prime model chooses one uniform residue independently at each prime. A fixed base progression with coprime modulus does not affect these choices. All tests below use only divisibility by primes, so are also tests on the capped prime-power valuations in the [stopped comparison](../stopped-transfer.md). We use \(\mathbb P_*\) for the model. Arithmetic probabilities use uniform trial integers in \((X,2X]\), restricted to the base progression when indicated.

## One extra shift gives a quantitative cutoff

Assume \(u\to\infty\) and \(u=O(L)\). Put \(\theta=1-1/\log u\). For a shift \(a\), let \(P_a\) be the product of the primes \(D^\theta<p\le D\) which select \(a\). Then
\[
    \log\mathbb P_*(P_a>2X)
    =-u\big(\log u+\log\log u+O(1)\big).                                 \tag{1}
\]
No \(a<n\le2X\) can satisfy this test, since \(P_a\mid n-a\). In particular this obstruction persists if the location of the interval or the individual trial point can be chosen anywhere in that positive range.

To see (1), Mertens' estimate gives \(\mu=\sum_{D^\theta<p\le D}p^{-1}=-\log\theta+O(1/L)\sim1/\log u\). Set \(\xi=\log u+\log\log u\). Independence and \(p\le D\) give
\[
       \log\mathbb E_*\exp(\xi\log P_a/L)\le (e^\xi-1)\mu=O(u).
\]
The exponential Markov bound gives the claimed upper estimate. For the lower estimate take \(h=\lfloor\log(2X)/(\theta L)\rfloor+1=u+O(u/\log u+1)\). Exactly \(h\) marked primes suffice. Their probability is at least \(\prod_p(1-1/p)\,e_h((1/p)_p)\), with \(p\) restricted to the band and \(e_h\) the elementary symmetric function. Draw \(h\) times with replacement with weights \(1/(p\mu)\). The probability of a collision is at most \(h^2/(D^\theta\mu)=o(1)\). Thus \(e_h\ge(1-o(1))\mu^h/h!\). Taking logarithms and using Stirling proves (1).

For the unconditioned law of a single shift, the scale in (1) is classical. Tenenbaum bounds its total variation for integers up to \(x\) by \(O_\varepsilon(\rho(v)2^{(1+\varepsilon)v}+x^{-1+\varepsilon})\), where \(v=\log x/\log D\) and \(\rho\) is the Dickman function. Encoding the valuation vector by the logarithm of the smooth part is injective. By subtraction at \(2X-a\) and \(X-a\), this bound also applies to the dyadic interval up to an absolute factor, using the sum of the endpoint bounds, for \(0<a\le X/2\). Since \(\log\rho(v)=-v(\log v+\log\log v+O(1))\), (1) attains the resulting logarithmic total-variation scale with a single high-prime band. Its relevance here is that its missing mass persists on the rare successful prefix \(F\). [Tenenbaum, *Crible d’Ératosthène et modèle de Kubilius*, Theorem 1, equation (1.5)](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf), [Gorodetsky, *A Kubilius model for sieve-theoretic sequences*](https://arxiv.org/abs/2608.14190)

In the stopped proof let \(K=\lfloor L^4\rfloor\), \(a=K+1\), \(G=\mathbf1_{P_a>2X}\), and let \(F\) be its successful prefix. In this band each prime exceeds \(K+1\). Conditional on whether that prime selects \(a\), changing a miss at \(a\) to a hit removes all its factors from every prefix shift. The probability of \(F\) conditional on the auxiliary Bernoulli vector is therefore increasing in that vector. One can couple at each prime and then average over all other rows and digits. Positive association for the independent Bernoulli vector gives
\[
 \mathbb P_*(F\,G)\ge\mathbb P_*(F)\mathbb P_*(G).
\]
Using the stopped note's \(\mathbb P_*(F)\ge e^{-C_1L}\), the difference from the actual probability zero is at least \(e^{-C_1L-o(L)}\) whenever \(u=o(L/\log L)\). Thus an absolute \(O(e^{-AL})\) comparison for arbitrary one-shift \(G\) cannot hold for every fixed \(A>C_1\) at such a height, even after exact summation over CRT representatives. This applies to the original conditioned experiment whenever it has trial integers. For example, with its specified \(\log Q=O(L^{1.9})\), every fixed \(0<\delta<0.1\) works. The unconditioned one-shift obstruction applies at every fixed \(0<\delta<1\). The boundary \(u\asymp L/\log L\) gives a loss of exponential order in \(L\) for this particular test. At the original height \(u=C_0L\) its mass is below \(e^{-AL}\) for every fixed \(A\). The sign of the obstruction is favorable for an upper bound on an arithmetic exceptional event. Equation (1) rules out the stronger two-sided comparison.

At the witness height \(X=D^2\) the single-shift discrepancy can already have positive limiting size without conditioning. Take three distinct primes from \((D^{0.9},D]\). Their product exceeds \(2D^2\) for large \(D\), while the independent probability of at least three tends to the Poisson probability with mean \(-\log(0.9)\). The Poisson limit follows from the generating function of the independent indicators since \(\sum1/p\to-\log(0.9)\) and \(\sum1/p^2\to0\). This again concerns a specific prime pattern.

## Two individually transferable shifts with no joint representative

Fix \(0<\delta<1\), \(u=L^{1-\delta}\), \(Y=X/L^{10}\), \(s=\lceil\log Y/L\rceil\), and \(z=Y^{1/s}\). Thus \(s\sim u,\ \log z\sim L,\ z\le D\). Take the single prime interval
\[
        {\cal B}=(z(1-\eta),z],\qquad \eta=(100sL^{10})^{-1}.
\]
The prime number theorem with its classical \(O(y e^{-c\sqrt{\log y}})\) remainder gives \(\lambda=\sum_{p\in{\cal B}}1/p\asymp\eta/L\), since \(\eta\gg L^{-12}\). Let \({\cal D}\) consist of all products of \(s\) distinct primes from this interval, and put \(W=\sum_{d\in{\cal D}}1/d\). The repeated-draw estimate gives
\[
 W=(1-o(1))\frac{\lambda^s}{s!}=\exp(-O(u\log L))=e^{-o(L)}.             \tag{2}
\]
Indeed the collision probability is \(O(s^2/(z(1-\eta)\lambda))=o(1)\). Every \(d\in{\cal D}\) is odd and satisfies
\[
         Y(1-1/(100L^{10}))\le d\le Y .
\]

For \(k=1,2\) define \(A_k=\{\text{some } d\in{\cal D}\text{ divides }n-k\}\). In the model these are monotone threshold events for the number of primes selecting their respective shifts. We have
\[
\begin{aligned}
  \mathbb P_a(A_k)&=(1+O(L^{-10}))W, &
  \mathbb P_*(A_k)&=(1+O(\lambda))W,\\
  \mathbb P_a(A_1A_2)&=0, &
  \mathbb P_*(A_1A_2)&=(1+o(1))W^2=e^{-o(L)} .                          \tag{3}
\end{aligned}
\]
Moreover the zero holds for **every** \(2<n\le2X\).

For that assertion suppose \(d\mid n-1,\ e\mid n-2\) and put \(v=(n-1)/d,\ w=(n-2)/e\). Their difference satisfies
\[
       |v-w|\le (n-1)|d-e|/(de)+1/e<1 .
\]
The displayed product interval and \(n\le2X\) bound the first term by \(2/(100(1-o(1)))\). Thus \(v=w\), giving \(v(d-e)=1\), impossible for odd \(d,e\). More quantitatively, in any compatible pair the least positive simultaneous solution with \(n>2\) obeys
\[
                    (n-1)|d-e|\ge d(e-1).                               \tag{4}
\]
Indeed \((d-e)v+e(v-w)=1\) and \(v-w\ne0\). Equivalently the CRT representative is \(n=1+d(d^{-1}\bmod e)\) in the first period. The complementary equation forces its inverse residue away from the short initial interval.

For a single label the smallest possible product of \(s+1\) bin primes exceeds \(2X\). Thus the divisibility classes of the different \(d\)'s are disjoint at positive \(n-k\le2X\), and each individual class costs at most one unit of rounding. Since \(\#{\cal D}\le YW\), this gives the first formula in (3), with harmless \(O(1/X)\) relative normalization if \(X\) is nonintegral. In the model the union bound gives the same upper main term. Requiring exactly the \(s\) specified hits costs a factor at least \(1-O(\lambda)\). For the joint assertion sum over the compatible ordered pairs \((d,e)=1\). Their weight is \((1-o(1))W^2\) by the same collision bound on \(2s\) draws. Requiring all remaining primes to miss both shifts costs a factor at least \(\prod_{p\in{\cal B}}(1-2/p)=1-O(\lambda)\) and makes the specifications disjoint. The union bound in the opposite direction proves (3).

In particular, even for these separable, nonnegative, unweighted prime-window tests, the signed errors from compatible CRT pairs all have the same sign. Constraining each individual specified product to \(d\le X/L^{10}\) leaves a joint error larger than \(e^{-AL}\) for every fixed \(A>0\). In the stopped prefix the events imply failures at the two respective early labels. Other prime ranges contribute to those failures, so (3) does not determine the signed error for the full pair of failure indicators.

## Ordered consecutive shifts and concentration of the locations

For the same narrow bin and \(K\le L^4\), there is at most one hit pair \((k,d)\) among **all** \(1\le k\le K,\ d\in{\cal D}\) for every \(X<n\le2X\). Indeed for any two pairs the cofactor comparison gives \(|v-w|\le 2X|d-e|/(de)+K/e<1\). Their common value is \(v\ge(X-K)/Y>K\), and \(v(d-e)=k'-k\). Hence \(k=k'\) and \(d=e\). In particular all the model joint probabilities \((1+o(1))W^2\) for distinct shifts disappear arithmetically, with the same sign, even when summed over the ordered pairs. To extend this across **all** \(K<n\le2X\), take the heaviest residue class of products \(d\bmod(K+1)\). Its harmonic mass is at least \(W/(K+1)=e^{-o(L)}\), and \(K+1\mid k'-k\) again forces equality regardless of the common cofactor. For \(k\le 2s-2\) each such hit itself forces a violation of the complete small-divisor test. Indeed \(1\) and the \(s\) different primes are counted in \(B_D(n-k)\), and even the possible square correction leaves \(C_D(n-k)\ge 2s+1>k+2\).

There is also a separation in **absolute probability tending to one**, with individually matching marginal counts. Keep \(Y,s,z\) and narrow the bin to \(\eta=(100sL^{20})^{-1}\). Now use the consecutive shifts
\[
                    1\le k\le J=\lceil\exp(25u\log L)\rceil=D^{o(1)}.
\]
Let \(A_k\) again mean that \(s\) distinct primes of the bin divide \(n-k\). Then
\[
 \begin{gathered}
 \mathbb P_*(A_k)=(1+o(1))W,\qquad
 \mathbb P_a(A_k)=(1+O(L^{-10}))W,\\
 \mathbb P_*\big(\exists\,k\le J:A_k\big)\longrightarrow1,\qquad
 \mathbb P_a\big(\exists\,k\le J:A_k\big)\ll L^{-10}.                    \tag{5}
 \end{gathered}
\]
Here \(W\) uses the narrower bin. The preceding marginal proof is uniform since \(J\ll X\). The classical prime number theorem and the collision estimate now give
\[
       -\log W=s(21\log L+2\log s+O(1))
              =(23-2\delta+o(1))u\log L .
\]
Consequently \(J\,\mathbb P_*(A_k)\to\infty\). The indicators have pairwise nonpositive covariance. Conditional on the vector recording which primes select one fixed shift, the probability of passing the hit threshold at a different shift decreases as more primes select the first. This uses \(J<\min{\cal B}\) and the independent prime rows. The first shift's indicator increases on that vector. Thus the model variance of the count of successful shifts is at most its mean, proving the first limit in (5).

For the arithmetic bound let \(\rho=s\eta=1/(100L^{20})\). A hit implies \(n=vd+k\) with \((1-\rho)Y\le d\le Y\) and \(1\le v\le 3L^{10}\). Its location satisfies
\[
                 |n-vY|\le 3L^{10}\rho Y+J\ll X L^{-20}+J .
\]
Taking the union of these \(O(L^{10})\) intervals and counting integer points bounds the trial proportion by \(O(L^{-10})\). The same count applies over the enlarged range \(J<n\le2X\), after normalizing by \(X\). The overwhelming proportion of positive locations cannot realize even one of these events. Conversely their total first moment still matches the model, by the simultaneous marginal estimates. The few locations admitting such hits must account for that entire first moment.

The location can also be optimized explicitly. For each integer \(v\) with \([(v+1/2)Y,(v+3/4)Y]\subset(X,2X]\), **every** integer \(n\) in that interval has \(A_k=0\) for every \(1\le k\le Y/4\). Indeed \(n-k\in[(v+1/4)Y,(v+3/4)Y]\) stays at distance at least \(Y/4\) from every integer multiple of \(Y\). Every positive multiple of any \(d\in{\cal D}\) up to \(2X\) lies within \(3L^{10}\rho Y<Y/4\) of such a multiple of \(Y\). There are \((1/4-o(1))X\) trial integers in these specified intervals. In particular one may take \(n=\lfloor(\lceil X/Y\rceil+5/8)Y\rfloor\). This supplies a positive location, at every height considered here, avoiding one concrete high-prime divisor pattern across a backward interval of length \(\lfloor X/(4L^{10})\rfloor\).

For a window \(J=\lfloor D^\kappa\rfloor\), \(0<\kappa<1\), the location bound can be made stretched exponential. Fix \(0<c<\kappa\). Keep \(Y=X/L^{10},s,z\) above, and partition \((z(1-1/(2s)),z]\) into adjacent bins of relative widths comparable to
\[
                     \eta=\frac{\exp(-cL/u)}{100sL^{10}} .
\]
The whole interval has harmonic prime mass \(\asymp1/(sL)\) by the same classical prime number theorem. There are \(O(1/(s\eta))\) bins, hence one has mass \(\lambda\gg\eta/L\). Let \(y\) be its upper endpoint and \(Y'=y^s\asymp Y\). The repeated-draw bound still holds since \(z\lambda=\exp((1-o(1))L)\) or larger on this logarithmic scale. The \(s\)-fold harmonic product mass satisfies
\[
        W\ge(1-o(1))\lambda^s/s!\ge \exp(-(c+o(1))L).
\]
Also \(\lambda=o(1)\), even by counting all integers in the small bin. All marginal comparisons remain valid uniformly. The preceding pair covariance bound gives
\[
  \mathbb P_*(\text{no hit through }J)\le D^{-(\kappa-c)+o(1)},\qquad
  \mathbb P_a(\text{at least one hit through }J)\ll \exp(-cL^\delta).
\]
For the latter, the \(s\)-prime products are within relative \(O(s\eta)\) of \(Y'\). Counting the intervals about the \(O(L^{10})\) possible multiples of \(Y'\) costs \(O(L^{10}s\eta+L^{10}(J+1)/X)\) in relative measure. This construction needs no prime number theorem on the tiny selected interval, since its position was chosen by averaging.

The width \(J\) in (5) exceeds the prefix width \(L^4\). At its largest shifts, \(s\) primes from this top band do not by themselves imply the required divisor-threshold violation. This distinction is necessary when applying (5) to the full sieve.

## A family that works on the base progression

Let \(K\le L^{B_0}\) for fixed \(B_0>0\), and let \(Q\) satisfy \(\log Q\le(1-\epsilon_0)\log X\) for fixed \(\epsilon_0>0\). With \(u=L^{1-\delta}\), now put
\[
     Y=X/(Q L^{10}),\qquad s=\lceil\log Y/L\rceil,\qquad z=Y^{1/s}.
\]
Assume that \(Q\) is coprime to the primes in \({\cal B}=(z/2,z]\), as holds for a base supported on primes of size \(L^{O(1)}\). We have \(s\asymp u,\ \log z=(1+o(1))L\). Let \({\cal D}\) contain all squarefree \(s\)-prime products from \({\cal B}\). Here \(\lambda=\sum_{{\cal B}}1/p\asymp1/L\). The collision bound proves
\[
       W=\sum_{\cal D}1/d
         =\exp[-s(\log s+\log L+O(1))]=e^{-o(L)} .
\]
Every \(d\) lies between \(Y/2^s\) and \(Y\). There is a subfamily \({\cal A}\) having \(W_{\cal A}=\sum_{{\cal A}}1/d=e^{-o(L)}\) such that at any single \(K<n\le2X,\ Q\mid n\), at most one pair \((k,d)\), \(1\le k\le K,\ d\in{\cal A}\), satisfies \(d\mid n-k\).

To construct it, form the graph with one vertex per \(d\in{\cal D}\). Join distinct \(d,e\) if both hit at this location for any two labels, allowing the labels to coincide. For each fixed \(d,j\), there are at most \(2X/(Qd)+1=O(L^{10}2^s)\) permitted \(n\), by the CRT. Given \(n,k\), the positive integer \(n-k\le2X\) has at most \(\log(2X)/\log(z/2)=O(u)\) bin primes and hence at most \(\exp(O(u))\) products \(e\). Thus the maximum degree \(\Delta\le\exp(O(u+\log L))\), including the factor \(K^2\). Greedy coloring and choosing the color with maximal harmonic weight gives \(W_{\cal A}\ge W/(\Delta+1)=e^{-o(L)}\). The same \(d>K\) cannot hit two different labels at one location, which completes the assertion.

For \(A_k=\{\exists d\in{\cal A}:d\mid n-k\}\) on the trial progression, disjointness and \(d\le X/(Q L^{10})\) give
\[
 \mathbb P_a(A_k)=(1+O(L^{-10}))W_{\cal A},\qquad
 \mathbb P_a(A_j A_k)=0\quad(j\ne k).
\]
In the model \(\mathbb P_*(A_k)=(1+o(1))W_{\cal A}\), and uniformly in distinct \(j,k\),
\[
                  \mathbb P_*(A_jA_k)=(1+o(1))W_{\cal A}^2=e^{-o(L)} .
\]
For fixed \(d\in{\cal A}\), the total harmonic weight of \(e\) sharing a prime with \(d\) is bounded by \((2s/z)e^\lambda\), using the product of \(1+1/p\) for the remaining factors. This is \(\exp(-(1-o(1))L)=o(W_{\cal A})\). Every remaining pair is compatible since the primes exceed \(K\). Requiring no additional hits at those two labels costs a factor \(1-O(\lambda)\), as in (3). The relevant joint moduli are at least \((Y/2^s)^2=(X/Q)^{2-o(1)}\). Here the same zero-or-one divisor weights work at all labels, and they may depend on \(Q,X,K\). The single prime interval in (3) gives the more explicit construction when \(Q=1\).

## Relation to dispersion estimates and the original question

For two shifts (4) writes the representative in precisely the modular-inverse form underlying bilinear Kloosterman-fraction estimates. The narrow product range forces a bias on this short initial arc. A result with relative accuracy for every separable choice of divisor weights and every such arc would contradict (3). General distribution theorems for CRT sets use different normalizations and averages over moduli. Equations (2)–(4) concern relative mass in an arc of length about \(X/(de)\) and a sparse product family. [Duke, Friedlander and Iwaniec on bilinear Kloosterman fractions](https://www.math.ucla.edu/~wdduke/preprints/bilinear.pdf), [Bettin and Chandee on trilinear Kloosterman fractions](https://arxiv.org/abs/1502.00769), [Kowalski and Soundararajan on CRT equidistribution](https://people.math.ethz.ch/~kowalski/crt-sets.pdf)

Our positive estimate for ordered shifts and primes establishes genuine cancellation after summing the signed counts. The missing step for \(s(D)\) is a bound on the actual simultaneous divisor-threshold event. One-sided comparisons specific to that event remain possible. The separate multiscale note states \(s(D)\le\exp((\log D)^{e\log 2+\varepsilon})\). Nothing above improves that exponent for a complete survivor or gives a witness to Erdős problem 647. [Ordered signed sums](ordered.md), [multiscale height claim](../transfer-improvement/multiscale.md), [definition and witness criterion](../full-divisor-period.md)

In the three-prime-product example the least simultaneous representative across 34,320 compatible ordered pairs is 1,159,709,111,896,358,889,936. Each individual marginal is within 0.7% of its independent model value on the interval of length 64,105,658,090,648. In a separate rank-one example of the concentration in (5), 65 primes and 20,000 consecutive labels give independent-model probability 0.731217 of at least one hit. The exact arithmetic proportion is 257,736 out of 8,000,000, or 0.032217. All hits lie in nine intervals. In the same example, 2,000,000 explicitly specified locations avoid the bin on every one of the preceding 250,000 shifts.

The [exact enumeration](check.py) and [recorded output](check.txt) verify small instances by both enumerating trial locations and reconstructing CRT representatives. Run from the workspace root with the following command.

    python3 research/second/dispersion/check.py
