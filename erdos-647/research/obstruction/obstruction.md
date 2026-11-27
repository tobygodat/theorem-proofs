# Erdős–Selfridge #647: structural obstructions and their limits

Write \(C(x)\) for the number of integers \(24<n\le x\) satisfying \(\tau(n-k)\le k+2\) for every \(1\le k<n\). I obtain the unconditional bound

\[
 C(x)\ll x\exp\!\left(-c\frac{\sqrt{\log x}}{\log\log x}\right).
\]

I also give an exact limitation of fixed-prime sieves. Their divisor lower bounds can hold at **all** shifts on arbitrarily large integers with exactly the forced valuations of \(360360\) at the first six primes. A [growing-prime version](dynamic.md) reaches a cutoff \(y\sim\log n\) on an unbounded sequence, with any prescribed choices between \(p\mid n\) and \(p\mid n+4\) for \(17\le p\le y\). Neither result bounds the largest possible solution. The proofs below are my derivations. I have not established publication priority or formalized them in Lean.

## A growing window of shifts

All logarithms in this section are natural. Put \(L=\log x\), \(H=\lfloor L\rfloor\), \(z=\exp(\eta\sqrt L)\), with \(\eta=10^{-3}\), and let \(\mathcal P\) consist of the primes \(H<p\le z\). For \(1\le k\le H\) let \(W_k\) count primes \(p\in\mathcal P\) for which \(n\equiv k\pmod p\). Define \(A_k=\{2^{W_k}>k+2\}\) and \(V=\sum_k1_{A_k}\). Every candidate \(n>H\) has \(V=0\), since the product of these distinct prime divisors has \(2^{W_k}\) divisors.

Compare uniform \(n\in[1,\lfloor x\rfloor]\) with a finite probability model in which the residue of \(n\) modulo each \(p\in\mathcal P\) is independently uniform. Denote their expectations by \(E_a,E_m\). In the model every \(W_k\) has the same distribution, denoted by \(W\), a sum of independent Bernoulli variables with probabilities \(1/p\). Write \(\mu=\sum_{p\in\mathcal P}1/p\), \(B=E_m2^W\). Mertens' theorem for the prime reciprocals gives

\[
 B=\prod_{p\in\mathcal P}(1+1/p)\sim \frac{\log z}{\log H},\qquad E_m4^W=\prod_{p\in\mathcal P}(1+3/p)\le B^3.
\]

The sum of the probabilities over **different thresholds** has a simple interpretation. If \(\lambda=E_mV\), then

\[
 \lambda=E_m\min\{H,(2^W-3)_+\},\qquad B-3-B^3/H\le\lambda\le B.
\]

Indeed the number of integers \(1\le k\le H\) with \(k+2<2^W\) is the displayed minimum. The lost upper tail contributes at most \(E_m4^W/H\). Since \(B^2/H=o(1)\), this proves \(\lambda\sim \eta\sqrt L/\log L\).

For each prime \(p\), the \(H\) indicator variables \(1_{n\equiv k\bmod p}\) have at most one 1. They are negatively associated. For increasing functions of disjoint coordinate sets, subtract their values at the zero vector. The resulting nonnegative functions have product zero. Unshifting gives covariance at most zero. Independent products preserve this property, by conditioning on one vector and applying the defining inequality first to the other vector and then to the conditional means. Increasing functions on disjoint blocks also preserve it. This applies to the indicators of \(A_k\). It applies to pairs of decreasing functions by negating both functions. Taking products of nonnegative decreasing indicators and then of increasing indicators gives

\[
 \Pr_m(V=0)\le e^{-\lambda},\qquad E_m {V\choose j}\le \lambda^j/j!.
\]

The following comparison supplies the required accuracy before applying inclusion–exclusion over the shifts. Let \(R\) be the smallest even integer at least \(10\lambda\). Let \(T=\lceil 100R\log(H+2)\rceil\). For \(J\subset[1,H]\), \(1\le r=|J|\le R\), let \(F_J\) indicate that every \(A_k\), \(k\in J\), holds. There are at most \(rz\) atoms \(X_{p,k}=1_{n\equiv k\bmod p}\) and let \(U=\sum_{p\in\mathcal P}\sum_{k\in J}X_{p,k}\), the total number of successful atoms. The model variable \(U\) is a sum of independent Bernoulli variables of means \(r/p\), since \(p>H\). Hence

\[
 E_m{U\choose T}\le(r\mu)^T/T!.
\]

Expand the Boolean function \(F_J\) in its multilinear polynomial on the atoms and truncate at degree \(T\). Möbius inversion bounds every coefficient of degree \(d\) by \(2^d\). The truncation is exact when \(U\le T\). For \(U>T\) its absolute error is at most \((1+3^T){U\choose T}\), since \({U\choose d}\le{U\choose T}{T\choose d}\) for \(d\le T\). Every monomial involving two different labels at one prime is identically zero in both spaces. For every other monomial, CRT gives a single residue modulo the product of its distinct primes. Its actual probability differs from its model probability by at most \(1/\lfloor x\rfloor\). Applying this to the truncated polynomial and also to \({U\choose T}\) gives, uniformly in \(J\), for sufficiently large \(x\),

\[
 |E_aF_J-E_mF_J|
 \le 2(1+3^T)(r\mu)^T/T! + (10rz)^{T+1}/\lfloor x\rfloor.
\]

Here \(\mu\le 2\log(H+2)\). The first term is \(O(e^{-T})\), by \(T!\ge (T/e)^T\) and \(6e/100<e^{-1}\). The number of sets \(J\) of size at most \(R\) is at most \((H+1)^{R+1}\). Also \(R\sim 10\eta\sqrt L/\log L\), \(T\sim1000\eta\sqrt L\), so \((T+1)\log(10Rz)=(1000\eta^2+o(1))L\). Thus the sum of the errors over all such \(J\) is \(O(e^{-T/2}+x^{-1/2})\).

Use the even-order Bonferroni upper bound for \(\Pr_a(V=0)\). Replace its intersections of order at most \(R\) by their model probabilities using the preceding estimate. In the model the excess of this same bound over \(\Pr_m(V=0)\) is at most \(E_m{V\choose R+1}\). Consequently

\[
 \Pr_a(V=0)\le e^{-\lambda}+(e\lambda/(R+1))^{R+1}+O(e^{-T/2}+x^{-1/2})\ll e^{-\lambda}.
\]

Adding the at most \(H\) integers outside the window proves the claimed bound. It still permits \(x^{1-o(1)}\) survivors. Compared with the earlier growing-window estimate cited below, the exponent increases from a power of \(\log\log x\) to order \(\sqrt{\log x}/\log\log x\).

## A fixed-prime sieve can miss every shift

For a finite set of primes \(P\), let \(m_P=\prod_{p\in P}p^{v_p(m)}\). Fix any finite \(P\) containing \(2,3,5,7,11,13\), and any subset of its primes \(p\ge17\). There are arbitrarily large integers \(n\) such that

1. \(v_p(n)=v_p(360360)\) for \(p\le13\). Every chosen high prime divides \(n\) and at every other high prime of \(P\) one has \(n\equiv-4\pmod p\).
2. \(2\tau((n-k)_P)\le k+2\) for **every** \(1\le k<n\).

Thus on these integers any actual violating shift has a composite cofactor after removal of its entire \(P\)-part. This includes the possibility of a repeated prime outside \(P\).

Here is a certificate. Let \(s(t)\) be the part of \(t\) supported on primes at most 13 and let \(r(t)=t/s(t)\). Put \(b=229\cdot360360=82522440\). For all positive \(k\),

\[
 2\tau(s(k+b))\tau(r(k))\tau(r(k+4))\le k+2. \tag{1}
\]

For the tail, \(\tau(r(t))\le t^{1/4}\) because \(e+1\le2^e\le p^{e/4}\) at every \(p\ge17\). Also \(\tau(t)\le4t^{1/3}\). To verify the latter bound, the maxima of \((e+1)^3/p^e\) at \(p=2,3,5,7\) are \(8,3,8/5,8/7\), whose product is below \(4^3\). For \(p\ge11\) the maximum is 1. Since \(k(k+4)<(k+2)^2\), the left side of (1) is at most \(8(k+b)^{1/3}\sqrt{k+2}\). When \(k\ge2^{24}\), \(k+b\le8k\) and \(16k^{1/3}\le\sqrt{k}\).

For the finite check run `python3 verify.py` from this directory. It uses integers only. The largest divisor count of an integer supported on the first six primes and at most \(b+2^{24}\) is 768, found by enumerating nonincreasing exponent lists. Moving larger exponents to smaller primes decreases size and preserves the divisor count. Below \(2^{24}\) it therefore suffices to check \(k<4\cdot768^2\). Once \(s_0=\tau(s(k+b))\) is obtained, only 356 shifts have \(4s_0^2>k+2\) and need both rough parts evaluated. All pass (1). A second implementation, `independent_check.cpp`, used a least-prime-factor sieve for the rough parts and a prime-power sieve for the smooth parts. It checked all 16,777,216 shifts directly and agreed.

To construct \(n\), fix a growing positive integer \(K\). For small \(p\) choose \(a_p=-b\), for chosen high primes choose \(a_p=0\), and for the other high primes choose \(a_p=-4\). Let \(p^{e_p}\) be the least power greater than \(b+K+4\). Set \(M=\prod_{p\in P} p^{e_p}\) and use CRT to take \(M\le n<2M\) with \(n\equiv a_p\pmod{p^{e_p}}\). For \(1\le k\le K\) we have \(v_p(n-k)=v_p(k-a_p)\). Equation (1) proves the claim on that whole interval. For the rest, \(M=O_P(K^{|P|})\) and \(2\tau((n-k)_P)\le2(1+\log_2 n)^{|P|}=o_P(K)\). The prescribed valuations follow from \(\gcd(229,360360)=1\). In fact the usual elementary divisor bound \(\tau(m)\ll_\epsilon m^\epsilon\), applied with \(\epsilon=1/(2|P|)\), shows that all shifts \(k>K\) satisfy the **actual** divisor inequality for large \(K\).

For a concrete example take \(P=\{2,3,5,7,11,13,17,19\}\) and \(n=15{,}485{,}029{,}560=360360\cdot42971\). It has the minimal forced valuations, is \(-4\) modulo both 17 and 19, and satisfies \(2\tau((n-k)_P)\le k+2\) at every shift. The script checks up to \(k=19940\), after which \(8n^{1/3}\le k\). Yet \(n-1=563\cdot2347\cdot11719\) already violates the real inequality.

Under Dickson's conjecture (the linear case of Schinzel H), the same prescribed prime valuations are compatible with the actual divisor inequality at any *fixed* finite window. Enlarge \(P\) to contain every prime at most the window length, assigning new high primes either choice. Fix the CRT class above. With \(D_k=(n-k)_P\), constant throughout the class, the cofactor forms \((n+Mt-k)/D_k\) are integral. For \(p\mid M\) none vanishes mod \(p\), since every valuation was fixed strictly below its cap. Any other prime exceeds the number of forms. Their roots are distinct over the rationals for distinct shifts. Thus the tuple is admissible, and simultaneous primes suffice by (1). In particular for any fixed modulus \(m\), arbitrarily long finite windows can conditionally pass with \(\gcd(n,m)=\gcd(360360,m)\).

## Thirteen compulsory primes for a genuine candidate

Use the prior kernel-checked implication \(360360\mid n\) for candidates \(n>10^5\). For each shift below, the part of \(n-k\) coprime to \(360360\) is prime. Its complementary factor must be in the corresponding list.

| \(k\) | possible complementary factors |
|---:|---|
| 1 | 1 |
| 2 | 2 |
| 3 | 3 |
| 4 | 4 |
| 5 | 5, 25 |
| 6 | 6 |
| 8 | 8, 16 |
| 9 | 9, 27, 81 |
| 10 | 10, 50 |
| 12 | 12 |
| 18 | 18, 54, 162 |
| 20 | 20, 100 |
| 24 | 24, 48, 96 |

Indeed \(n-k=D u\) with \((u,360360)=1\), and \(D\) is \(k\) times a power of at most one prime \(p\). An exponent can rise only when \(p\mid k\) and \(p\nmid360360/k\). The table has \(4\tau(k)>k+2\) throughout, so \(\tau(u)\le3\). When \(p=2\), take \(q=7\). When \(p=3,5\), take \(q=11\). When there is no rising exponent, take \(q=7\). Then \(q\mid360360/k\), \(q\equiv3\pmod4\), and \(D/k\) is a nonzero quadratic residue modulo \(q\). Since \((D/k)u=n/k-1\equiv-1\pmod q\), \(u\) is a quadratic nonresidue. This excludes both 1 and every square, leaving only a prime. The listed options for \(D\) are exactly the ones for which \(2\tau(D)\le k+2\) in that prime-power list, without claiming they all occur. For \(n>10^5\) the thirteen primes are distinct, since each is greater than 24 and a common prime would divide the difference of two shifts, at most 23. The shift set itself already occurs in the GPU work as the thirteen kill shifts.

The shifts do impose joint restrictions. If \(16\mid n\), then \((D_8,D_{24})=(8,24)\). Otherwise \(8\mid n\) gives \(D_8=16\), hence \(n\equiv24\pmod{32}\). This forces \(D_{24}=96\), and then \(n\equiv56\pmod{64}\). In particular the individually allowed value 48 never occurs. Among \(D_9,D_{18}\) at most one exceeds its minimum, since this would require distinct nonzero classes of \(n\pmod {27}\). Similarly at most one of \(D_5,D_{10},D_{20}\) exceeds its minimum, by reducing modulo 25. These restrictions leave at most \(2\cdot5\cdot4=40\) joint prime patterns, before applying any further restrictions.

## Prior work consulted

- Erdős and Selfridge's barrier formulation and the fixed-window observation appear in Paul Erdős, *Some unconventional problems in number theory*, pp. 72–73. [Acta paper](https://www.renyi.hu/~p_erdos/1979-23.pdf), [Mathematics Magazine paper, §4](https://www.renyi.hu/~p_erdos/1979-22.pdf), and [problem and references](https://www.erdosproblems.com/647).
- Scott Hughes gives the 41 residue classes, seven prime forms and reports the growing-window estimate \(C(x)\le x\exp(-(\log\log x)^{2-o(1)})\). [Consolidation paper](https://github.com/scottdhughes/erdos647-proof-chain/blob/main/paper/main.pdf).
- Veljjanoski's GPU repository reports no solution through \(10^{22}\) and lists the thirteen kill shifts. I inspected its method and source without rerunning that calculation. [Code and logs](https://github.com/veljjanoski/erdos647).
- Mian and Siddique give the kernel-checked \(10^9\) certificate. Tölö reports a kernel-checked extension to \(10^{13}\), including the \(360360\) reduction. I did not replay either Lean build. [Mian–Siddique](https://arxiv.org/abs/2608.17880) and [Tölö](https://github.com/fjordmindlabs/math/tree/main/erdos647-sparse).
