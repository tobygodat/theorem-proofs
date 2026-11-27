# Review of the growing-window bound for Erdős problem 647

**Verdict.** The proof is valid. For every sufficiently large integer \(X\), put \(H=\lfloor\log X\rfloor\). For every integer \(a\), the number of \(n\in\{a+1,\ldots,a+X\}\) with \(n>H\) and
\(\tau(n-k)\le k+2\) for every \(1\le k\le H\) satisfies

\[
\#\{n\}\ll X\exp\!\left(-c\frac{\sqrt{\log X}}{\log\log X}\right).
\]

The constants are independent of \(a\). With the parameters in the proof one can take \(c=1/2000\). The count of full candidates up to \(x\) follows by adding at most \(H\) positive integers. The upper bound tends to infinity, so the existence of even one candidate above 24 remains open. [Reviewed proof, lines 11–56](../obstruction/obstruction.md)

## The expected number of violating shifts

Write \(L=\log X\), \(z=\exp(\eta\sqrt L)\), \(\eta=10^{-3}\), and \(\mathcal P=\{p:H<p\le z\}\). In the model, choose one uniform residue independently at each prime. Let \(W_k\) count the primes choosing label \(k\), put \(A_k=\{2^{W_k}>k+2\}\), and set \(V=\sum_{k\le H}1_{A_k}\), with shifts starting at 1. Define the same variables for actual \(n\) using its residues. If \(n>H\), then \(n-k\) is positive and its squarefree divisors already number at least \(2^{W_k}\). Thus a counted \(n\) has \(V=0\).

The model \(W_k\) have the same marginal distribution \(W\). Mertens' formula \(\sum_{p\le y}1/p=\log\log y+M+o(1)\) and \(\sum_{p>H}p^{-2}=O(1/H)\) give

\[
B=\mathbb E_m 2^W=\prod_{p\in\mathcal P}(1+1/p)
\sim \frac{\log z}{\log H}\sim\frac{\eta\sqrt L}{\log L}.
\]

Also \(\mathbb E_m4^W\le B^3\), since \(1+3/p\le(1+1/p)^3\). For an integer \(Y=2^W\), exactly \(\min(H,(Y-3)_+)\) shifts have \(k+2<Y\). Summing the marginal probabilities therefore gives

\[
\lambda=\mathbb E_m V=\mathbb E_m\min(H,(Y-3)_+),\qquad
B-3-B^3/H\le\lambda\le B.
\]

Indeed, \((Y-H-3)_+\le Y^2/H\). Since \(B\to\infty\) and \(B^2/H\to0\), it follows that \(\lambda\sim\eta\sqrt L/\log L\).

## Negative association in the model

At fixed \(p\), at most one label can occur because \(p>H\). For increasing functions \(f,g\) of disjoint label sets, \(f-f(0)\) and \(g-g(0)\) are nonnegative and their product vanishes. Hence their covariance is nonpositive. Independent unions preserve this property by the conditional covariance identity. The conditional means remain increasing functions of disjoint coordinates in the block conditioned on. Applying the property to the disjoint columns \(\{(p,k):p\in\mathcal P\}\) gives negative association for \(1_{A_k}\).

Negating both functions gives the covariance inequality for two decreasing functions as well. Induction on products of nonnegative indicators now gives, with \(q_k=\Pr_m(A_k)\),

\[
\Pr_m(V=0)\le\prod_k(1-q_k)\le e^{-\lambda},\qquad
\mathbb E_m\binom Vj\le\sum_{|J|=j}\prod_{k\in J}q_k\le\frac{\lambda^j}{j!}.
\]

The last inequality follows by expanding \((\sum_k q_k)^j\). All dependence claims here concern the independent-prime model.

## Comparison with an arbitrary interval

Let \(R\) be the least even integer at least \(10\lambda\), and \(T=\lceil100R\log(H+2)\rceil\). Fix \(J\subseteq\{1,\ldots,H\}\) of size \(1\le r\le R\). There are \(N=r|\mathcal P|\le rz\) Boolean coordinates \(X_{p,k}\) for \(k\in J\). Let \(U\) be their sum. Under the model each prime contributes a single Bernoulli variable of mean \(r/p\), independently across primes. With \(\mu=\sum_{p\in\mathcal P}p^{-1}\) this gives \(\mathbb E_m\binom UT\le(r\mu)^T/T!\).

On the whole Boolean cube, define \(F_J\) by summing the bits in each column and testing all the stated thresholds. This defines its values even on patterns incompatible with a single residue at a prime. Möbius inversion expresses \(F_J\) as a multilinear polynomial with coefficients of absolute value at most \(2^d\) in degree \(d\). Its degree-\(T\) truncation \(P_T\) is exact whenever \(U\le T\). For \(U>T\), each \(d\)-subset of the occupied coordinates extends to a \(T\)-subset for \(d\le T\), so

\[
\binom Ud\le\binom UT\binom Td,\qquad
|F_J-P_T|\le(1+3^T)\binom UT.
\]

A monomial choosing conflicting labels at one prime vanishes in both probability spaces. Every compatible monomial selects one class modulo the product \(d\) of its primes. Its count in \(X\) consecutive integers is either \(\lfloor X/d\rfloor\) or \(\lceil X/d\rceil\), even for \(d>X\) and for arbitrary interval location. Its model probability is exactly \(1/d\). Applying the resulting error bound \(1/X\) per monomial to \(P_T\) and to \(\binom UT\) gives

\[
\begin{aligned}
|\mathbb E_aF_J-\mathbb E_mF_J|
&\le 2(1+3^T)(r\mu)^T/T!\\
&\quad +X^{-1}\left[\sum_{d=1}^T2^d\binom Nd+(1+3^T)\binom NT\right].
\end{aligned}
\]

The second term is at most \((10rz)^{T+1}/X\). The comparison depends on \(J\) only through \(r\). When the interval crosses \(H\), take \(\mathbb E_a\) over all \(X\) integers using their residues. Only the initial implication from a divisor condition requires \(n>H\).

## Total error and inclusion–exclusion

For large \(X\), \(\mu\le2\log(H+2)\). Thus the factorial term is at most \(4(6e/100)^T=O(e^{-T})\). The number of shift sets used is at most \((H+1)^{R+1}\le\exp(T/50)\) once \(R\ge1\). Also

\[
R\sim10\eta\sqrt L/\log L,\qquad T\sim1000\eta\sqrt L,\qquad
(T+1)\log(10Rz)=(1000\eta^2+o(1))L.
\]

Here \(1000\eta^2=0.001\), and the logarithm of the number of shift sets is \(O(\sqrt L)=o(L)\). After summing over all \(J\), the total discrepancy is \(O(e^{-T/2}+X^{-1/2})\). This summation is needed before transferring the signed inclusion–exclusion sum.

The even Bonferroni sum of order \(R\) is an upper bound for the actual probability \(\Pr_a(V=0)\). For its model counterpart the adjacent odd lower bound puts the excess over \(\Pr_m(V=0)\) between 0 and \(\mathbb E_m\binom V{R+1}\). Hence

\[
\Pr_a(V=0)
\le e^{-\lambda}+
\left(\frac{e\lambda}{R+1}\right)^{R+1}
+O(e^{-T/2}+X^{-1/2})\ll e^{-\lambda}.
\]

Indeed, the middle term is at most \((e/10)^{R+1}\), \(T/\lambda\to\infty\), and \(\lambda=o(L)\). Any fixed \(0<c<\eta\) works for all sufficiently large \(X\). For real \(x\), using \(\lfloor x\rfloor\) as the interval length gives the same asymptotic estimate.

## Supplementary proofs and prior work

Both supplementary proofs give the stated estimate for a shorter window \(H=\lfloor(\log X)^\alpha\rfloor\). In their common argument, let \(u\in(0,1)\) be the thinning probability, \(\ell=\log\log X\), and \(s\) the even truncation order of size \(H\ell\) specified in each proof. The cutoff \(X^{1/(4s)}\) makes the unnormalized CRT error at most \(X^{1/4+o(1)}\). The mean number of retained prime hits is \(uH((1-\alpha)\ell-2\log\ell+O_\alpha(1))\). After allowing the candidate budget \(H\log(H+2)/\log 2\), the coefficient of the negative exponent \(H\ell\) is

\[
u(1-\alpha)+\alpha\log(1-u)/\log 2+o(1).
\]

The limiting coefficient has positive derivative at \(u=0\) exactly for \(\alpha<\log2/(1+\log2)\). The factorial tails in both proofs are exponentially smaller for their specified even orders, and the budget multiplier is \(X^{o(1)}\). At \((\alpha,u)=(1/3,1/4)\) the limiting coefficient exceeds \(0.028\), and at \((1/4,1/2)\) it equals \(1/8\). These justify the stated \(1/100\) and \(1/9\). The longer window gives a stronger count of **full** candidates. The shorter-window papers prove their own bounds for integers satisfying just those shorter prefixes. [Elementary proof](../density/window-bound.tex) · [Second derivation, “A uniform bound for the prefix”](../analytic/erdos647.md#a-uniform-bound-for-the-prefix)

Hughes reports \(x\exp(-(\log\log x)^{2-o(1)})\) for the same global candidate set and lists the companion manuscript as submitted for publication. The reviewed saving exceeds this asymptotically. In line 56 of the reviewed file, “the growing-window estimate reported by Hughes” is the attribution supported by the source. I found no earlier unconditional estimate of equal or greater strength for this count in the sources searched. Priority remains unverified. [Hughes, density bounds and bibliography](https://github.com/scottdhughes/erdos647-proof-chain/blob/main/paper/main.tex)

Erdős distinguishes the full barrier from a conditional assertion for each fixed window. Tao and Teräväinen identify the full divisor question in Remark 1.2. Lau's Theorem 1.3 gives infinitely many \(n\) with \(\Omega(n-k)\le C\log k\) for \(1<k<n\), with unspecified \(C\). These results give no stronger upper bound for the count under review. [Erdős, p. 72](https://users.renyi.hu/~p_erdos/1979-23.pdf) · [Tao and Teräväinen](https://arxiv.org/html/2512.01739v2) · [Lau](https://arxiv.org/html/2604.15042v3)

As a finite cross-check, for \(H=3\) and primes \(5,7,11,13,17\) I enumerated all 85,085 residues. The resulting distribution of the set of violating shifts agreed exactly with an independent enumeration of the \(4^5\) choices of a label or no hit at each prime, including nonempty two-shift intersections. All 4,096 single-class comparisons across four translated intervals satisfied the stated CRT rounding bound.
