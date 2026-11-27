# A lower bound for every choice of small-prime residues

Use the modulus \(M\) from [the arithmetic mean calculation](arithmetic-mean.md). Write \(V=\log X\), \(W=\sqrt V\), \(y=V/(\log V)^4\), and \(K=\lfloor V^{3.1}\rfloor\). The modulus contains \(p^{1+\lfloor\log K/\log p\rfloor}\) for every \(p\le y\) except possibly one prime tending to infinity. Write \(v=\varphi(M)/M\). Uniformly over **every** residue \(a\bmod M\),
\[
 \frac{1}{W}\sum_{\substack{X<n\le Xe^W\\n\equiv a\ (M)}}\frac{M}{n}
   \#\{1\le k\le V^{1.45}:\tau(n-k)>k+2\}
 \ \ge\ (e^{-\gamma}\log 2-o(1)) V.                                      \tag{1}
\]
The constant is about \(0.389\). In the zero class the known mean over all shifts is \((0.74100159\ldots+o(1))V\). The minimum over the residue classes therefore lies between the two constants after normalizing the all-shift mean by \(V\). An individual endpoint can have fewer violations than its class mean.

## Removing large fixed factors

Put \(T_0=\lfloor V^{1.45}\rfloor\) and \(g_k=(a-k,M)\). Discard labels \(k\le T_0\) at which some full prime power of \(M\) divides \(a-k\). Each full prime power exceeds \(K\), so this discards at most \(\pi(y)=o(V)\) labels. Also discard \(\log g_k> B=W/(\log V)^2\). Summing the prime-power divisibility indicators gives, uniformly in \(a\),
\[
 \sum_{k\le T_0}\log g_k\le T_0\sum_{p\le y}\frac{\log p}{p-1}+\log M
        \ll T_0\log y+y.
\]
The second discard thus costs \(O(V^{0.95}(\log V)^3)=o(V)\) labels. Each discarded label can contribute at most one to the mean after normalization, up to the vanishing relative error in the mass of the progression.

For a remaining label, \(u=(n-k)/g_k\) is coprime to \(M\) and ranges in one reduced class modulo \(M/g_k\). The common interval \(U=(X,Xe^{W-B}/2]\) fits inside every such \(u\)-range. Its logarithmic length is \(W-o(W)\). The equidistribution proof of (2) in the [mean calculation](arithmetic-mean.md#the-progression-and-distribution-in-one-residue-class) applies to the present \(g_k\): \(\log(M/g_k)\sim\log M\), and the same exceptional conductor was omitted. Its largest-prime decomposition also applies to any bounded test of \(\omega(u)\), since removing the unique largest prime of exponent one decreases \(\omega\) by one. Partial summation pools the lower estimates on \(U\) with total additive error \(o(1)\) over these polynomially many labels. Hence we may use the **same one-variable law** of \(u\) at every label in computing the mean, namely the harmonic distribution on \(u\in U\) coprime to \(M\). Its unnormalized mass divided by \(vW\) is \(1-o(1)\). There is no independence assumption between actual shifts.

## The rough cofactor near its divisor-weighted mean

Put \(Z=\omega(u)\) under this law and \(\lambda=\log(vV)\). For \(|j-2\lambda|\le 2\lambda^{2/3}\),
\[
 \Pr(Z=j)=(1+o(1))e^{-\lambda}\frac{\lambda^j}{j!},\qquad
 \mathbb E 2^Z=(1+o(1))vV.                                                \tag{2}
\]
Here and below the error is uniform in this band. We give the details for the growing set of excluded primes. Start with the classical uniform Selberg–Delange formula for \(z^{\omega(m)}\), \(|z|\le3\), with the *fixed* primes at most 7 omitted. Its main term is \(x(\log x)^{z-1}J(z)/\Gamma(z)\) and its absolute error is \(O(x(\log x)^{\Re z-2})\). For large \(X\) these fixed primes divide \(M\). [Fouvry and Tenenbaum, §10, p. 43](https://tenenb.perso.math.cnrs.fr/PPP/BV.pdf#page=43)

To remove each remaining \(p\mid M\), convolve with the coefficients of \((1-t)/(1+(z-1)t)\) at that prime. If \(h_z\) is the product of these convolution factors, then \(h_z(p^e)=-z(1-z)^{e-1}\) for \(e\ge1\). Both \(\sum_d|h_z(d)|/d\) and \(\sum_d|h_z(d)|/d^{1-1/\log y}\) are \(O((\log y)^C)\) by their Euler products. Indeed at each \(p>7\) the absolute series is geometric after its linear term, and \(p^{1/\log y}\le e\) for \(p\le y\). For the finitely many smallest eligible primes the ratio is bounded strictly below one as \(y\to\infty\). The terms with \(d>\exp(\sqrt V)\) in the convolution cost less than any negative power of \(V\) after normalization, by Rankin's bound and the ordinary upper estimate for \(3^{\omega(m)}\). For the other terms one may replace \(\log(x/d)\) by \(\log x\) with relative additive error \(O(V^{-1/2})\) in the complex power. The Euler product in the main term is then
\[
  v^z A_M(z),\qquad A_M(z)=\prod_{p\nmid M}(1+z/(p-1))(1-1/p)^z=1+o(1)
\]
uniformly on the disk. The last estimate uses the omission of at most one prime \(p_0\to\infty\) below \(y\) and a summable \(O(p^{-2})\) remainder above it. Passing to harmonic weight on \(U\), where \(\log x=V+O(\sqrt V)\), gives the generating function
\[
  \mathbb E z^Z=e^{(z-1)\lambda}\frac{A_M(z)}{\Gamma(z)}
                      +o\!\left(e^{(\Re z-1)\lambda}\right).
\]
The error here is absolute, also at the zeros of \(1/\Gamma(z)\). At \(r=j/\lambda\), extract the coefficient on the circle of radius \(r\). The arcs \(|\arg z|>\lambda^{-2/5}\) are exponentially small compared with \(e^{(r-1)\lambda}r^{-j}/\sqrt\lambda\), and on the remaining arc \(A_M(z)/\Gamma(z)=1+o(1)\) since \(r=2+o(1)\). This proves the local formula in (2). The other formula follows by setting \(z=2\).

For central \(j\) with \(|j-2\lambda|\le\lambda^{2/3}\) and \(0\le d\le m_0=\lceil4\log_2\log V\rceil\), (2) gives
\[
 \Pr(Z\ge j-d)\ge (1-o(1))2^d\Pr(Z\ge j).                                \tag{3}
\]
Indeed the point-probability ratios at indices \(j+i\) and \(j+i-d\) are \((1+o(1))2^d\) for \(0\le i\le\lceil(\log\lambda)^2\rceil\), by the factorials in (2). The omitted upper tail is \(o(\Pr(Z=j))\) by the generating function at \(r=j/\lambda\) and Markov's inequality. Under the law tilted by \(2^Z\) the central band of half this width has probability \(1-o(1)\), for example by the same generating function at \(2e^{\pm c\lambda^{-1/3}}\) with a small fixed \(c\). It follows by summing a geometric series under that tilted law that
\[
    \sum_{|j-2\lambda|\le\lambda^{2/3}}2^{j-1}\Pr(Z\ge j)
       =(1+o(1))vV.                                                         \tag{4}
\]

## Small divisors in every translated block

Fix \(P\ge2\) and \(E\ge1\) for now. Put \(Q=\prod_{p\le P}p^E\), which divides \(M\) for large \(X\). Fix a residue \(k\bmod Q\) and let \(c\) be the divisor count of \((a-k,Q)\) in that residue. The multiplier from the other primes is at least
\[
 A_k=\min\!\left(2^{\#\{p\mid M:p>P,\ p\mid a-k\}},2^{m_0}\right).
\]
In particular \(\tau(g_k)\ge c A_k\) even before discarding any labels. For each central \(j\) use the block \(c2^{j-1}\le k+2<c2^j\), of length \(h=c2^{j-1}+O(1)\). All these blocks lie within \([1,T_0]\). If \(Z\ge j-\log_2 A_k\), then \(c A_k2^Z>k+2\). By (3) its probability is at least \((1-o(1))A_k\Pr(Z\ge j)\).

Let \(z_0=\lfloor\sqrt h/(\log V)^2\rfloor<y\) and let \(B_k\) count squarefree divisors \(d\le z_0\) of \(a-k\) all of whose prime factors divide \(M\) and exceed \(P\). On the fixed residue modulo \(Q\), denote the mean over the block by an overbar. Each allowed \(d\) has one class modulo \(d\) and is coprime to \(Q\). Thus
\[
 \overline{B_k}=(C_P+o(1))\log z_0,\qquad
 C_P=\prod_{p\le P}(1-1/p)\prod_{p>P}(1-1/p^2).
\]
The squarefree harmonic sum has this leading coefficient by elementary Möbius inversion. Removing multiples of the one possible omitted prime costs \(O(\log(2z_0)/p_0)\). The total rounding error is \(O_Q(z_0/h)\). Counting pairs of divisors gives
\[
 \overline{B_k^2}\ll_Q \prod_{p\le z_0}(1+3/p)+z_0^2/h\ll_Q(\log V)^3.
\]
The factor \(3/p\) counts the three nonempty assignments of a squarefree prime to a pair of divisors whose least common multiple must divide \(a-k\). Consequently \(A_k\ge\min(B_k,2^{m_0})\ge B_k-B_k^2/2^{m_0}\), and \(\overline{A_k}\ge(C_P-o(1))\log z_0\). Uniformly on the central bands, \(\log z_0=(\log 2+o(1))\log V\).

There are \((1+o(1))c2^{j-1}/Q\) shifts in each such residue and block. Sum the lower probabilities over these shifts and use (4), subtracting at most \(o(V)\) for the labels discarded earlier. On summing over the residues modulo \(Q\), the mean of \(c\) there is exactly \(\prod_{p\le P}\sum_{t=0}^E p^{-t}\). Multiplying the factors in the bound gives the lower coefficient
\[
 (\log 2)(v\log V)\prod_{p\le P}(1-p^{-E-1})\prod_{p>P}(1-p^{-2}).
\]
Mertens' theorem gives \(v\log V\to e^{-\gamma}\). Let \(E\) and then \(P\) tend to infinity after the limit in \(X\). This proves (1).
