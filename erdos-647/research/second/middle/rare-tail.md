# The sharp upper tail on the exceptional constructed family

Use \(L,U,Y,Z,T,w,Q_0,S,\mathcal B,B_X\) from [the construction](rare.md). Let \(s=2.108046\ldots,\ \rho=2^s,\ b_*=1/(2(s-1))\). For every fixed \(b<b_*\), the same number \(X\exp(-L^{0.44})\) of endpoints passes the early prime, the entire prescribed block of length \(\lfloor L^{1/5}\rfloor\), **and every shift**
\[
                   k>L^\alpha/U^b .                                  \tag{1}
\]
Thus the exceptional middle construction retains the tail cutoff established on the much larger one-prime family.

It suffices to control \(H=L^\alpha/U^b<k\le L^4\). The ordinary conditional moment bound (4) in the construction already gives \(o(B_X)\) failures for \(L^4<k\le T\), and its last paragraph handles \(k>T\). Fix \(H<k\le L^4\), let \(m=n-k\), let \(g\) be the part of \(k\) supported on the primes of \(Q_0\), and put \(v=m/g\). Then \((g,v)=1,\ (v,Q_0)=1\) by the valuation choice in \(Q_0\), and \(\tau(m)=\tau(g)\tau(v)\).

Fix \(a>s\) and put \(f(j)=\rho^{\omega(j)}(\tau(j)/2^{\omega(j)})^a\). This multiplicative function has \(f(p)=\rho>1\) and \(f(p^e)=\rho((e+1)/2)^a\) for \(e\ge1\). Define \(u=(\log U)^2,\ z_1=X^{1/u}\). For large \(X\), \(Z<z_1<X^\epsilon\) for every fixed \(\epsilon>0\). We shall show, uniformly over all integers \(j\ge0\), that
\[
   \sum_{\substack{n\in\mathcal B\\\omega(v)=j}} f(v)
        \ll B_X (L/\log Y)^{\rho-1}\,u/\sqrt U .                     \tag{2}
\]

### Small-prime products too large for the sieve have negligible weight

For this paragraph a small prime of \(v\) means \(p\le z_1\). The divisor truncation (3) of the construction applies also to \(f\) and to
\[
    F(j)=f(j)\prod_{\substack{p\mid j\\p\le z_1}}p^{1/\log z_1}
\]
with a constant \(\delta>0\) depending only on \(a,s\). In detail, \(F*\mu\) is nonnegative, and each local multiplier \(p^{1/\log z_1}\) is at most \(e\). For a prime power \(p^h\) the expected deficit in the random divisor with weights \(F*\mu\) is \(\sum_{i=0}^{h-1}F(p^i)/F(p^h)\ge c h\) with fixed \(c>0\). For \(h=1\) use \(F(p)\le e\rho\); for \(h\ge2\) retain the indices \(i\ge1\) with \(i+1\ge(h+1)/2\). At least \(h/3\) indices meet this condition and each contributes at least \(2^{-a}\). Markov applied to \(\log d\) now proves the stated truncation just as in (3).

Apply (2) of the construction to the truncated divisor sum of \(F(v)\). The same Euler-product calculation as there shows
\[
            \sum_{n\in\mathcal B} F(v)\ll B_X (L/\log Y)^{\rho-1}.
\]
Indeed introducing \(p^{1/\log z_1}\) costs \(O(1)\) in the logarithm of the product since \(\sum_{p\le z_1}(p^{1/\log z_1}-1)/p\ll(\log z_1)^{-1}\sum_{p\le z_1}\log p/p\ll1\). The individual omitted prime \(p_0\) always has a bounded Euler factor.

For any fixed, sufficiently small \(c_0>0\), the total \(f\)-weight at which the product of the distinct small primes of \(v\) exceeds \(X^{c_0/2}\) is consequently \(\ll B_X(L/\log Y)^{\rho-1}e^{-c_0u/2}\). Also the set where the product of the full prime powers \(p^e\Vert v,\ e\ge2\), exceeds \(X^{c_0/2}\) has total \(f\)-weight \(\ll X^{1-c_0/4+o(1)}\). Indeed this product is a squarefull divisor of \(m\le2X\); there are \(O(\sqrt x)\) squarefull integers up to \(x\), by the representation \(d=A^2B^3\) with squarefree \(B\), and \(f(v)=X^{o(1)}\) uniformly. Outside these exceptions the full small-prime part of \(v\) is at most \(X^{c_0}\). Both exceptions are \(o(B_X(L/\log Y)^{\rho-1}/\sqrt U)\), because \(u=(\log U)^2\) and \(B_X=X^{1-o(1)}\).

### A second sieve root for the tested integer

The divisor estimate (2) of the construction has the following strengthened form. Suppose \(D=A_0d\le X^{1-\delta'}\) is coprime to \(Q_0\), all prime factors of \(A_0\) are \(\le z_1\), and all prime factors of \(d\) exceed \(z_1\). Require \(D\mid n-k\), and additionally require \(p\nmid n-k\) for \(Y<p\le z_1,\ p\nmid A_0,\ p\ne p_0\). Then the number of \(n\in\mathcal B\) meeting these conditions is
\[
    \ll_{\delta'} \frac{B_X}{D}
           e^{Cw\omega(D)/Y}\frac{\log Y}{\log z_1}.                 \tag{3}
\]
To verify the uniformity, use the same two stages as in (2) of the construction. In the small sieve \(Y<p\le Z\), add the one residue \(k\bmod p\) whenever required. All Bonferroni estimates continue to use at most \(w+2\) roots. In the upper fundamental lemma for \(Z<p\le X^{c_{\delta'}}\) use the residues \(1\bmod p\) and, if \(p\le z_1\), also \(k\bmod p\) whenever required; \(z_1<X^{c_{\delta'}}\) eventually. The upper sieve dimension is now at most 2. Expanding an intersection indexed by \(e\) uses at most \(2^{\omega(e)}\) residue classes; the accumulated relative error in the small-sieve evaluation is harmless since \(\sum_{e\le X}2^{\omega(e)}/e\ll L^2\) and its error there was \(O(L^{-10})\).

At a prime where the new residue is distinct from the pre-existing roots and can be imposed, the extra relative local factor is \(1-1/(p-\nu)\le1-1/p\), with \(\nu\) the number of previous roots. Omitting all primes \(p\mid D\) costs at most \(e^{Cw\omega(D)/Y}\) as previously, including the omitted new root. A repeated root at a prime \(p>Y\) divides \(\prod_{h\in S\cup\{1\}}|k-h|\). This integer is nonzero since \(k>H\), and its logarithm is \(O(wU)\) since \(k\le L^4\). Therefore the sum of the reciprocals of its prime factors exceeding \(Y\) is \(O(wU/(Y\log Y))=o(1)\), so these coincidences cause only a bounded inflation. Mertens supplies \(\prod_{Y<p\le z_1}(1-1/p)\asymp\log Y/\log z_1\). An omitted \(p_0\) costs a bounded factor. Together with the original local products this proves (3).

### Recovering the square-root saving

On the remaining integers write \(v=A_0 B_0\) with \(A_0\le X^{c_0}\) the full small-prime part. All prime factors of \(B_0\) exceed \(z_1\), so \(\omega(B_0)\le u+1\). Use the positive truncated divisor expansion of \(f(B_0)\) to level \(X^{1-\delta}\) from the first paragraph, and take \(c_0<\delta/2\). For each resulting \(d\mid B_0\), \(A_0d\le X^{1-\delta/2}\), and \(A_0d\mid n-k\). Since \(A_0\) is its full small-prime part after removing \(g\), the extra exclusions required by (3) hold. Dropping exact exponents at primes of \(A_0\) can only increase the upper bound.

The \(d\)-sum, with weights \((f*\mu)(d)e^{Cw\omega(d)/Y}/d\) over primes \(p>z_1\), is \(\ll u^{\rho-1}\) by the Euler product. For each \(\ell=\omega(A_0)\) the \(A_0\)-sum with weights \(f(A_0)e^{Cw\omega(A_0)/Y}/A_0\) is at most \(M^\ell/\ell!\), where
\[
 M=\rho(\log\log z_1-\log\log Y)+O(1)\asymp U.
\]
This follows by expanding the \(\ell\)-th power of the sum of all local prime-power weights, over \(Y<p\le z_1\) and possibly the one prime \(p_0\le Y\). The error term incorporates prime powers of exponent \(\ge2\) and \((w/Y)U=o(1)\). The Poisson point bound is \(M^\ell/\ell!\ll e^M/\sqrt U\), and the restriction \(\omega(v)=j\) permits at most \(u+2\) values of \(\ell\). Multiplying the bounds yields (2) since
\[
     (\log Y/\log z_1)\,e^M u^{\rho-1}\asymp (L/\log Y)^{\rho-1}.
\]

Put \(h=\log(k/\tau(g))/\log2\) and \(\eta=(\log2)\min(s,a-s)\). As in the main note, a failure at \(k\) is bounded pointwise by
\[
      (k/\tau(g))^{-s} f(v)e^{-\eta|\omega(v)-h|}.
\]
Sum (2) over \(j\) with the geometric factor, then sum over \(H<k\le L^4\). The relative number of failing endpoints is
\[
 \ll (L/\log Y)^{\rho-1}
       H^{1-s}(\log(2H))^{\rho-1} u/\sqrt U
 \ll U^{b(s-1)-1/2}(\log U)^2=o(1).
\]
Here \(\tau(g)\le\tau(k)\) and \(\sum_{k>H}\tau(k)^s/k^s\ll H^{1-s}(\log(2H))^{\rho-1}\). Adding the larger \(k\) ranges and the \(o(B_X)\) middle-block failures proves (1).
