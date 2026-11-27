# A positive lower bound beyond the usual passing interval length

Put \(L=\log X,\ U=\log L,\ \alpha=2.9882062978\ldots\) as in [the main note](middle.md). There is an absolute constant \(C>0\) such that, for every sufficiently large \(X\), at least
\[
                             X\exp(-L^{0.44})                         \tag{1}
\]
distinct \(n\in(X,2X]\) satisfy all of the following.

* \(360360\mid n\) and \(n-1\) is prime.
* Every shift \(k=\lceil L\rceil,\ldots,\lceil L\rceil+\lfloor L^{1/5}\rfloor-1\) passes.
* Every shift \(C L^\alpha<k<n\) passes.

At \(k\asymp L\) the typical exponent for a passing interval is \(Q(1/\log2)=0.086071332\ldots\), where \(Q(t)=t\log t-t+1\). Thus the prescribed block of exponent \(0.2\) reaches into an exceptional set. The CRT estimate in the main note bounds its population above by \(X\exp(-L^c)\) for some \(c>0\), even without imposing the early and far conditions. The lower bound (1) is for real integers and genuine divisor counts on the whole block. It leaves shifts outside this block between 1 and the far cutoff.

The [sharper tail estimate](rare-tail.md) replaces \(C L^\alpha\) on the same constructed family by \(L^\alpha/U^b\) for every fixed \(b<0.451244753\ldots\).

## An early prime with a simultaneous roughness condition

Use \(w=\lfloor L^{1/5}\rfloor,\ Y=L^{0.21},\ Z=\exp(L^{1/5}),\ T=\exp(L^{0.22})\), and let \(S\) be the displayed set of \(w\) shifts. In this note \(Q_0\) is an integer modulus. Use a single Page zero-free rectangle at height and conductor bound \(\exp(c\sqrt L)\) for the dyadic interval, and take \(p_0\) to be the largest odd prime dividing its possibly exceptional primitive real conductor, if one exists. If it does not exist, omit nothing. As \(X\to\infty\), any such \(p_0\) tends to infinity because the conductor must escape each fixed bound and a primitive real conductor is squarefree away from 2 with bounded 2-adic valuation. Thus eventually \(p_0>13\). For moduli coprime to \(p_0\) of size at most \(\exp(L^{0.45})\), the ordinary prime-counting formula in one reduced class has absolute error \(O(X\exp(-c'\sqrt L))\) on the dyadic interval, by the classical zero-free region with the possible exceptional term removed and partial summation. Here and below an omitted \(p_0\) has no effect when there is no exceptional conductor. [Progression PNT with the exceptional character displayed, equation (1.4)](https://arxiv.org/pdf/2003.02201#page=2)

Set
\[
 Q_0=\prod_{p\le Y,\ p\ne p_0}
             p^{\lfloor\log T/\log p\rfloor+1}.
\]
Then \(360360\mid Q_0\) eventually, \(\log Q_0\ll L^{0.43}\), and on \(Q_0\mid n\) the valuation of \(n-k\) equals that of \(k\) at every prime dividing \(Q_0\) for \(1\le k\le T\). Powers of \(p_0\) are treated separately in the divisor estimate below.

Let \(\mathcal B\) consist of endpoints \(Q_0\mid n,\ n-1\) prime, for which no prime in \(\mathcal P=\{Y<p\le Z:p\ne p_0\}\) divides any \(n-h,\ h\in S\). At each \(p\in\mathcal P\), the \(w\) middle labels are distinct modulo \(p\); an early-prime residue may coincide with one. Write \(\nu'_p=\#\{h\bmod p:h\in S,\ h\not\equiv1\bmod p\}\) and
\[
  V=\prod_{p\in\mathcal P}(1-\nu'_p/(p-1)),\qquad
  B_X=\frac{X}{\varphi(Q_0)L}V .
\]
Since \(w/Y\to0\) and \(\sum_{p\in\mathcal P}1/p=O(U)\), \(V\ge\exp(-C_0wU)\). In fact \(|\mathcal B|=(1+o(1))B_X\).

For this last assertion, apply the two adjacent Bonferroni bounds for avoiding all primes in \(\mathcal P\), through consecutive orders \(R,R+1\) with \(R\asymp C_1wU\). For an intersection of \(j\) prime events the main term sums \(\prod\nu'_p\) reduced residue classes modulo \(Q_0\prod p\). Its local density relative to the initial prime progression is \(\prod \nu'_p/(p-1)\). The total number of residue classes in both truncated sums is at most \((3wZ)^{R+2}=\exp(O(L^{0.4}U))\), and all the moduli have logarithm \(O(L^{0.43}+L^{0.4}U)<L^{0.45}\). The progression PNT therefore makes the combined error \(o(B_X)\). For the model main terms the difference of the adjacent bounds is at most \((O(wU))^{R+1}/(R+1)!\). A sufficiently large fixed \(C_1\) makes this \(o(V)\). This proves the count, in particular \(B_X\gg X\exp(-O(L^{0.43}+wU))\).

## A conditional divisor estimate with uniform constants

Fix \(\delta>0\). For every integer \(d\le X^{1-\delta}\) coprime to \(Q_0\), and every residue \(k\bmod d\),
\[
       \#\{n\in\mathcal B:n\equiv k\bmod d\}
         \ll_\delta \frac{B_X}{d}\exp(Cw\,\omega(d)/Y).               \tag{2}
\]
This estimate also applies to a residue that already forces one of the excluded conditions, in which case the count is zero.

Work in \(n\equiv0\bmod Q_0,\ n\equiv k\bmod d\), of length parameter \(N=X/(Q_0d)\ge X^{\delta-o(1)}\). For \(p\in\mathcal P,\ p\nmid d\), exclude the \(1+\nu'_p\) distinct residues comprising the early and middle roots. Let \(V_0(d)=\prod_{p\in\mathcal P,\ p\nmid d}(1-(1+\nu'_p)/p)\). To retain primality at larger primes, take standard one-dimensional upper fundamental-lemma weights \(\lambda_e^+\), supported on squarefree products \(e\le X^{\delta/8}\) of \(Z<p\le X^{c_\delta},\ p\nmid d\), with \(c_\delta>0\) sufficiently small and fixed. The weights majorize avoidance of those primes by \(n-1\), satisfy \(|\lambda_e^+|\le1\), and give
\[
 \sum_e\lambda_e^+/e\ll_\delta (\log Z/L)
                         \prod_{p\mid d,\ p>Z}(1-1/p)^{-1}.
\]
The sieve dimension is bounded by 1 after omitting any primes of \(d\), uniformly in \(d,Z\); the Mertens product supplies the displayed factor. Changing open and closed endpoints only changes an absolute constant. [The upper fundamental lemma and its bounded sieve weights](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

For each such \(e\), impose \(n\equiv1\bmod e\). The \(R,R+1\) Bonferroni bounds used above, this time for ordinary integers and for all \(1+\nu'_p\) roots, give
\[
 \#\{n\equiv0\ (Q_0),\ n\equiv k\ (d),\ n\equiv1\ (e),
       \ n\text{ avoids all specified small roots}\}
       = (N/e)\{V_0(d)+O(V_0(d)L^{-10})\}.
\]
Indeed the CRT rounding error per truncated sum is at most \((3(w+1)Z)^{R+2}=X^{o(1)}\), while \(N/e\ge X^{7\delta/8-o(1)}\). The main-product truncation costs \(e^{-C_2wU}\) with \(C_2\) as large as needed, whereas \(V_0(d)\ge e^{-O(wU)}\). These are two-sided estimates, so signed \(\lambda_e^+\) cause no difficulty. The summed error uses \(\sum|\lambda_e^+|/e\ll L\).

Now
\[
 V_0(1)=V\prod_{p\in\mathcal P}(1-1/p)
        \asymp V\,\frac{\log Y}{\log Z},\qquad
 Q_0/\varphi(Q_0)\asymp\log Y.
\]
Removing \(p\mid d\) inflates \(V_0(d)/V_0(1)\) by at most \(\exp(Cw\,\omega(d)/Y)\), and the extra large-prime product is at most \(\exp(C\omega(d)/Z)\). Substitution proves (2). The calculation retains the thinning caused by all \(w\) middle conditions. Applying a fixed-dimension upper bound with uncontrolled constants at dimension \(w\) would not give (2).

## Truncating an actual divisor moment to the level in (2)

For any fixed \(v>0\) define the nonnegative multiplicative function \(h_v=\tau^v*\mu\), where \(\mu\) is the Möbius function. Thus \(h_v(p^j)=(j+1)^v-j^v\) for \(j\ge1\). For some \(\delta_v>0\) and \(m\le2X\),
\[
            \tau(m)^v\ll_v \sum_{\substack{d\mid m\\d\le X^{1-\delta_v}}}
                              h_v(d).                                  \tag{3}
\]
Give each divisor \(d\mid m\) probability \(h_v(d)/\tau(m)^v\). At \(p^a\Vert m\), the expected deficit \(a-v_p(d)\) equals
\[
        \sum_{j=1}^{a} (j/(a+1))^v \ge a\,2^{-v-1}.
\]
Therefore \(\mathbb E\log d\le(1-2^{-v-1})\log(2X)\). Markov's inequality leaves a fixed positive probability at \(\log d\le (1-2^{-v-2})L\), proving (3) for all sufficiently large \(X\).

For \(k\le T\), the small-prime part of \(n-k\) supported on \(Q_0\) contributes at most \(\tau(k)\). Apply (3) to its complementary cofactor. Every divisor there is coprime to \(Q_0\), so (2) yields
\[
  \sum_{n\in\mathcal B}\tau(n-k)^v
    \ll_v B_X\,\tau(k)^v
       \begin{cases}
          (L/\log Z)^{2^v-1},& k\in S,\\
          (L/\log Y)^{2^v-1},& 1\le k\le T .
       \end{cases}                                                     \tag{4}
\]
The second line applies to all these \(k\). For the first line the remaining primes are \(p>Z\) and possibly \(p_0\); for the second line they are \(p>Y\) and possibly \(p_0\). To check the bound, sum \(h_v(d)\exp(Cw\omega(d)/Y)/d\) over integers supported on the respective sets up to \(2X\), bounding by the Euler product. The linear term is \(e^{Cw/Y}(2^v-1)/p\), quadratic errors are summable, and \((w/Y)U=o(1)\). A single exceptional prime contributes a bounded factor, including its powers. This proves (4) with constants independent of \(X,k\).

## The middle block and all far shifts simultaneously

For \(k\in S\), \(k\asymp L,\ \tau(k)=L^{o(1)}\). Put \(t=1/\log2,\ u=4/5,\ v=\log(t/u)/\log2=0.850694\ldots>0\). Markov in the first line of (4) bounds the failure count at one shift, relative to \(B_X\), by
\[
 L^{u(2^v-1)-v+o(1)}
       = L^{-[t\log(t/u)-t+u]+o(1)}
       = L^{-0.2079994269\ldots+o(1)}.
\]
There are at most \(L^{0.2}\) shifts, so their combined failure count is \(o(B_X)\).

For \(H=C L^\alpha<k\le T\), take \(v=s=2.108046\ldots\), the minimizing moment, and write \(a=2^s-1=\alpha(s-1)\). The elementary bound \(\sum_{m\le x}\tau(m)^s\ll_s x(\log(2x))^a\) and partial summation in the second line of (4) bound the proportion of failures, relative to \(B_X\), by
\[
       \ll_s (L/\log Y)^a H^{1-s}(\log(2H))^a
       \ll_s C^{1-s}.
\]
Here \(\log H/\log Y\) stays bounded for any fixed \(C\); the asymptotic upper constant is independent of that fixed \(C\). Fix \(C\) large enough that this accounts for less than \(B_X/4\) at large \(X\).

Finally for \(k>T\) discard the prime and middle restrictions but keep \(Q_0\mid n\). The uniform progression bound (1) in [the earlier tail note](../../dialectic/tail.md), applicable since \(Q_0=X^{o(1)}\le X^{1/4}\), counts at most
\[
    \ll_s (X/Q_0) L^a T^{1-s}(\log(2T))^a=o(B_X)
\]
failures. The last equality follows from \(\log T=L^{0.22}\gg wU\) and \(V\ge e^{-C_0wU}\). The surviving count is consequently \(\gg B_X\ge X\exp(-L^{0.44})\) for all sufficiently large \(X\). This proves (1).

The construction cannot certify a whole dyadic middle band by the same parameter choice. If its length and shift scale were both \(L^\gamma\), Bonferroni comparison of a raw \(L^\gamma\)-dimensional rough sieve through \(\exp(L^\theta)\) by direct CRT would require \(\theta+\gamma<1\) even before imposing the early prime. Its remaining prime mass would then have coefficient \(u=1-\theta>\gamma\), whereas the threshold has coefficient \(t=\gamma/\log2\). When \(u<t\), the best moment exponent in (4) is \(t\log(t/u)-t+u<\gamma Q(1/\log2)<\gamma\); if \(u\ge t\) the positive-moment optimization gives no saving. Summing the resulting bounds over all \(L^\gamma\) shifts cannot prove that they all pass. A finite witness, or a different way of treating those correlations, is still required.
