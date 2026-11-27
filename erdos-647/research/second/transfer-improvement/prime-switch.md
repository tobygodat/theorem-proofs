# The second cofactor has at most two prime factors on the globally filtered prime family

On the [good prime scales](prime-transfer.md), with \(D=\lfloor\exp((\log X)^\delta)\rfloor\) for any fixed \(0<\delta<1/2\), there are \(X^{1-o(1)}\) endpoints satisfying the all-shift smooth test, with \(n-1\) prime and \(v=(n-2)/2\) squarefree with **at most two prime factors, each exceeding \(X^{1/8}\)**. At \(\delta=0.49\) they can satisfy the same growing genuine window and far-shift conclusions as in the [three-factor construction](power-window.md). The new point in using Chen's switch on this rare set is that the two different small-prime models have exactly the same mass on its critical event. The switching calculation below uses no numerical sieve differential equations. [Classical switching inequality in this progression](../chen/README.md)

Let \(a=1/8,\ b=1/3,\ \theta=499/1000\). Write \(z=X^a,\ y=X^b\), \(P_*=\Pr_*(EF)\) and \(W(z)=\prod_{D<p\le z}(1-1/(p-1))\sim L/(a\log X)\) as in the [prime transfer](prime-transfer.md). Counts below are normalized by \(N_0=\Pi_X/\phi(Q_0)\). For squarefree \(v<X\) with \(P^-(v)>z\), give it weight 1 less half the number of its prime factors in \((z,y)\). If \(\Omega(v)\ge4\), at least two such factors occur since \(zy^3>X\). If \(\Omega(v)=3\), any positive excess over the desired indicator requires exactly one prime in \((z,y)\), since three primes at least \(y\) would give \(v\ge X\). Those remaining triples carry weight \(1/2\). Large prime squares cost \(O(X/z+\sqrt X)\) in unnormalized counts. Consequently a lower bound is the primary weighted count minus one half the upper count for
\[
    m=p_1p_2p_3\in((X-2)/2,X-1],\quad z<p_1<y\le p_2\le p_3,
    \quad n=2m+2,\quad 2m+1\text{ prime},\quad EF .                \tag{1}
\]
Retain the base progression throughout.

## Distribution of the switched products

In exponent coordinates \(u=\log p_1/\log X,v'=\log p_2/\log X\), the region in (1) lies in
\[
 a\le u\le b,\qquad b\le v'\le(1-u)/2 .
\]
Cover this fixed compact region by a finite disjoint union of outer rectangles with arbitrarily small excess area. Choose sides with \(u\in[a,b]\), \(v'\ge b\). Count all ordered triples with \((u,v')\) in these rectangles, imposing only the product interval on \(p_3\). This majorizes (1). Repetitions or ties can be kept. With sufficiently fine rectangles every \(p_3\gg X^{0.30}\) and \(p_1p_2\ll X^{0.70}\). The multiplicity \(A_X(m)\) at each \(m\) is at most six. By the ordinary prime number theorem across the dyadic third-prime interval, then summation over the first two primes, its total mass is
\[
 M_X=\frac{X/2}{\log X}(I+O(\omega)+o(1)),\qquad
 I=\int_a^b\frac{\log((1-u-b)/b)}{u(1-u)}\,du.                     \tag{2}
\]
Here \(\omega\) is the excess area with an absolute factor. The integrand before integration in \(v'\) is \(1/[uv'(1-u-v')]\), continuous and bounded on the covered region. The rectangles are fixed before taking \(X\) large.

On the same good scales as the prime transfer, for every fixed \(\sigma<1/2\) the switched sequence has
\[
 \sum_{q\le X^\sigma}\max_{(r,q)=1}
 \left|\sum_{m=r\bmod q}A_X(m)-M_X/\phi(q)\right|
      \ll X e^{-c_\sigma\sqrt{\log X}} .                            \tag{3}
\]
For the principal character replacement, a missing term has some \(p\mid q\) dividing a triple, with \(p\ge X^a\). Since \(A_X(m)\le6\), the summed error is \(\ll X(\log X)^{O(1)}\sum_{p\ge X^a}p^{-2}\). For nonprincipal characters write \(q=hr\), where \(r\) is the primitive conductor. The sum is bounded by
\[
 \sum_{h\le X^\sigma}\frac1{\phi(h)}
 \sum_{1<r\le X^\sigma/h}\frac1{\phi(r)}
 \sum_{\chi\ (r)}^*\left|\sum_{(m,h)=1} A_X(m)\chi(m)\right| .
\]
The imprimitive restriction \((m,h)=1\) stays inside the sum. For \(r\le R_0=\exp(c_0\sqrt{\log X})\) on the good scales, sum first over \(p_3\) for each fixed \(k=p_1p_2\) coprime to \(h\). The classical nonprincipal prime estimate uniformly for dyadic third-prime intervals of size at least \(X^{0.30}\) is \(O((X/k)e^{-c_1\sqrt{\log X}})\). Excluding the primes dividing \(h\) adds only \(O(\log X)\) per \(k\). Every fixed \(k\) has at most two ordered representations here. Take \(c_0\) small compared with \(c_1\), as in the prime transfer. Summing the small conductors preserves an exponential saving.

For primitive conductors \(R<r\le2R\), \(R\ge R_0\), take dyadic ranges of \(k=p_1p_2\) and \(p_3\), with lengths of order \(K_1,N_1\) and \(K_1N_1\asymp X\). Apply the bilinear multiplicative large sieve with a running product endpoint, using the difference of its two endpoint estimates. The weights in either variable include the restriction of being coprime to the fixed \(h\), and their squared norms are \(O(K_1),O(N_1)\). The first variable counts representations from one rectangle. Its weights are bounded. After dividing the large sieve by \(R\), the dyadic contribution is
\[
 \ll (\log X)^{O(1)}
 \left(X/R+X/\sqrt{K_1}+X/\sqrt{N_1}+R\sqrt X\right).
\]
Both lengths are at least a fixed power of \(X\), and \(R\le X^\sigma\). Summing over dyadic boxes and \(\sum_h1/\phi(h)\ll\log X\) proves (3). Cauchy–Schwarz and the trivial bound \(O(X/\phi(q))\) from \(A_X(m)\le6\) permit an additional fixed \(\tau_l(q)\) weight, as in the prime transfer. [Bilinear sieve with the partial product endpoint, Sedunova, Lemma 1.8](https://www.numdam.org/item/JTNB_2019__31_3_635_0.pdf#page=7)

## Equality of the conditioned masses and the positive constant

The base class for \(m\) has modulus \(Q_0/2\), with \(\phi(Q_0/2)=\phi(Q_0)/2\). Its residue \((n_0-2)/2\) is reduced because the center at 2 gives an odd residue, the center at 5 gives \(-16\bmod5\), and the other odd primes give \(-1\bmod p\). At every \(p\le D\) all triple factors exceed \(p\), so (3) induces the uniform measure on \(m\)-units. In terms of \(n=2m+2\), above the base primes this excludes \(n=2\bmod p\). The primary prime model excludes \(n=1\bmod p\). But \(EF\) itself forbids **both residues at every such prime** by requesting no hit at either early label in the entire middle and high prime ranges. Every allowed class at \(p^e\) has weight \(1/\phi(p^e)\) in both models. The free base lifts also coincide, including at 2 after the single power of 2 is removed from the modulus. Thus \(\Pr_{*,\mathrm{switch}}(EF)=P_*\) exactly. The Bonferroni upper/lower and weighted external progression comparison in the [prime transfer](prime-transfer.md) apply to (3) with exclusions 1 and 2 interchanged throughout. In the high-row bound the single forced zero label is now label 2, which gives the same estimates.

By (2), \((M_X/\phi(Q_0/2))/N_0=I+O(\omega)+o(1)\), since the half-length of the product interval cancels the totient ratio. In (1), upper-sift \(2m+1\) by primes \(D<p\le z_1=X^{\theta/2}\) at level \(X^\theta\). Each selected prime requires one reduced residue of \(m\), with local density \(1/(p-1)\). The linear upper sieve has \(F(2)=e^\gamma\) and \(W(z_1)/W(z)\to 2a/\theta\). The primary lower sieve at \(\theta/a\) and upper sieves at \((\theta-u)/a\) give the same terms as in the three-factor proof, this time with weight \(1/2\) on \((z,y)\). Combining all estimates yields at least
\[
   P_* W(z)\,a e^\gamma
   \left(C-O(\omega)-o(1)\right),\qquad
   \theta C=2\log(\theta/a-1)-\log(b/a)
                 -\log((\theta-a)/(\theta-b))-I .                   \tag{4}
\]
Indeed \(2<\theta/a<4\) and \(1<(\theta-b)/a<(\theta-a)/a<3\), so the tabulated expressions used for \(f,F\) are exact elementary logarithms. The integrand of \(I\) is decreasing and nonnegative on \([a,b]\), since its numerator decreases and its denominator increases. A left Riemann sum with 100 intervals and rational enclosures for the logarithms gives \(\theta C>0.025\). Its numerical value is about \(0.03369\). Take the outer rectangles sufficiently fine that the error is smaller than half this margin. [Exact positivity check](verify.py)

Square factors and the failure of the global smooth or far-shift conclusions have cost \(o(P_*W(z))\). At \(\delta=.49\), the upper-sieve estimate for failures in the true growing window applies with \(z=X^{1/8}\) because the sieve level \(X^{0.225}\) still exceeds \(z\), and \(W(X^{1/8})\asymp L/\log X\). Subtracting these errors from (4) proves the theorem. Shift 2 in the original problem requires \(v\) to be prime. The remaining permitted alternative is a product of two distinct primes.

## All compulsory cofactors and a longer genuine window on these same endpoints

The construction also gives the following simultaneous version. At \(\delta=0.49\), for arbitrarily large \(X\) there are \(X^{1-o(1)}\) endpoints satisfying the global smooth test and the following additional conditions.

* \(n-1\) is prime and \((n-2)/2\) is squarefree with at most two prime factors, each exceeding \(X^{1/8}\).
* Each of the other twelve compulsory cofactors \((n-j)/A(j)\) has no prime factor at most \(X^{1/250000}\).
* All \(\lfloor(\log X)^{0.46}\rfloor\) consecutive shifts starting at \(\lceil\log X\rceil\), and every shift \((\log X)^{\alpha+\epsilon}<k<n\), satisfy \(4\tau(n-k)\le k+2\). Here \(\epsilon>0\) is fixed and \(\alpha=2.988206\ldots\) is as in the [ordinary endpoint calculation](fourteen-power.md).

First take the early exponent \(b_0=0.96\) in the prime transfer, so \(H=L^{0.96}\gg V^{0.46}\), with \(V=\log X\). Include the additional specified window \(S\) in the middle and high no-hit conditions and increase the low cutoff to \(4H+64\). This costs at most \(O((H+|S|)\log L)=o(\Gamma)\) in the logarithm of the model probability. In the high rows the window is contained in the first \(K\) labels. The new window members are early-type no-hit events in the Bonferroni comparison. They add at most \(|S|\) to the failure mean. In middle rows count distinct residues and use \(p>2(H+|S|)\). Every model and mean-value estimate in the prime transfer persists, and \((n-k)_{\le D}=g_k\) on \(EF\) at \(k\in S\). The model masses in the primary and switched sequences still coincide, since the extra restrictions are identical.

Set \(z_0=X^{1/250000}\). In the small external interval \(D<p\le z_0\) impose roughness at **all fourteen** roots. In the primary model root 1 is already forbidden, leaving 13 allowed residues to exclude. In the switched model root 2 is already forbidden, leaving 13 also. Every factor of any switched product exceeds \(z_0\). Thus the local product in both is
\[
             W_{13}=\prod_{D<p\le z_0}(1-13/(p-1))\asymp (L/V)^{13}.
\]
Use the elementary block sieve from [the fourteen-root calculation](fourteen-power.md) at level \(z_0^{106}\). The total expected hit count per logarithmic block is \(\le13(\log 2+o(1))<10\) and the relative model difference of upper and lower weights is \(<10^{-6}\). The numerical bound there applies equally with denominator \(p-1\). For the large external primes start each primary or switched linear sieve at \(p>z_0\). Product lower/upper weights for the disjoint two layers are controlled pointwise by
\[
   AB\ge U_A L_B-(U_A-L_A)U_B,\qquad AB\le U_AU_B,
\]
where \(A\) is small-prime avoidance and \(B\) is the appropriate large-prime avoidance. Every combined external modulus has size at most \(X^{0.499+106/250000}<X^{1/2}\), and each has fixed divisor-function weight up to a logarithmic factor, so both mean-value comparisons apply. For the penalty term the distinguished \(p\in(z,y)\) is already included in the large-prime level, as before.

Scale (4) by replacing \(W(z)\) with \(W_{13}W(z_0,z)\), where \(W(z_0,t)=\prod_{z_0<p\le t}(1-1/(p-1))\). The ratio \(W(z_0,z_1)/W(z_0,z)\to2a/\theta\) in the switch is unchanged. To bound the relative perturbation, observe that all linear \(F,f\) values in use have absolute value below 4, \(\tfrac12\int_a^b dt/t<1\), and \(I<1\), so its loss is below \(10^{-4}\) in units of \(P_*W_{13}W(z_0,z)\). Equation (4) before this perturbation has positive margin at least \(ae^\gamma(0.025/\theta)>0.006\) as the rectangle excess tends to zero. Since \(W(z_0,z)\) tends to a fixed positive constant, the result is a positive constant times \(P_* (L/V)^{13}\). In particular the global smooth-test error can be made negligible by taking the transfer parameters with any fixed required polynomial saving.

For full divisor moments on this thinner population use an ordinary-integer upper bound at external level \(X^{1-\xi}\), any fixed \(\xi>0\). On the base progression write \(b_1=\prod_{y_0<p\le D}(1-1/p)\asymp(\log y_0)/L\), where \(y_0=4H+64\) is the low cutoff. On ordinary rows the event \(EF\) itself avoids residue 1 everywhere above \(y_0\). Thus its mass is \(b_1P_*\), and given \(EF\) the entire small-prime law is precisely the prime law. For one extra bounded test of capped valuations and external residue of modulus \(d\), the comparison has main term \(b_1P_*\mathbb E_*[G_k\mid EF]/d\) on the ordinary base progression. Its divisor-weighted errors sum to \(o(e^{-4\Gamma})\) through every level \(X^{1-\xi}\). In detail, one may include root 1 at every prime explicitly in the mark comparison, adding one label, or simply run the ordinary conditioned middle/high calculation with root 1 among both no-hit tests. The model factorial bounds remain valid. Each fixed-class CRT term has error \(O(Q_0/X)\). The number of terms for ordinary interval transfer is at most \(\exp(O(\Gamma^2\log L))=X^{o(1)}\). Summing over \(d\) then costs only \(X^{-\xi+o(1)}\) in rounding and a fixed log power on model errors.

Use (2) for the external divisor moment, and upper-sift all fourteen ordinary roots to \(X^{\eta'}\) with \(0<\eta'<\min(1/250000,\xi_s/212)\), omitting primes dividing the external divisor. The [proof of the conditional moment estimate](fourteen-power.md#the-full-divisor-count-in-the-prescribed-interval-and-the-far-tail) then applies. The external density in the ordinary upper bound is \(\asymp (L/V)^{14}\). Converting back from the ordinary base progression count to the prime normalization multiplies by \(O(V/\log y_0)\), since \(Q_0/\phi(Q_0)\asymp\log y_0\). Multiplication by \(b_1\) thus gives exactly the scale \(P_*(L/V)^{13}\) of the switched lower bound. This upper bound required only the necessary prime-avoidance conditions outside \(D\).

At the prescribed window, take \(s=3/2\). The relative loss per shift is at most \(V^{-3/2+0.51(2^{3/2}-1)+o(1)}=V^{-0.5675\ldots+o(1)}\), and there are \(V^{0.46}\) shifts. At all remaining \(V^{\alpha+\epsilon}<k\le T\), the same upper bound retains the factor \(\mathbb E_*[G_k\mid EF]\ll_s k^{-s+o(1)}L^{2^s-1}\), so some fixed \(s>1\) gives vanishing total relative loss after summation. The estimate for \(k>T\) and the removal of the caps already cost \(o(P_*(L/V)^{13})\). This proves the strengthened simultaneous assertion.
