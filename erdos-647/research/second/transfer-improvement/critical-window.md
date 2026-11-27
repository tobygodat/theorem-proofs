# A prescribed interval of genuine successes at the critical shift

Put \(V=\log X,\ U=\log V,\ b=e\log 2\). Fix \(0<a_1<a_2<\infty\). There is \(c>0\) such that, in every sufficiently large dyadic interval \((X,2X]\), the following holds. Prescribe any interval \(I\subset[a_1V^b,a_2V^b]\) of at most
\[
                        c V\sqrt U                                      \tag{1}
\]
consecutive shifts. There are \(X^{1-o(1)}\) endpoints satisfying \(4\tau(n-k)\le k+2\) at **every** \(k\in I\). The same endpoints enjoy all the properties of the [fourteen-shift construction](fourteen-power.md). These include the complete test up to \(X^{1/110}\) at the fourteen compulsory shifts, the all-shift smooth test up to \(D_0=\lfloor\exp(V^{10/19})\rfloor\), the previously prescribed block near \(V\), and genuine success at every \(k>V^{\alpha+\epsilon}\). A window of length \(o(V\sqrt U)\) at the critical scale costs a vanishing fraction of that construction. The constant in (1) is independent of the placement of the interval. The square-root cutoff in the new interval follows directly from the full divisor bound, since \(2B_D\le 2\tau\) for every \(D\).

There is also an endpoint improvement in the far-tail statement. Write \(s_*>1\) for the minimizer of \((2^s-1)/(s-1)\), \(\alpha=(2^{s_*}-1)/(s_*-1)\), and \(q_*=1/[2(s_*-1)]\). On the same endpoints one can impose genuine success at every
\[
                       k>C V^\alpha/U^{q_*}                              \tag{2}
\]
for a sufficiently large constant \(C\). Here \(c\) in (1) is taken sufficiently small to accommodate both losses. The low block, the critical window and the far tail still leave unchecked shifts.

## Distribution available on the constructed endpoints

Use \(Q_0,E,F,b_E,P_F,\Gamma\) from the [multiscale construction](multiscale.md) with the parameters of the [fourteen-shift result](fourteen-power.md). Put \(L_0=\log D_0\) and \(z_*=X^{1/110}\). Write \(J\) for the fourteen compulsory shifts, \(W_* =\prod_{D_0<p\le z_*}(1-14/p)\), \(B=b_EP_FW_*\), and let \(\mathcal C\) be the actual event \(EF\) plus avoidance of all fourteen roots up to \(z_*\) above \(D_0\). Probabilities \(\Pr_X\) are conditional on the base progression in \((X,2X]\). The cited construction gives \(\Pr_X(\mathcal C)\ge 0.98 B\). Its additional conditions delete \(o(B)\) before requiring the present improvements. Take the previous parameter in \(K_0=L_0^a\) sufficiently large that \(K_0>2V^5\). In particular the small-prime base part \(g_k\) is fully prescribed for \(k\le V^5\). The bound \(B=X^{-o(1)}\) includes the cost of the multiscale conditions.

For any \([0,1]\)-valued test \(G\) on the capped valuations at one additional label, and any \(\sigma<1\), the external comparison is [equation (1) of the fourteen-shift proof](fourteen-power.md#external-level-on-ordinary-integers). In particular a sum supported on moduli \(q\le X^\sigma\) above \(D_0\), with absolute coefficient at each residue and total multiplicity at each \(q\) majorized by one fixed divisor function \(\tau_l(q)\), can use densities \(b_EP_F\mathbb E_*[G\mid EF]/q\). The total error is \(o(b_E e^{-4\Gamma})\); fixed polynomial factors in \(V\) can be absorbed by using the stronger ranks in the proof. We use \(\mathbb E_*,\Pr_*\) only in this explicit finite residue model. All divisor counts below refer to integers in the actual interval.

We can discard, at a total cost \(o(B)\), every endpoint with \(p^2\mid n-k\) for some \(p>D_0\) and \(1\le k\le V^5\). For \(D_0<p\le X^{1/4}\) use the external comparison on \(p^2\), dropping the external fourteen-root condition, and \(\sum_{p>D_0}p^{-2}\ll1/D_0\). For larger \(p\) ordinary counts over the whole interval are \(O(X^{3/4}+\sqrt{2X})\) per label. Dividing by the size of the base progression gives \(X^{-1/4+o(1)}\). Both bounds permit summing over \(V^5\) labels. Remove also the cap overflows already estimated in the multiscale proof. Write \(\mathcal C'\) for the remaining event. For a target label \(k\) the exterior part \(v=(n-k)_{>D_0}\) is squarefree on \(\mathcal C'\).

## A local bound on the exterior number of prime factors

Fix \(s>0\), let \(\rho=2^s\) and \(N=(V/L_0)^{\rho-1}\). For every \(j\ge0\), \(\max J<k\le V^5\), uniformly for the extra test \(G\),
\[
 \mathbb E_X[\mathbf1_{\mathcal C'}G\,\rho^{\omega(v)}
                         \mathbf1_{\omega(v)=j}]
 \ \ll_s B\,\mathbb E_*[G\mid EF] N/\sqrt U
              +O_s(b_Ee^{-3\Gamma}).                                  \tag{3}
\]
A single fixed prime cutoff gives an inconvenient loss from the remaining large prime factors. A sequence of cutoffs removes that loss while keeping every congruence inside the available level.

First record two uniform upper bounds used in the proof. A multiplicative weight of the form \(f(m)=\prod_{p\mid m}f_p\) below has \(1\le f_p\le e\rho\). Put \(h=f*\mu_{\rm Mob}\). It is supported on squarefree products, with \(h(p)=f_p-1\). Under the distribution on divisors with point mass \(h(d)/f(m)\), each \(p\mid m\) is selected with probability \(1-1/f_p\). Hence \(\mathbb E\log d\le(1-1/(e\rho))\log m\). For \(m\le 2X\) and suitable fixed \(\xi>0\), Markov gives
\[
              f(m)\ll_s\sum_{d\mid m,\ d\le X^{1-\xi}} h(d).          \tag{4}
\]
For example \(\xi=1/(4e\rho)\) works for large \(X\).

Fix \(c_0<\xi/4\) and choose a sufficiently small constant \(0<\eta<1/110\) with \(200\eta<\xi/4\). In upper bounds enforce the fourteen early roots only through \(X^\eta\). When \(D_0<p\le z\le X^\eta\) one can additionally forbid the tested root \(k\bmod p\), apart from primes dividing a prescribed \(m_0\mid n-k\). All roots are distinct, since \(D_0>V^5+\max J\). For a fixed \(m_0\) omit all primes dividing \(m_0\) from both sets of exclusions. The resulting local product is
\[
                \ll_s W_*\frac{L_0}{\log z}.                         \tag{5}
\]
The inflation at the omitted primes is \(\exp(O(\omega(m_0)/D_0))=1+o(1)\) for \(m_0\le2X\). The fourteen-root products at heights \(X^\eta\) and \(z_*\) have bounded ratio. At the other primes the extra local ratio is at most \(1-1/p\).

To realize (5) on the actual integers, partition \((D_0,X^\eta]\) into the intervals with upper endpoints \((X^\eta)^{2^{-i}}\). Use upper Bonferroni polynomials through even rank \(80+2i\). The hit mean in each block is at most \(15(\log2+o(1))<11\), and its avoidance probability exceeds \(e^{-12}\). The product of the upper bounds is at most a fixed multiple of the desired product in the model, by the summability of \(e^{12}(11e/(81+2i))^{81+2i}\). Its moduli are at most \(X^{164\eta}\). For \(m_0\le X^{1-\xi/2}\) the combined modulus remains below \(X^{1-\xi/4}\). Omitting the tested root altogether gives the bound \(O_s(W_*)\) with the same support. In applications we sum over \(m_0\); factorizations of a combined modulus, weights bounded at each prime, and choices among at most fifteen roots are all dominated by a fixed divisor function. The external comparison above therefore applies with a *total* arithmetic error \(o(b_Ee^{-4\Gamma})\) for each such sum.

Take a fixed \(u_0>2/\eta\), let \(u_i=2^i u_0\), \(z_i=X^{1/u_i}\), and stop at the least \(J_1\) with \(u_{J_1}\ge (3/c_0)\log U\). For large \(X\) every \(z_i>D_0\). On \(\mathcal C'\) put \(A_i=\prod_{D_0<p\le z_i,\ p\mid v}p\), and partition by the first \(i\) for which \(A_i\le X^{c_0}\). On layer zero use \(f_p=\rho\) and factor \(1\). On layer \(i\ge1\), the preceding product exceeds \(X^{c_0}\), so
\[
 \rho^{\omega(v)}\le e^{-c_0u_{i-1}} f(v),\qquad
 f_p=\begin{cases}\rho p^{1/\log z_{i-1}},&p\le z_{i-1},\\
                   \rho,&p>z_{i-1}.\end{cases}                         \tag{6}
\]
The logarithmic cost of this tilt in each Euler product is \(O_s(1)\), since \(\sum_{p\le z}(p^{1/\log z}-1)/p\ll 1\). This follows by \(e^t-1\ll t\) for \(0\le t\le1\) and \(\sum_{p\le z}\log(p)/p\ll\log z\).

Write \(v=A_i T_i\). Since \(A_i\le X^{c_0}\), applying (4) to \(T_i\) gives \(m_0=A_i d\le X^{1-\xi/2}\) for each retained \(d\mid T_i\). Specifying this divisibility and forbidding the additional tested root up to \(z_i\) away from \(m_0\) includes the original endpoints. The positivity of all weights permits enlarging the resulting sums. The \(d\)-weights satisfy
\[
   \sum_{P^-(d)>z_i,\ d\le2X}h(d)/d\ll_s u_i^{\rho-1}.
\]
At fixed \(a=\omega(A_i)\), expansion of the prime sums gives
\[
 \sum_{A_i}\frac{f(A_i)}{A_i}\le\frac{M_i^a}{a!}
   \ll_s \frac{e^{M_i}}{\sqrt U},\qquad
 M_i=\sum_{D_0<p\le z_i}\frac{f_p}{p}
    =\rho\log\frac{\log z_i}{L_0}+O_s(1)\asymp_s U.
\]
The peak bound follows from Stirling, uniformly in \(a\). Here \(\log u_i=O(\log\log U)\), and the power \(10/19\) in \(L_0\) is strictly less than one. The requirement \(\omega(v)=j\) permits at most \(u_i+2\) choices of \(a\), because \(P^-(T_i)>z_i\) and \(v\le2X\). Multiplying (5) and the last two bounds uses
\[
        (L_0/\log z_i) e^{M_i}u_i^{\rho-1}\ll_s N.
\]
The factor in (6) makes \(u_0+2+\sum_{i\ge1}(u_i+2)e^{-c_0u_{i-1}}\) finite with a constant independent of \(X\). There is one remaining case \(A_{J_1}>X^{c_0}\). Apply (6) with the last cutoff, then (4) to the whole \(v\) and the fourteen-root sieve without the tested root. The Euler product is \(O_s(N)\); the factor \(e^{-c_0u_{J_1}}\le U^{-3}\) more than supplies the required square root. Only \(O(\log\log U)\) levels and \(O(\log U)\) possible \(a\)'s per level enter the arithmetic comparison. This proves (3).

## Recovering the full count and summing the shifts

Let \(q_k\) be the capped smooth divisor count at the label, including the fixed base part. On \(\mathcal C'\), \(\tau(n-k)=q_k 2^{\omega(v)}\). Uniformly for \(\max J<k\le V^5\) the preceding estimate gives
\[
 \Pr_X(\mathcal C',\ 4\tau(n-k)>k+2)
 \ll_s \frac{B}{\sqrt U}\,k^{-s}N\,\mathbb E_*[q_k^s\mid EF]
                          +O_s(b_E e^{-2\Gamma}).                     \tag{7}
\]
For details, use as the test \(G\) the indicator of a bin \(2^i\le q_k<2^{i+1}\) with \(2^i\le k\). The implied failure requires \(2^{\omega(v)}>k/(8\cdot2^i)\). Sum (3) with geometric weights \(\rho^{-j}\) over these integers \(j\); the sum is \(O_s((2^i/k)^s)\), including a threshold below one. Summing the main terms over bins produces \(k^{-s}\mathbb E_*[q_k^s\mid EF]\). Group larger bins into \(q_k>k\), using the upper fourteen-root sieve without a tested root and Markov in the model. The missing factor \(N/\sqrt U\) tends to infinity. Adding the resulting errors over \(O(\log k)\) bins is harmless.

The moment needed here keeps the lower endpoint of the random primes. With \(w\) the base-prime cutoff, \(\log w\asymp U\),
\[
   \mathbb E_*[q_k^s\mid EF]
        \ll_s \tau(g_k)^s(L_0/\log w)^{\rho-1}.                     \tag{8}
\]
Indeed the middle primes contribute a bounded fixed moment, while the primes \(p>2K_0\) have conditional hit probability modulo \(p^j\) at most \(1/((p-K_0)p^{j-1})\), even after other rows are specified. The local moment is bounded by \(1+(\rho-1)/p+O_s((K_0+1)/p^2)\); iteration and the bounded sum of these error terms give (8). The fixed small-prime factor has no free lifts in the range considered. This proof also covers labels inside the older prescribed block.

On any interval \(I'\subset[H,3H]\) of length \(r\) with \(H^{1/3+\epsilon_1}\le r\le H\), where \(\epsilon_1>0\) is fixed, the profile satisfies
\[
                    \sum_{k\in I'}\tau(g_k)^s
                       \ll_{s,\epsilon_1} r(\log H)^{\rho-1}.         \tag{9}
\]
On the zero-centered progression this is Shiu's theorem applied to \(\tau(k)^s\). On branch 120, the only different prime coordinates are 2 and 5. Use \(\tau(g_k)^s\le\tau(k_{>5}^{\{2,5\}})^s(1+v_2(k+8))^s(1+v_5(k+30))^s\), where the first factor is the divisor count of \(k\) with its 2- and 5-parts removed. Expand each of the last two factors by positive differences in the valuation, and group by the modulus \(m=2^i5^j\). For \(m\le r^{1/2}\), strip the common gcd of the prescribed residue and \(m\), which divides 40, then apply Shiu in the reduced coprime progression to the multiplicative function counting only primes other than 2 and 5. Its prime values away from 2 and 5 equal \(\rho\), it is at most \(\tau(n)^s\ll_{s,\epsilon} n^\epsilon\), and the prime-power bound is \(2^{sh}\) at exponent \(h\). One can use the progression parameters \(\alpha'=1/4,\ \beta'=1/3\). The sum of the resulting local weights converges since \(\sum_{i,j}(1+i)^s(1+j)^s/\phi(2^i5^j)<\infty\). For \(m>r^{1/2}\), one prime power exceeds \(r^{1/4}\). All affected labels therefore belong to at most \(O(r^{3/4}+1)\) integers in the interval, using the first such power of 2 or 5; each entire summand before expansion is \(H^{o(1)}\). This proves (9). [Shiu, Theorem 1](https://doi.org/10.1515/crll.1980.313.161) · [Pollack, statement of Shiu's theorem](https://www.pollack-math.net/brunmultiplicative4.pdf)

Take \(s=1/\log2\) at the critical interval, so \(\rho=e\) and \(bs=e\). Enlarge a shorter interval to length \(cV\sqrt U\), with a fixed enlargement of the permitted enclosing band if necessary. It satisfies (9) since \(1/b>1/2\). By (7)–(9) the relative loss is at most a constant times
\[
   (V\sqrt U)^{-1}|I|,
\]
since the moment factors combine into \((V/\log w)^{e-1}\), and \(\log H\asymp U\) for \(H\asymp V^b\). For the vanishing-fraction version, an interval shorter than \(H^{0.45}\) can first be enlarged to that length, which is \(o(V\sqrt U)\). Take \(c\) sufficiently small.

For the tail take \(s=s_*\), sum (7) on dyadic intervals up to \(V^5\), and put \(H=C V^\alpha/U^{q_*}\). Equations (8)–(9) bound the relative loss by
\[
  \ll V^{2^s-1}H^{1-s}/\sqrt U\ll C^{1-s}.
\]
All shifts above \(V^5\) already pass except on an \(o(B)\) subset. Choosing \(C\) large and combining with the lower count for \(\mathcal C\) proves (1) and (2) on the same actual endpoints.
