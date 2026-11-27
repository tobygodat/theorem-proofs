# Locating a divisor-sieve survivor at height exp(C (log D)²)

Let \(B_D(m)\) count the positive divisors of \(m\) up to \(D\). Let \(s(D)\) be the least positive representative satisfying the complete periodic inequalities of the [square-root criterion](full-divisor-period.md). There is an absolute \(C\) such that for all sufficiently large \(D\),
\[
 s(D)\le \exp\!\big(C(\log D)^2\big).                                      \tag{1}
\]
In fact at \(X=\exp(C_0(\log D)^2)\), for a sufficiently large fixed \(C_0\), there are \(X^{1-o(1)}\) integers in \((X,2X]\) satisfying
\[
 2\tau((n-k)_{\le D})\le k+2\qquad(1\le k<n).                             \tag{2}
\]
Here \(m_{\le D}\) retains the full powers of the primes \(p\le D\) dividing \(m>0\). Each divisor counted by \(B_D\) divides \(m_{\le D}\). At \(k\ge n\), \(2B_D(n-k)\le 2D<k+2\), which proves (1) from (2). The witness criterion needs \(s(D)<(D+1)^2\) at one \(D\ge16\).

## The probability to be transferred

Write \(L=\log D,\ w=\lfloor L^{19/10}\rfloor,\ K=\lfloor L^4\rfloor,\ H=\lfloor L^{9/10}\rfloor\). Use \(n\equiv0\bmod Q\), where \(Q=\prod_{p\le w}p^{b_p}\) and \(b_p=1+\lfloor\log(K+30)/\log p\rfloor\). Thus \(\log Q=O(w)=o(L^2)\). Put \(\Gamma=C_3L,\ T=\lceil e^\Gamma\rceil,\ e_p=\lfloor 6\Gamma/\log p\rfloor\). In the finite probability space each coordinate \(n\bmod p^{e_p}\) is independent, subject to the base class. A valuation at \(p\) is capped at \(e_p\).

For each \(p>w\), designate the labels \(1\le k\le K\) with \(2k<p\). For each label let \(U_k\) count divisors using only these designated primes, with the caps above. Set \(I_k=1\) if at least one such prime hits \(k\le H\), or if
\[
 2\tau(k)U_k L^{\mathbf1_{k>w/2}/20}>k+2\quad (H<k\le K).
\]
Write \(F=\{\sum I_k=0\}\). The estimates in the [progression calculation](transfer.md#the-logarithmic-factors-at-the-square-root-scale) apply unchanged with this \(w\). In particular \(\mathbb P_*(F)\ge e^{-C_1L}\) and \(\sum_k\mathbb P_*(I_k=1)\le C_2L\). In the only exponent calculation depending on \(w\), the sum of the contributions for \(k>w/2\) is at most \(L^{2^{3/2}-1+3/40-19/20+o(1)}=o(L)\). Take \(C_3>C_1+5\). Conditioned on \(F\), with probability \(1-o(1)\) the omitted divisor factors are at most \(L^{1/20}\) at every \(w/2<k\le K\), and all the capped inequalities hold for \(K<k\le T\). These are union bounds for one-label exceptions on the same successful prefix.

It suffices, for each fixed \(A>0\), to compare \(\mathbb P(FG)\) on ordinary integers and in the finite space with absolute error \(O(e^{-AL})\). Here \(0\le G\le1\) may be an arbitrary test on the capped valuations of **one** extra label \(a\le T\), or \(G=1\). The constants below and \(C_0\) may depend on \(A,C_3\). We use the convention \(\mathbb P(FG)=\mathbb E[\mathbf1_F G]\).

## Comparing an exact partial specification

Suppose at most \(R+1\) labels are being examined, \(R=\lceil c_R L\rceil\). An examination of a prefix label records its valuations at its designated primes in increasing prime order. For the extra label it records all primes \(p>w\). It may finish partway through the last label. First fix the free low-prime digits of the extra label that affect its valuation. Only \(p^{b_p}\mid a\) can require such digits. There are at most \((\log T)/\log(K+30)\) such primes. The additional modulus \(q_0\) and number of possible choices are each \(\exp(O(L^2/\log L))\).

For the examined high-prime marks put \(q=\prod p^{v_p}\), where \(v_p\) is the greatest observed valuation at \(p\), or zero if none was observed. Fix a constant \(B\). For \(\log q\le B L^2+6\Gamma\) each consistent specification gives a base class modulo \(Qq_0q\). At every examined prime it excludes \(\rho_p\le R+1\) residue classes of the remaining free digit modulo \(p\). Indeed, when \(v_p>0\) a label attaining it specifies the residue modulo \(p^{v_p}\). Valuations smaller than \(v_p\) are settled by that residue. Each other examined label congruent to it must have valuation \(v_p\), excluding one digit if \(v_p<e_p\). At \(v_p=0\) one simply excludes each observed zero-valuation label. The resulting model probability is exactly
\[
       (q_0q)^{-1}\prod_{p>w}(1-\rho_p/p).
\]
The base \(Q\) is already conditioned upon.

For every fixed \(A_1\) the actual probability of each such specification is its model probability times \(1+O(e^{-A_1L})\), up to **additive** \(O(Q e^{C_h L^2}/X)\) for an absolute constant depending on \(A_1,c_R\). To see this group the primes according to
\(L/2^{i+1}<\log p\le L/2^i\), stopping at \(w\). There are \(O(\log L)\) groups. In each, \(\sum\rho_p/p=O(R+1)\) by Mertens' bound, and its no-hit probability is at least \(e^{-O(R+1)}\) since \(w\gg R\). Use adjacent even and odd Bonferroni polynomials \(V_i^+,V_i^-\) through \(h\) and \(h+1\), where \(h\) is even and \(h\asymp C_h' L\). The expected gap is at most \((e\sum\rho_p/p/(h+1))^{h+1}\). Choosing \(C_h'\) large makes this less than the group probability times \(e^{-2A_1L}\). For all groups use the pointwise upper bound \(\prod V_i^+\) and the lower bound \(\prod V_i^+-\sum_i(V_i^+-V_i^-)\prod_{j\ne i}V_j^+\). Positivity of the upper polynomials and telescoping justify the bounds. In the model the group expectations multiply, so the relative error over all groups is \(O(e^{-A_1 L})\). Each arithmetic monomial specifies one progression after expanding its excluded digits. There are \(\exp(O(h\sum_i (1+L/2^i+\log(R+2))))=\exp(O_{h/L}(L^2))\) terms counting coefficients absolutely, including the sum of lower-bound polynomials. Their count on the interval differs from its expected count by at most one each, plus the harmless normalization error from the size of the base progression. This proves the stated comparison.

The total number of specifications that will be queried is \(\exp(O_{B,c_R,C_3}(L^2))\). There are at most \(K^{R+1}\) label lists and \(D+1\) positions of the last prime. Apart from the free low digits, a specification is determined by \(q\) and a choice of a label attaining the maximum at each prime divisor. Given that label, all valuations examined at that prime are determined, including all ties. There are at most \((R+1)^{\omega(q)}\le q\) choices at large \(L\), since all primes involved exceed \(w\). Summing over \(q\le e^{BL^2+6\Gamma}\) gives the assertion. Thus all the additive errors together are \(O(X^{-1/2})\) for sufficiently large fixed \(C_0\).

## Controlling specifications of large modulus

For a label \(k\) let \(S_k\) be the sum of \(v_p(n-k)\log p\), capped as above, over its examined primes when its examination is complete. The sum for the auxiliary label uses all \(w<p\le D\). Uniformly for any two fixed labels \(a,j\), including coincidences and omissions, the measure tilted by
\(\exp((S_a+S_j)/L)\) has normalizing constant \(O(1)\). It is still a product over primes. If \(V\) is a single capped valuation then \(\mathbb E p^{cV/L}=1+O_c((p^{c/L}-1)/p)\) for fixed \(c>0\). Hölder's inequality at each prime handles coincidences, and \(\sum_{p\le D}(p^{c/L}-1)/p=O_c(1)\) follows from \(\sum_{p\le D}(\log p)/p=O(L)\).

Under the two-label tilt, the following weighted bound holds uniformly:
\[
 \sum_{k\le K}\mathbb E_{\rm tilt}\!\left[I_k e^{S_k/L}\right]\ll L.       \tag{3}
\]
To verify it, include \(e^{S_k/L}\) as a third tilt, again of bounded normalization. Under all three tilts the probability that the valuation at label \(k\) reaches \(d\ge1\) is at most
\[
 p^{-d(1-3/L)}\big(1+O(p^{-1})\big).
\]
Indeed, conditional on one residue modulo \(p^d\), every tested valuation is either fixed below \(d\) or is bounded by \(d\) plus a geometric lift. Hölder with power three gives the displayed bound, including coincidences. These tails give a common independent product dominating \(U_k\). Compared with the untilted moment product at any fixed \(s>0\), the logarithm increases by \(O_s(1)\): the first-order change sums \(\sum(p^{3/L}-1)/p=O(1)\), and all higher terms are summable. In particular its \(s\)-th moment is \(O_s((L/\log w)^{2^s-1})\), uniformly for \(1\le s\le3/2\). For \(H<k\le w/2\), sum over labels using \(\#\{k:k/\tau(k)\le t\}\ll t\log(2t)\) and the \(1+1/\log L\) moment. For \(k>w/2\) use the \(3/2\) moment as above. The early labels contribute \(O(H)\). This proves (3). [Proof of the divisor-counting estimate](arithmetic-mean.md#counting-the-relevant-shifts-at-one-divisor-value)

At any prime, at most one **designated** prefix label has a positive valuation. A random vector with that property, also after either fixed tilt, is negatively associated across its labels: the increases of two increasing functions on disjoint subsets over their values at zero never have positive product. Independent rows preserve this inequality by conditioning. Thus under the tilt, for every \(J\subseteq[1,K]\) the joint expectation of \(\prod_{k\in J} I_k e^{S_k/L}\) is bounded by the product of its marginal expectations. Expanding the product and using (3) gives
\[
 \sum_J\mathbb E_*\!\left[e^{(S_a+S_j)/L}
                    \prod_{k\in J} I_k e^{S_k/L}\right]\le e^{C_4L}.     \tag{4}
\]
The analogous unweighted factorial sum for sets \(|J|=R\) is at most \((C_2 L)^R/R!\).

## A stopped inclusion–exclusion expansion

First examine the auxiliary label, when present. Expand its test into disjoint end specifications with weights \(G\). During this and every later examination, stop immediately if \(\log q>BL^2\). The last examined prime can add at most \(e_p\log p\le6\Gamma\); every stopped specification is covered by the comparison above.

For already completed failing labels \(J\) in increasing order, write \(m=\max J\) (zero for \(J=\emptyset\)). Use the exact identity
\[
 \prod_{k>m}(1-I_k)
 =1-\sum_{j>m} I_j\prod_{k>j}(1-I_k),\qquad k,j\le K.
\]
In the \(j\)-th child, examine \(j\) prime by prime, retaining only its failing specifications after a complete examination. Expand the remaining product recursively. Cut off also at depth \(R\). The kept terms are exact specifications multiplied by signs and a weight of absolute value at most one. Each omitted product is bounded by one at a cutoff. In particular an overflow while examining \(j\) is charged to its partial specification **once**, without any count of possible later labels. This stopping rule is used for both arithmetic and model expectations.

The sum of model probabilities of kept terms is at most \(\sum_J\mathbb E_*\prod_{k\in J}I_k\le e^{C_2L}\). For a fixed completed \(J\) and next \(j\), all overflow specifications are disjoint on sample points. If one occurs, \(\sum_{k\in J}S_k+S_j+S_a>BL^2\), since this sum dominates \(\log q\). Equation (4) and exponential Markov bound the model mass of **all** overflow terms by \((K+1)e^{-(B-C_4)L}\), also covering overflow in the initial auxiliary examination. The mass at depth \(R\) is at most \((C_2L)^R/R!\). First take \(c_R\) and \(B\) large enough for both masses to be \(O(e^{-2AL})\). Choose the accuracy \(A_1>A+C_2+2\) in the partial-specification comparison. Summing its relative and absolute errors transfers both cutoff bounds to real integers and transfers the signed sum of kept terms with absolute error \(O(e^{-AL})\). This proves the asserted estimate for \(\mathbb P(FG)\).

Take \(A>2C_3+C_1+10\) and apply the result to \(G=1\) and to each individual omitted-factor or tail exception through \(T\). There are at most \(T+K\) of these. The model bounds leave arithmetic probability \((1-o(1))\mathbb P_*(F)\), relative to \(Q\mid n\). Removing valuation caps and discarding violations for \(k>T\) costs \(o(e^{-C_1L})\) by the [union and divisor-moment estimates](transfer.md#transfer-to-actual-integers), since \(\log X\asymp L^2\), \(\log Q=o(L^2)\), and \(T=e^{C_3L+o(1)}\). This gives (2) and (1).

## An exponential upper bound for actual candidates

There exist absolute \(c,c'>0\) such that, in every interval \(I\) of \(X\) consecutive integers, the number of \(n>H\) with at most \(c\sqrt{\log X}\) violations among \(1\le k\le H=\lfloor(\eta\sqrt{\log X})^4\rfloor\) is
\[
                     \ll X \exp(-c'\sqrt{\log X}).                         \tag{5}
\]
Here \(\eta>0\) is a sufficiently small absolute constant. For a fixed residue modulo any \(M_0\le X^{1/4}\) supported on primes \(\le H\), the upper bound in (5) gains a factor \(1/M_0\). In particular the same bound includes every full witness \(n>H\). This improves the exponent \(\sqrt{\log X/\log\log X}\) in the [two-scale sieve](../dialectic/obstruction.md). The bound in (5) still grows with \(X\).

Use \(L=\eta\sqrt{\log X},\ z=e^L\). The deterministic small-prime estimate of [Lemma 1](../dialectic/obstruction.md#lemma-1-deterministic-all-residue-small-prime-boost-parameterized) applies with its scale parameter \(\sqrt H\), \(\theta=1/3\), and an allowed \(z_1\). Partition \(I\) (or the progression above) by residues \(a\bmod\prod_{p\le z_1}p\). The combined modulus is at most \(X^{1/4+o(1)}\), and its primes are all \(\le H\). In one such class put
\[
 Z_k(a)=2^{\#\{p\le z_1:p\mid a-k\}},\quad
 W_k=\sum_{H<p\le z}\mathbf1_{p\mid n-k},\quad
 I_k=\mathbf1_{Z_k(a)2^{W_k}>k+2}.
\]
For positive \(n-k\) a hit certifies a genuine violation. In the prime-residue model the \(W_k\) have a common marginal \(W\). Set \(V=2^W,\ B_0=\mathbb E V\asymp L/\log H\); also \(\mathbb E V^2\ll B_0^3\). The contribution to \(\mathbb EV\) from \(V<B_0/10\) is at most \(B_0/10\), and the contribution from \(V>H/(10(\log H)^2)\) is \(o(B_0)\) by the second moment. In between, \(V\ge H^{1/6}\) for large \(L\) and Lemma 1 gives at least \(c_5 V\log H\) labels with \(Z_k(a)V>k+2\). Averaging proves \(\sum_{k\le H}\mathbb E I_k\ge c_6 L\) uniformly in \(a\). Take an initial segment of labels having failure mean \(\lambda\) between \(c_6L/2\) and \(c_6L/2+1\).

For this segment the cost estimate (4) still holds, uniformly in the progression. Here labels use squarefree hits and \(S_k=\sum_{H<p\le z,\ p\mid n-k}\log p\). An unfinished label \(j\) contributes the tilt \(e^{S_j/L}\). For a completed \(k\ne j\), after adding its own tilt \(e^{S_k/L}\), the Bernoulli probabilities for \(W_k\) are bounded above by \(x'_p=p^{1/L}/p\). The normalization for either tilt or their product is bounded, as before. We claim each tilted failure probability is at most a constant times the original one. Every threshold for \(W_k\) is at most \(1+\log_2(H+2)=O(\log L)\). For independent Bernoulli probabilities \(x_p=1/p\), write \(u_p=x_p/(1-x_p)\) and \(h=\sum u_p\asymp\log L\). For \(x'_p\) the sum of the odds is \(h+O(1)\), and the product of no-hit probabilities changes by a bounded factor. For \(0\le t\le C_7\log L\), the elementary symmetric sum \(e_t(u)\) lies between \((1-o(1))h^t/t!\) and \(h^t/t!\). The lower bound follows by drawing \(t\) prime indices with replacement with probabilities \(u_p/h\); a collision costs at most \(\binom t2\sum u_p^2/h^2=o(1)\). The tilted upper bound is \((h+O(1))^t/t!\). These bounds compare the point probabilities within a constant factor. Take \(C_7\) above every threshold and large enough that thereafter the tilted point probabilities decrease at least geometrically, using \(e_{t+1}(u')/e_t(u')\le (\sum u_p')/(t+1)\). This proves the claimed tail comparison, including a threshold of zero. Consequently the tilted marginal sum in (3) is \(O(\lambda)=O(L)\). Negative association under a fixed tilt and the proof of (4) now give the required overflow estimate for this segment.

Apply the stopped expansion with \(I_k/2\) in place of \(I_k\); the absolute weights only decrease. Every nonzero term still requires all retained labels to fail. No auxiliary label or low lifts are needed, and every high mark has cap one. In the model, negative association gives \(\mathbb E_*\prod(1-I_k/2)\le\prod(1-\mathbb E_* I_k/2)\le e^{-\lambda/2}\). The covariance statement also holds for two decreasing functions by negating both, and products of nonnegative decreasing functions remain decreasing. The comparison just proved gives absolute error \(O(e^{-AL})\) for real integers, with any fixed \(A\) after taking \(\eta\) sufficiently small. Indeed the normalized total rounding error is at most \(X^{-3/4+o(1)}e^{C_8L^2}\), uniformly in \(a\), also for translated intervals. A point with at most \(\lambda/4\) failures in the full set has \(\prod(1-I_k/2)\ge2^{-\lambda/4}\) in the segment. Markov's inequality proves (5) after summation over the base classes.

## From the square-root bound up to logarithmically many violations

Write \(V=\log X,\ H=\lfloor V^2\rfloor\). There exist absolute constants \(c_9,c_{10},c_{11}>0\) such that, uniformly for \(\sqrt V\le L\le c_{11}V\),
\[
 \#\{n\in I:n>H,\ N_H(n)\le c_9 L,\ n\equiv a_0\bmod M_0\}
 \ \ll\ \frac{X}{M_0}\exp(-c_{10}V/L).                                  \tag{6}
\]
Here \(N_H\) counts genuine violations in the first \(H\) rows, and \(M_0\le X^{1/4}\) has all prime factors at most \(H\). Taking \(M_0=1\) gives the unrestricted statement. In particular for every positive \(\varepsilon_X\to0\) the proportion with \(N_H(n)\le\varepsilon_X\log X\) tends uniformly to zero. This also holds at arbitrary prime-supported progressions as above and arbitrary interval locations, with the count restricted to \(n>H\).

Let \(z=e^L\). Partition by the small-prime residue \(a\) as in (5) and again consider the independent rows \(H<p\le z\). The original marginal sum satisfies \(\sum_{k\le H}\mathbb E_* I_k\gg L\) throughout this range. Indeed \(B_0=\mathbb E_*2^W\asymp L/\log H\gg V^{1/3}\). The relative loss to \(2^W>H/(10(\log H)^2)\) by the second moment is \(O(B_0^2(\log H)^2/H)=O(c_{11}^2)\), which is smaller than \(1/4\) for a sufficiently small \(c_{11}\). Use the same deterministic lemma at the remaining values.

Impose an additional bound on the product of the primes used to certify a failure. Let \(t_k\) be the least nonnegative \(t\) with \(2^t Z_k(a)>k+2\). Define \(J_k\) to mean that \(n-k\) has \(t_k\) distinct prime divisors in \((H,z]\) whose product is at most \(e^{bL}\), with \(b\) a sufficiently large absolute constant. For \(t_k=0\) the empty product certifies the row. Each \(J_k\) is increasing and still implies an actual violation.

Uniformly in \(k\), \(\mathbb P_*(J_k)\gg\mathbb P_*(I_k)\). To prove this let the exact number of hits be \(m\), put \(u_p=1/(p-1)\), and write \(h=\sum u_p\asymp\log V\). Each \(t_k\) is at most \(1+\log_2(H+2)\). For \(m\le C_{12}\log V\) the mean log product of **all** hits conditional on exactly \(m\) hits is
\[
 \frac{\sum_p u_p\log p\ e_{m-1}((u_q)_{q\ne p})}{e_m((u_q)_q)}
 \ \le\ (1+o(1))\,\frac{m}{h}\sum_pu_p\log p\ \ll_{C_{12}} L.
\]
At zero hits it is zero. The repeated-draw bound used above proves the estimate on the symmetric sums. Since \(e_{m+1}/e_m\le h/(m+1)\), taking \(C_{12}\) large ensures that the probability of more than \(C_{12}\log V\) hits conditional on at least \(t_k\) is less than \(1/4\) uniformly: past \(C_{12}\log V/2\) the point masses decrease at least geometrically, and this starting value exceeds every \(t_k\). Markov's inequality with fixed large \(b\) now proves the comparison. Choose a segment with \(\lambda=\sum\mathbb P_*(J_k)\asymp L\), with upper and lower absolute constants.

For \(j\) selected labels, partition their simultaneous certificate event into exact specifications by naming the **first \(t_k\)** hit primes in increasing order at each \(k\). Naming the first \(t_k\) is sufficient because their product is the smallest available. Primes up to the last named prime in each row must miss that label unless named. There are no restrictions on the later primes. The modulus of named hits is at most \(\exp(bjL)\); different labels cannot name the same prime, since \(p>H\). Such a specification costs one class and at most \(j\) excluded residues per remaining prime, just as in the exact partial-specification comparison.

Fix an even \(R\) of size \(\theta V/L\), where \(\theta>0\) is a sufficiently small absolute constant; subsequently decrease \(c_{11}\) so this rank is always at least four and comparable to \(\theta V/L\). Compare all the joint events for \(j\le R+1\) with model relative error \(O(e^{-A_2R})\) for a fixed large \(A_2\), in addition to a total rounding error \(O(e^{-V/4})\). Here is a count valid also when \(R\) is bounded. Take even Bonferroni ranks of size \(C_{13}(R+i+1)\) in the group \(L/2^{i+1}<\log p\le L/2^i\). The relative gaps are at most \(e^{-A_2R}2^{-i-2}\). Summing the gaps no longer costs a factor \(\log L\). The logarithm of the number of CRT terms per specification is \(O((R+1)L)\), because \(\sum_i(i+1)2^{-i}\) converges and the remaining logarithmic factors \(O((R\log L+(\log L)^2)\log(R+2))\) are absorbed. Over all specifications count the chosen modulus and its at most \((R+1)^{\omega(q)}\le q\) prime-to-label assignments, together with \(H^{R+1}\) possible label lists. This still costs \(\exp(C_{14}(R+1)L)\). Empty threshold rows require no extra assignments. Since the base progression has modulus at most \(X^{1/4+o(1)}\), choosing first \(\theta\) and then \(c_{11}\) small proves the stated rounding bound.

Set \(u=R/(B_1\lambda)\) with a sufficiently large fixed \(B_1\), so \(0<u\le1/2\). Bound \(\mathbb E_X\prod(1-uJ_k)\) above by the even Bonferroni polynomial through \(R\). The relative errors contribute \(O(e^{-A_2R}e^{u\lambda})\) after summation, since the \(J_k\) are negatively associated in the model. Its model gap to the exact product is at most \((eu\lambda/(R+1))^{R+1}\). The exact model expectation is at most \(e^{-u\lambda}\). On an endpoint with at most \(\lambda/4\) violations the product is at least \(e^{-u\lambda/2}\), because \(-\log(1-u)\le2u\). Combining the bounds proves (6). Choosing \(L=\max(\sqrt V,\varepsilon_X V/c_9)\) proves the stated convergence.
