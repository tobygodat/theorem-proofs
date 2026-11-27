# Crossing the exponent one-half for the complete all-shift test

For every fixed
\[
       0<\delta<\frac1{e\log 2}=0.5307\ldots
\]
and every sufficiently large \(X\), write \(D=\lfloor\exp((\log X)^\delta)\rfloor\). There are \(X^{1-o(1)}\) integers \(X<n\le2X\) on the shift-120 branch such that
\[
    c_k\tau((n-k)_{\le D})\le k+2\qquad (1\le k<n),                 \tag{1}
\]
where \(c_k=2\) at the fourteen compulsory shifts and \(c_k=4\) elsewhere. Here the smooth part uses all exponents of each prime at most \(D\). On the zero-centered branch the same proof gives coefficient 2 everywhere. Consequently the least positive representative of the complete divisor test satisfies
\[
      s(D)\le\exp((\log D)^{e\log2+\epsilon})                       \tag{2}
\]
for every fixed \(\epsilon>0\) and all sufficiently large \(D\). These are unconditional bounds on ordinary integer endpoints. The prime and power-cutoff results in the companion notes use a different comparison.

The essential change is to impose roughness on longer prefixes at cheaper prime cutoffs. The longest prefix has more than \(\log D\) labels. Its very low survival probability must be retained in both the high-prime comparison and the far-tail estimate.

## Parameters and the independent rows

Write \(L=\log D\), \(V=\log X\), and choose
\[
  e\log2<\beta_0<\min(2,1/\delta),\qquad c=\beta_0-1,\qquad s=1/\log 2.
\]
It suffices to treat \(1/\delta>e\log2\) with this choice, since \(e\log2<2\). All unlabelled constants below can depend on \(\beta_0\) and \(\delta\). Take a sufficiently fine fixed mesh \(\lambda_i=i/m\), \(1\le i\le m\), put \(\Delta=1/m\), and define
\[
  D_i=\exp(L^{\lambda_i}),\qquad h_i=\beta_0-\lambda_i,\qquad
  H_i=\lfloor L^{h_i}\rfloor,\qquad w=2H_1+64 .
\]
Use the actual integer \(D\) as the final upper endpoint. Rounding the other prime cutoffs has no effect. Let \(K=\lfloor L^a\rfloor\) for fixed \(a>5\). Fix the centers \(c_2'=-8,c_5'=-30,c_p'=0\) at all other primes \(p\le w\), modulo \(p^{b_p}\) with \(b_p=1+\lfloor\log(K+30)/\log p\rfloor\). Denote this base class and modulus by \(n_0,Q_0\). Its logarithm is \(O(H_1)=o(V)\). If \(k\le K\) the entire base-prime part \(g_k\) is fixed and divides the profile integer \(A(k)\), since \(|k-c_p'|<p^{b_p}\). We use \(c_k\tau(A(k))\le k+2\) and \(\tau(A(k))\ll\tau(k)(\log(2k+30))^2\). For the zero-centered case set all centers to zero and \(A(k)=k\). [Verified profile inequality](../../prime-branches/obstruction.md#sharpness-for-any-fixed-set-of-sieve-primes)

In the independent residue model above the base progression let \(E_i\) require every prime in block \(i\) to miss labels \(1,\ldots,H_i\) modulo \(p\). The blocks are \((w,D_1],(D_1,D_2],\ldots,(D_{m-1},D]\), so \(p>2H_i\) throughout its block. The events are on disjoint rows. Write \(E=\bigcap_i E_i\) and
\[
 b_E=\Pr_*(E)=\prod_i\prod_{p\text{ in block }i}(1-H_i/p)
             \ge\exp(-C H_1\log L).                                 \tag{3}
\]
Given \(E\), rows remain independent. Each row in block \(i\) is uniform subject to these \(H_i\) exceptions. Conditional on an allowed class modulo \(p\), higher digits are still uniform. For \(k\le H_m\), the full smooth part is already \(g_k\), so (1) holds deterministically.

For \(k>H_m\) with \(k\le K\), let \(U_k\) denote the capped divisor count at \(2K<p\le D\). The caps will be specified below and can only decrease the following positive moments. Choose small fixed \(\epsilon_0>0\) and let \(F\) require
\[
    c_k\tau(g_k)L^{\epsilon_0}U_k\le k+2\qquad(H_m<k\le K).          \tag{4}
\]
The remaining rows \(w<p\le2K\) are independent of \(F\) after conditioning on \(E\). Their divisor count \(M_k\) has moments of every fixed order bounded by constants, since \(p>2H_1\), \(\sum_{w<p\le2K}1/p=O(1)\) and the higher digits are geometric.

## The rank needed after the roughness conditions

For \(H_{i+1}<k\le H_i\), every row through \(D_i\) misses that label. Its positive moment of order \(s'\) on the remaining rows is at most \(O_{s'}(L^{(1-\lambda_i)(2^{s'}-1)})\). For \(k>H_1\) use \(O_{s'}(L^{2^{s'}-1})\). These bounds hold both on the true conditioned rows and in the independent-label comparison that proves the lower bound for \(F\). Indeed at \(p>2K\) the independent-label before-conditioning hit probability at a label is at most \(1/(p-K)\), and the positive valuation lifts are geometric. The change in inverse-prime mass is bounded by \(O(\sum_{p>2K}K/p^2)=O(1)\). The actual moment bounds follow the same way.

For a subset of shifts with \(L^u<k\le L^{u+\Delta}\), if the residual prime range has logarithmic mass coefficient \(t\), Markov at \(s=1/\log2>1\) bounds the sum of failure probabilities of (4) by
\[
          L^{(1-s)u+t(2^s-1)+s\epsilon_0+O(\Delta)+o(1)} .
\]
This also follows directly by summing \(k^{-s+o(1)}\). For \(c\le u\le\beta_0\), the blocks ensure \(t\le u-c+O(\Delta)\). Above \(\beta_0\), use \(t=1\). Since \(2^s=e\), the largest limiting exponent is
\[
  \rho=(1-s)\beta_0+e-1<c,
  \qquad c-\rho=s\beta_0-e>0.                                      \tag{5}
\]
Indeed on the first interval the bound is affine increasing, with slope \(e-s>0\). On the second it is decreasing. Take \(\rho<\rho'<\gamma<c\), and then \(\Delta,\epsilon_0\) sufficiently small that the sum is \(O(L^{\rho'})\) in both models. The index \(a\) is fixed, so the number of bins is fixed. All individual failure probabilities are \(o(1)\), since the \(1/5\) moment gives the uniform exponent \(2^{1/5}-1-(c-\epsilon_0)/5<0\).

Put \(\Gamma=L^\gamma\) and \(T=\lceil e^\Gamma\rceil\). Negative association of high-prime rows, and Harris's inequality applied before conditioning independent label marks to at most one hit per row, give
\[
   P_F:=\Pr_*(F\mid E)\ge\exp(-O(L^{\rho'}))=e^{-o(\Gamma)},\qquad
   \mathbb E_*\left[\binom Zr\mid E\right]\le (C L^{\rho'})^r/r!.  \tag{6}
\]
Here \(Z\) counts failures in (4). For the lower bound, if the allowed label probabilities in a row are \(q_i\), choose independent hit probabilities \(q_i/(1-\sum_j q_j+q_i)\), retain the geometric lifts, and condition on at most one hit. Both that condition and \(F\) are decreasing. Before conditioning, different labels are independent, and the product of their success probabilities satisfies (6). For the upper factorial moment, positive increases on disjoint label sets in an individual true row cannot occur simultaneously, giving negative association. It persists under independent products. [Details of the finite-row inequalities](../transfer.md#local-conditions-and-the-finite-product-measure)

## Relative arithmetic comparison through the separate block ranks

Give actual integers the uniform probability \(\Pr_X\) on the base progression in \((X,2X]\), and use the finite product law above it for \(\Pr_*\). The independent rows for \(p\le w\) use uniform lifts of the base class. Take
\[
       e_p=\lceil 6\Gamma/\log p\rceil\quad (p\le D).
\]
The ceiling matters here because \(\Gamma<L\). It ensures every prime is tested at least modulo \(p\). Each row modulus has logarithm at most \(6\Gamma+L\).

We first prove for any compatible additional class \(C_q\) fixing prime-power rows (or further base digits) of total relative modulus \(q=X^{o(1)}\),
\[
 \Pr_X(E\cap C_q)=\Pr_*(E\cap C_q)
    \{1+O(e^{-A\Gamma\log L})\}+X^{-1+o(1)}                       \tag{7}
\]
for every fixed \(A\), uniformly. A row prescribed to an excluded residue makes both counts zero. Additional fixed digits at base primes can be folded into \(q\). In the remaining rows of block \(i\) the sum of miss-event complements is \(O(H_i\log L)\) and its avoidance probability \(b_i(q)\) is at least \(e^{-C H_i\log L}\). Apply the two Bonferroni bounds for avoiding these prime hits through adjacent even/odd ranks \(R_i,R_i+1\) with \(R_i\asymp C_A H_i\log L\). The model gap is bounded by \((C H_i\log L)^{R_i+1}/(R_i+1)!\). Choosing \(C_A\) large makes each gap \(O(b_i(q)e^{-A\Gamma\log L})\), since \(H_i\ge H_m\gg\Gamma\). Constants are uniform if prescribed rows are deleted.

For the product, if \(U_i,L_i\) are the pointwise upper and lower polynomials and \(I_i\) the exact indicator, then
\[
 \prod U_i-\sum_i(U_i-L_i)\prod_{j\ne i}U_j
       \le \prod I_i\le\prod U_i .
\]
Indeed \(0\le I_i\le U_i\), and telescope the difference of the two products. Model expectation factorizes over blocks even after specifying \(C_q\), so the relative gap stays \(O_m(e^{-A\Gamma\log L})\). In either bounding polynomial the sum of absolute numbers of CRT terms is
\[
 \le \exp\left(O_A\left(\sum_i (H_i\log L)(\log D_i+\log H_i)\right)\right)
 =\exp(O_A(L^{\beta_0}\log L))=X^{o(1)},                             \tag{8}
\]
since \(h_i+\lambda_i=\beta_0<1/\delta\). Each term rounds in the original progression with error \(O(Q_0/X)\), even if a further class is fixed. This proves (7). It also proves a pointwise upper bound for \(q\le X^{1-\xi}\) for any fixed \(\xi>0\), since the same absolute error is \(X^{-1+o(1)}\), negligible relative to \(b_E/q\). A condition \(q\mid (n-k)/g\), \(g=\gcd(n_0-k,Q_0)\), is treated by working in \((n-k)/g\) modulo \(Q_0/g\). Its progression has the same number of points. Primes of the block are coprime to \(g\).

Now take any \([0,1]\)-valued function \(G\) of capped valuations at \(j=O(\Gamma)\) tested prefix labels, and optionally one label \(k\le T\). Its values at \(p\le w\) are fixed, except for lifts at primes satisfying \(p^{b_p}\mid k-c_p'\) for that extra label. There are \(O(1+\Gamma/\log K)\) such primes, as each nonexceptional one accounts for a factor \(>K\) of \(k\). Exposing all their lifts introduces only \(\exp(O(\Gamma^2/\log K+\Gamma))\) choices. Conditional on \(E\), the mean number of active rows above \(w\), those matching any tested label mod \(p\), is \(\mu\ll j\log L+\log L\), from \(1/(p-H_i)\le2/p\). Expand \(G\) over subsets of its active rows by finite differences and truncate after \(r_0=\lceil C_A\Gamma\log L\rceil\) rows. Coefficients have magnitude at most \(2^i\) at order \(i\). The pointwise truncation error is at most \(4^{r_0+1}\binom Y{r_0+1}\) if \(Y\) rows are active. Its conditional expectation is \(\le (4e\mu/(r_0+1))^{r_0+1}\), and its arithmetic counterpart can be expanded with nonnegative terms and estimated by (7).

The number of CRT terms involving the selected marks and base lifts, even if every terminal residue modulo \(p^{e_p}\) is used, is at most
\[
       \exp(O_A(\Gamma L\log L+\Gamma^2))
       =X^{o(1)},                                                    \tag{9}
\]
since \(1+\gamma<1+c=\beta_0\). This counts the choices of primes as well. At order \(i\), the sum of the marked model probabilities after intersection with \(E\) is \(\le b_E\mu^i/i!\). Base lifts partition their row spaces and do not increase this sum. Thus the relative errors in (7) acquire a factor at most \(e^{2\mu}\), which is absorbed by increasing its fixed \(A\). Equations (7)–(9) give, for every desired fixed \(A\),
\[
   \left|\Pr_X(EG)-b_E\,\mathbb E_*(G\mid E)\right|
        \le b_E e^{-A\Gamma\log L}+X^{-1+o(1)}.                     \tag{10}
\]
Here probabilities with a weight denote weighted expectations. Keeping the actual low-block avoidance in (7) is what permits the upper-prime rank to be substantially smaller than \(H_1\).

Apply (10) in adjacent Bonferroni polynomials for \(Z=0\) through \(r=10\Gamma+O(1)\), with even \(r\). There are \(\exp(O(\Gamma\log L))\) terms, each a test on at most \(r+1\) labels. The model gap from (6) is \(o(e^{-5\Gamma})\). The same comparison holds after inserting one capped failure event at a single additional label. In particular
\[
             \Pr_X(EF)=b_E(P_F+o(e^{-4\Gamma})).                    \tag{11}
\]

## Removing the remaining shifts and the caps

Inside \(E,F\), the relative model loss for any \(M_k>L^{\epsilon_0}\), \(H_m<k\le K\), summed over those labels, is \(O_t(L^{a-\epsilon_0 t})=o(1)\) for sufficiently large fixed \(t\). Conditional on \(E,F\) and the other high-prime rows, at least \(p-K\) first-digit classes remain available at each \(p>2K\), because avoiding all \(K\) labels makes that row's contribution minimal. Thus a hit modulo \(p^j\) at any tail label has conditional probability at most \(1/((p-K)p^{j-1})\). Iterating this estimate yields second divisor moment \(O(L^3)\) at high primes. Middle moments are bounded. Free base lifts at \(k>K\) cost at most \(k^{o(1)}\tau(k)^2(\log(2k+30))^4\) in the second moment because their number is \(O(1+\log k/\log K)\) and each geometric lift increases the moment by only a fixed factor. Consequently the relative loss for capped failures at \(K<k\le T\), summed over all those shifts, is \(O(L^{3-a+o(1)})\). The single-extra-label version of (11) transfers both sums, with a total additional error \(o(b_E e^{-2\Gamma})\).

For uncapping, (7) upper bounds the probability of \(E\) and \(p^{e_p+1}\mid n-k\) by \(O(b_E w(K+30)/p^{e_p+1})+X^{-1+o(1)}\). Fixing a row above \(w\) increases its relative density by at most two, and a base prime can contribute an extra factor \(p^{b_p}\le w(K+30)\). Each prescribed modulus is \(\le e^{6\Gamma}D^2=X^{o(1)}\), and
\[
       \sum_{p\le D}p^{-e_p-1}\ll e^{-3\Gamma}.
\]
For \(p\le e^{3\Gamma}\) use \(p^{e_p+1}> e^{6\Gamma}\), and for larger \(p\) sum \(p^{-2}\). Summing over \(k\le T\) costs \(o(b_E e^{-\Gamma})\).

For the genuine far tail retain \(E\) and drop \(F\). For \(T<k\le X/2\), write \(g=\gcd(n_0-k,Q_0)\), \(v_k=(n-k)/g\). If \(d\le X^{0.95}\) is coprime to \(Q_0/g\), the long-modulus version of (7) gives
\[
 \Pr_X(E,\ d\mid v_k)
   \ll \frac{b_E}{d}\prod_{p\mid d,\;p\text{ in block }i}(1-H_i/p)^{-1}.
\]
For noncoprime \(d\) its left side is zero. The constant is uniform. The rounding error \(X^{-1+o(1)}\) is \(o(b_E/d)\). Put \(h=\tau^2*\mu\), a nonnegative multiplicative function with \(h(p)=3\). Uniformly for \(v\le2X\), \(\tau(v)^2\ll\sum_{d\mid v,\ d\le X^{0.95}}h(d)\). To see this, give each divisor weight \(h(d)/\tau(v)^2\). At \(p^e\parallel v\), its expected exponent deficit is \(\sum_{j=1}^e(j/(e+1))^2\ge e/8\), by retaining the upper half of the indices. Markov's inequality applied to \(\log d\) proves the truncation. The Euler product in the preceding probability bound costs \(O(V^3)\), since \(\sum_{p>w}H_1/p^2=O(1)\) and \(H_i/p<1/2\). Therefore
\[
              \mathbb E_X[\mathbf1_E\tau(n-k)^2]\ll b_E\tau(g)^2 V^3.
\]
Using \(\tau(g)\le\tau(A(k))=k^{o(1)}\), the sum of the probabilities of \(4\tau(n-k)>k+2\) at \(T<k\le X/2\) is \(b_E e^{-\Gamma+o(\Gamma)}\). When \(k>X/2\), \(4\tau(n-k)\le8\sqrt{2X}<k\) deterministically for \(k<n\) at sufficiently large \(X\). This finishes the tail comparison without charging its loss against the absolute size of the low-block sieve.

All these losses are \(o(b_EP_F)\). Equations (3), (6) and (11) leave \(X^{1-o(1)}\) endpoints because \(Q_0=X^{o(1)}\) and \(H_1\log L=o(V)\). This proves (1). For (2), take \(1/\delta\) strictly between \(e\log2\) and \(e\log2+\epsilon\) and choose \(X\) so the constructed cutoff is at least the requested \(D\). The factor 2 in the interval height is absorbed by the exponent margin. Every divisor at most \(D\) divides the \(D\)-smooth part, and for \(k\ge n>2D\) the complete periodic test is automatic. [Definition of the complete system and square-root criterion](../full-divisor-period.md)

The value \(e\log2\) is the infimum of \(2^t/t\), attained at \(t=1/\log2\). In this proof the critical labels have size \(k\asymp L^{\beta_0}\), where the imposed roughness no longer removes a positive proportion of the prime harmonic sum. The comparison still requires a height growing faster than every fixed power of \(D\). The witness criterion requires one positive representative below \((D+1)^2\).

## What information is missing at smaller heights

There is an exact limited-independence obstruction at the new exponent for a comparison that retains only low-order joint probabilities of violation labels. The construction below uses an abstract distribution on label patterns.

Let \(u_*=e\log2\) and consider \(M=\lfloor L^{u_*}\rfloor\) labels in \([L^{u_*},2L^{u_*}]\). In the independent single-label model the probability of a certified **complete-divisor** failure at a label is at least \(L^{-1+o(1)}\). To check this, keep only \(L^B<p\le D^{1/10}\), with \(B>u_*+1\) fixed, and require exactly \(j=\lceil e\log L\rceil+2\) hits. Their odds sum satisfies \(\Lambda=\sum 1/(p-1)=\log L+O(\log\log L)\). The coefficient of order \(j\) in the elementary symmetric sum of these odds is \((1+o(1))\Lambda^j/j!\), since the probability of any collision in \(j\) independent draws with normalized odds is \(O(j^2\sum (p-1)^{-2}/\Lambda^2)=o(1)\). Multiplying by the no-hit probability and applying Stirling gives \(L^{-1+o(1)}\), since \(e\log e-e+1=1\).

Conditionally on distinct draws the expected log product is at most \((e/10+o(1))L\), by \(\sum_{p\le t}(\log p)/p=\log t+O(1)\). Thus with probability bounded below by an absolute positive constant their product is at most \(D\). All its \(2^j\) divisors then count in \(B_D\), sufficient for a failure on the whole band. The same calculation at a cutoff \(\exp(L^\lambda)\), \(0<\lambda\le1\), shows that exactly \(e\lambda\log L+O(1)\) partial hits there have probability \(L^{-\lambda+o(1)}\).

For a concrete comparison model keep only the just-described full certificates at each of the \(M\) labels. Their common marginal probability is \(p=L^{-1+o(1)}\). Start from independent Bernoulli labels and write \(b_j=\binom Mj p^j(1-p)^{M-j}\) for the count probabilities. For any \(R+1\le Mp/(1-p)\) and \(p\le1/2\), set
\[
  b'_j=b_j-b_0(-1)^j\binom{R+1}j\quad (0\le j\le R+1),\qquad
  b'_j=b_j\quad(j>R+1).
\]
Nonnegativity follows because, for \(0\le i\le R\), \((M-i)p/(1-p)\ge R+1-i\), so \(b_j/b_0\ge\binom{R+1}j\). The signed finite difference annihilates every polynomial of degree at most \(R\), including the constant. Hence \(b'_0=0\), while all factorial moments through rank \(R\) agree exactly with the binomial law. Selecting a uniform label subset conditional on this new count reproduces **every joint pattern on up to \(R\) labels** and gives zero probability to surviving all labels.

At height \(\log X=L^\beta\) with \(\beta<u_*\), even the rank \(R=\lfloor L^{\beta-1}\rfloor\), for which a direct worst-case modulus \(D^R\) still fits below \(X\), is \(o(Mp)\). At intermediate cutoff \(\exp(L^\lambda)\) the same comparison is between \(L^{\beta-\lambda}\) directly affordable labels and \(L^{u_*-\lambda+o(1)}\) expected partial certificates. The example explains why improving the rank argument through this band needs additional input about the joint arithmetic distribution, even when the target counts complete divisors \(d\le D\). [Finite check of the moment-preserving perturbation](verify.py)
