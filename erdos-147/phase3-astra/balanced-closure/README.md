# Balanced hosts for Erdős 147, $r=5$

**Result.** The proposed lower bound on four-cycles with two low diagonals is false, even with $1-o(1)$ of two-paths low on **each** side. Section 1 constructs balanced, regularized, four-cycle-clean, $K_{6,6}$-free hosts satisfying the hereditary no-increment bound. They have a polynomial deficit in the proposed four-cycle count. Their triple codegrees are bounded, so they do not obstruct the prism embedding.

For the embedding problem itself, Section 3 gives a sufficient threshold with leading exponent **$49/20=2.45$**, improving $86/35$ by $1/140$. It uses the Phase 2 quadratic obstruction for both failure modes. The asymmetric star case at the lower endpoint remains open.

Throughout, $Q$ counts unordered copies of $C_4$, $E=e(G)$, and $d$ bounds the maximum degree. The exponent calculations take $E=\Theta(n^{8/5+\varepsilon})$, $d=O(n^{3/5+\varepsilon})$, and $\Lambda=n^\varepsilon$. The hereditary bound is the piecewise function $\Phi$ in Phase 2, subgraph-core §3, with its fixed small-set cutoff. For parts of sizes $u\le v$, it is $\Lambda(uv)^{4/5}$ when $v\le u^{3/2}$ and $\Lambda v\sqrt u$ otherwise. A tilde in an asymptotic bound absorbs only powers of $\log n$.

## 1. A counterexample to the low-diagonal assertion

Let $m=64, d_0=m-1, l=m-2, n=m^k$. On two copies of $[m]^k$ take the template with $xy$ allowed if $x_i\ne y_i$ at every coordinate. Define
$$
 s=1/d_0+10^{-7},\qquad
 \varepsilon=\log_m(ml/d_0^2)+s\log_m(d_0/l),\qquad
 \delta=\varepsilon/4.
$$
Here $4.78\cdot10^{-7}<\varepsilon<4.80\cdot10^{-7}$. Keep each allowed edge independently with probability $p=c n^{3/5+\varepsilon}/d_0^k$, where $c=1/2$. The cutoff in the question is now $D_{\rm cut}=n^{1/5+3\varepsilon}$.

With probability tending to one, this graph simultaneously has the following properties.

1. Every degree is $(1+o(1))c n^{3/5+\varepsilon}$. Every subrectangle satisfies the specified hereditary upper bound, including the small rectangles. In fact the bound holds with multiplier $(c+o(1))n^\varepsilon$.
2. It is $K_{6,6}$-free and all triple codegrees on either side are below 32.
3. Every present edge belongs to $(1+o(1))4Q/E$ four-cycles, uniformly, and
   $$
      Q=(1+o(1))\frac{c^4}{4}n^{12/5+4\varepsilon+\log_m(1+d_0^{-3})}.
   $$
   In particular $Q<n^{2.457}$.
4. On each side the fraction of two-paths with high endpoints tends to zero. Nevertheless
   $$
   Q(\overline B_U\cap\overline B_W)
      \le n^{12/5+4\varepsilon-10^{-9}} .
   $$

This specifies an explicit random construction. A deterministic, computationally expensive choice is the lexicographically first subgraph of the template satisfying degree bounds within $1/k$ relative error, hereditary bound with multiplier $n^\varepsilon$, the forbidden-subgraph and triple bounds above, the displayed $Q$ asymptotic within $1/k$ relative error, maximum edge load $\le8Q/E$, high two-path fractions $\le1/k$, and the displayed low-low count. The estimates below give existence for every sufficiently large $k$.

### Hereditary edge bound

Equip $[m]$ with uniform probability. The normalized adjacency $T$ of the loopless complete graph has eigenvalue $1$ on constants and $-1/d_0$ on their orthogonal complement. We show $\|T\|_{5/4\to5}\le1$.

For $a=5/4$, every nonnegative $f$ satisfies
$$
 \|f\|_a^2\ge (\mathbb E f)^2+(a-1)\|f-\mathbb E f\|_a^2
 \ge (\mathbb E f)^2+(a-1)m^{1-2/a}\operatorname{Var}(f).
$$
For the first inequality differentiate $\|u\|_a^2$ twice along $u=\mathbb E f+t(f-\mathbb E f)$, $0\le t<1$. With $g=f-\mathbb E f$, the second derivative is at least $2(a-1)(\mathbb E u^a)^{2/a-1}\mathbb E[u^{a-2}g^2]\ge2(a-1)\|g\|_a^2$ by Hölder. The first derivative at zero vanishes. Integrating and taking the endpoint limit proves the inequality for nonzero functions, and equality holds for the zero function. The second inequality is the comparison of the counting $\ell^a$ and $\ell^2$ norms.

Since $d_0^{-1}\le (a-1)m^{1-2/a}$, Cauchy–Schwarz on the mean and centered parts gives $\langle f,Tg\rangle\le\|f\|_a\|g\|_a$. Nonnegative functions suffice by positivity of the kernel. Duality gives the norm bound. The tensor norm stays at most one. After applying the single-coordinate bound, Minkowski gives $\|h\|_{L^5_y L^a_x}\le\|h\|_{L^a_x L^5_y}$, so induction applies the remaining coordinate bounds.

For sets of sizes $u,v$, testing $T^{\otimes k}$ on their indicators gives expected edge count at most
$$
 p n d_0^k (uv/n^2)^{4/5}=c n^\varepsilon(uv)^{4/5}\le c\Phi(u,v).
$$
For nonempty parts, $\Phi(u,v)\ge n^\varepsilon\max(u,v)$. Chernoff with $\xi=n^{-\varepsilon/4}$ bounds the probability of exceeding $c(1+\xi)\Phi(u,v)$ by $\exp[-\Omega(\xi^2\Phi(u,v))]$. There are at most $n^{u+v}$ pairs of those sizes, so the bound holds simultaneously. In particular the construction also satisfies the no-increment convention with twice the measured full-host density multiplier.

### Degrees, four-cycles and edge loads

Distinct words agreeing in $j$ coordinates have template codegree $L_j=d_0^j l^{k-j}$. Their sampled codegree has binomial law with mean
$$
  p^2 L_j=c^2 n^{1/5+2\varepsilon}(ml/d_0^2)^k(d_0/l)^j. \tag{1}
$$
The minimum mean exceeds $n^{0.19}$ for large $k$. Chernoff and a union bound give a uniform $1+O(n^{-0.02})$ approximation, on both sides. The same relative approximation holds for vertex degrees about $p d_0^k$.

The one-coordinate number of labeled closed four-walks is $d_0^4+d_0$, the trace of the fourth adjacency power of the $m\times m$ template matrix. The fraction of tensor walks with either diagonal repeated is at most $2(m d_0^2/(d_0^4+d_0))^k=o(1/k)$. Summing binomial coefficients of sampled codegrees in (1) gives the asserted asymptotic for $Q$, with relative error $o(1/k)$.

For each allowed edge $xy$, consider the weighted sum over sampled neighbors $y'\ne y$ of $x$ of the template codegree $L(y,y')$. It is a sum of independent thinned terms of maximum weight $d_0^k$. Its mean divided by that maximum is at least $p(d_0^k-1)l^k/d_0^k\gg n^{0.19}$. The mean is identical at every allowed edge by template symmetry. The bounded-variable Chernoff inequality using the exponential moment bound for weights scaled to $[0,1]$ gives uniform relative error $O(n^{-0.02})$. For present $xy$, its four-cycle load is the sum of $d_G(y,y')-1$ over precisely these neighbors. By (1) it is $1+o(1/k)$ times the common weighted mean times $p^2$. Averaging over present edges identifies this uniform load with $4Q/E$.

Finally $p<n^{-0.38}$, so $n^{12}p^{36}=o(1)$ excludes $K_{6,6}$. The mean codegree of any three distinct vertices is at most $p^3 d_0^k<n^{-0.17}$. The union bound $2n^3(p^3 d_0^k)^{32}=o(1)$ excludes triple codegrees of 32. These are distinct-vertex estimates.

### Why the two-path and four-cycle counts differ

Put $s_-=1/d_0+0.5\cdot10^{-7}$ and $s_+=1/d_0+2\cdot10^{-7}$. Equation (1) and uniform concentration imply that all distinct pairs with $j\le s_-k$ are low and that every low pair has $j\le s_+k$, for sufficiently large $k$. Under the template two-path measure, each endpoint independently picks, in each coordinate, one of the $d_0$ letters different from the center's. Thus $j\sim\mathrm{Bin}(k,1/d_0)$. Its upper tail at $s_-k$ is exponentially small in $k$. Repeated endpoints have probability $d_0^{-k}$. All distinct pair weights concentrate relatively about $p^2 L_j$. This proves the high two-path fraction bound on each side.

For the joint count, normalize one-coordinate labeled closed-walk counts by $d_0^4$. Their polynomial in the *total number of equal diagonals* is
$$
 F(z)=A z^2+2Bz+C,\qquad
 A=m d_0/d_0^4,\quad B=A(d_0-1),\quad
 C=1+d_0^{-3}-A-2B .
$$
Indeed $m d_0$ walks have both diagonals equal and $m d_0(d_0-1)$ have just the designated diagonal equal. Take $z=l/d_0<1$. If both diagonal agreement counts are at most $s_+ k$, their sum is at most $2s_+ k$. Thus the expected number of sampled **injective** labeled four-cycles with these fixed template restrictions is at most
$$
 p^4 d_0^{4k} [F(z)z^{-2s_+}]^k .
$$
Here the polynomial bounds the number of allowed template tuples, and only injective tuples are sampled with probability $p^4$. The rational interval computation in the companion script gives
$$
 \log_m(F(z)z^{-2s_+}) < -3.5\cdot10^{-9}.
$$
Markov's inequality at the loss $10^{-9}$, followed by intersection with the uniform codegree event, proves the claimed polynomial deficit. Treating the two diagonal agreement indicators as independent would lose the sign of this calculation.

### Arbitrarily small excess exponents

The counterexamples also exist along a sequence $\varepsilon\downarrow0$. For any fixed integer $r\ge1$, append $(r-1)k$ free letters to each word and impose the inequality rule on only the original $k$ coordinates. With $n=m^{rk}$ use $\varepsilon_r=\varepsilon/r$, $\delta_r=\varepsilon_r/4$, and thin to expected degree $c n^{3/5+\varepsilon_r}$. The normalized template is the same tensor operator followed by uniform averaging in the free letters, which preserves its norm bound. For distinct full words, (1) holds with $n,\varepsilon_r$ and the same $k$ active-coordinate factors, including the case when their active words agree. The free letters in a labeled template walk are unconstrained. After normalization the only factors left in the walk polynomial are still $F(z)^k$. Template degree is $n(d_0/m)^k$, so the bounds on the sampling probability and triple means hold with at least their former exponent margins. Edge transitivity and the uniform concentration arguments persist. The two agreement cutoffs are unchanged as fractions of active coordinates because $n^{\varepsilon_r}=m^{k\varepsilon}$. Thus the low-low deficit is at least $10^{-9}/r$ in the exponent, and the $Q$ excess above $12/5+4\varepsilon_r$ is $\log_m(1+d_0^{-3})/r$. The fixed degree coefficient $c$ can also be changed when using the no-increment convention with twice the measured full-host density multiplier.

## 2. Two bookkeeping corrections

For any family $P$ of unordered $U$-pairs, let $Q_P=\sum_{\{i,j\}\in P}\binom{d(i,j)}2$. The precise replacement for the identity and bound in the question is
$$
 \sum_{\{i,j\}\in P}\sum_{\{v,h\}\subset N(i,j)} d(v,h)
 =2Q_P+\sum_{\{i,j\}\in P}\sum_{u\notin\{i,j\}}\binom{d(u,i,j)}2
 \le 2Q_P+3\#K_{3,2}^{(U)} .
$$
The two endpoints $i,j$ both count. A single $C_4$ already contradicts the uncorrected inequality. Higher factorial moments count specified distinct extensions in the same way, but the construction in Section 1 rules out proving the proposed low-low lower bound from any valid identities under these hypotheses.

Also $P_2(B)\le O(Q/D_{\rm cut})$ gives a negligible two-path fraction by exponent comparison only for $\log_n Q< 12/5+(21/4)\varepsilon-\delta$ with sufficient slack. At the supersaturation lower endpoint, the quotient $Q/D_{\rm cut}$ is already $\Omega(n^{11/5+3\varepsilon/4+\delta})$, so the stronger expression $Q/D_{\rm cut}=n^{11/5-\eta_W}$ with $\eta_W>0$ in the question is impossible. The full strip up to $86/35+O(\varepsilon)$ does not imply even the relative comparison. Section 1 proves the negligible fraction of high two-paths directly.

## 3. A localized quadratic count for both failure modes

Write $U_4=\max_{e\in G}c_4(e)=\widetilde O(Q/E)$ under cleaning. For $w\in W$ set $B_D(w)=\{v\ne w:D\le d(w,v)<2D\}$. Count triples with a *designated* center $w$. Define
$$
 Z_D=\sum_w\sum_{\{v,h\}\subseteq B_D(w)}\binom{|N(w,v,h)|}{2}.
$$
The subset of this sum with triple codegree at least $T$ is $Z_D(T)$. The opposite orientation has the same bounds. Use
$$
 A=\Lambda\sqrt d,\qquad L_Q=(n\Lambda^5d^4/Q)^{1/3}.
$$

**Localized estimate.** For $D\ge2$,
$$
 Z_D\ \le\ \widetilde O\left[Q(A+L_Q)+ n\Lambda^2d^2\,U_4/D\right]. \tag{2}
$$

To prove it, fix an opposite-side pair $x,x'$ with $S=N(x,x')$ of size $j$. In the graph of $D$-scale pairs on $S$, the contribution is exactly
$$
 \sum_{w\in S}\binom{|B_D(w)\cap S|}{2}.
$$
This is also the contribution of $x,x'$ to $\sum_w Q_4(G[N(w),B_D(w)])$. For $w\in S$, each $v\in B_D(w)\cap S$ contributes at least $D-1$ four-cycles through $xw$ by varying the common neighbor of $w,v$ other than $x$. Cycles for different $v$ are distinct. Thus for $j\in[X,2X)$ the pair contributes at most
$$
 O\left(X\min(X,U_4/D)^2\right). \tag{3}
$$
Only $X\ge2$ matters. For each $x$ let $b$ count the other vertices $x'$ of its side with codegree in $[X,2X)$ and put $a=|N(x)|\le d$. There are at most $O(Q/X^2)$ ordered pairs in the bucket. Apply the hereditary bound to the $bX$ edges, or more, between the partners and $N(x)$.

* If $b\ge a^{3/2}$, then $X\le\Lambda\sqrt d$. Allowing $O(X^3)$ in (3) gives $O(QA)$.
* If $a^{2/3}\le b\le a^{3/2}$, then $b\le\Lambda^5 d^4/X^5$. Hence this contribution is at most $O(\min(QX,n\Lambda^5d^4/X^2))=O(QL_Q)$ by splitting at $X=L_Q$.
* If $b\le a^{2/3}$, then $bX^2\le\Lambda^2d^2$. Sum (3) over the partners, using $\min(X,R)^2/X\le R$ with $R=U_4/D$. This gives $O(n\Lambda^2d^2 U_4/D)$. A bounded $b$ satisfies the same bound with a constant depending on the small-set cutoff. A bounded $a$ gives bounded $X$, covered by $O(QA)$.

Summing over dyadic $X$ proves (2). This argument uses the local four-cycle count and global consistency of the opposite pair simultaneously, as in the Stage 2–3 proposal. It works directly for the squared obstruction. Invoking a bound whose hypothesis requires a large *linear* star mass on a slice would need a separate argument in the second failure mode.

### Heavy triples and the three successive restrictions

Here is a second bound for the small-$b$ contribution after the color selection in Phase 2, subgraph-core §5.2. It details the loss when one of the three steps leaves the large-part regime. For $T\gg\log n$,
$$
 Z_D(T)\le\widetilde O\left[
 Q(A+L_Q)+\min\left(
 n\Lambda^2d^2 U_4/D,
 n\Lambda^3d^{8/3}+n\Lambda^{10}d^3T^{-4}
 \right)\right]. \tag{4}
$$
Constants may depend on the fixed small-set cutoff.

For each oriented triple with common-neighbor set $S_3$ of size $t\ge T$, keep a dyadic color $X$ which occurs on at least $\binom t2/O(\log n)$ pairs in $S_3$, coloring by global pair codegree. Peel vertices with fewer than $t/(C\log n)$ remaining neighbors, where $C$ is a sufficiently large absolute constant. At least $\Omega(t^2/\log n)$ edges survive. Count rooted incidences $(x,x',w,v,h)$ of surviving color edges with their triple. Up to logarithmic factors these bound $Z_D(T)$ from above. The first two regimes above count these incidences as before.

For the third regime fix $x,X$ and its $b$ partners. In the graph from $N(x)$ to these partners every partner has degree in $[X,2X)$. Count ordered choices of the three vertices $w,v,h\in N(x)$ and of a partner adjacent to all three. For a surviving incidence, these three vertices together have at least $T/(C\log n)$ common partners, by the peeling at $x$.

Given a prefix of $i=0,1,2$ of these vertices, let its common set of partners have size $u$ (initially $u=b$). Call the next choice exceptional if its degree into this set exceeds $C_0\Lambda\sqrt u$. The total number of incidences between exceptional choices and that set is $O(\Lambda u^2)$. With at least $u^{3/2}$ choices the no-increment bound forbids the displayed degree. Below $u^{3/2}$ both remaining pieces of $\Phi$ are at most $\Lambda u^2$. Bounded $u$ has no exceptional choices for large $n$, and a bounded number of choices contributes $O(u)$. At the first exceptional step there are at most $(2X)^{2-i}$ completions per such incidence. Also $\sum_{\rm prefixes}u\le b(2X)^i$, by counting from the partner end. Since $u\le b$, the exceptional contribution, summed over all three possible steps, is $O(\Lambda b^2 X^2)$ per root and color. In this third regime $b X^2\le O(\Lambda^2 d^2)$ and $b\le d^{2/3}$, giving the first error term $O(n\Lambda^3 d^{8/3})$ in (4). Bounded partner classes contribute no surviving incidences because $T/\log n$ grows.

If all three choices are ordinary then the successive upper bound $u_{\rm next}\le C_0\Lambda\sqrt{u}$ gives
$$
 T/(C\log n)\le O(\Lambda^{7/4}b^{1/8}).
$$
There are at most $O(bX^3)$ incidences per root and color. Using $X\le\Lambda d/\sqrt b$ and the last display gives $\widetilde O(n\Lambda^{10}d^3T^{-4})$. This proves the cascade bound. Taking the smaller of this estimate and (2) yields (4).

### Applying the bounds to the quadratic obstruction

Let $H=Q_\Gamma$ count the cycles in a two-sided dyadic bucket, with diagonal scales $D_U,D_W$. Use the hypotheses on $H$ in Phase 2, adversarial-extremizer Theorem 2. Its bad-matching square estimate for either failure mode allows removal of all terms with maximum degree less than
$$
 T=c_1 n^{-\delta} H^2/E^3 .
$$
Indeed their total squared maximum degrees are at most $E^2T^2$, less than half the obstruction $c n^{-2\delta}H^4/E^4$ for a sufficiently small fixed $c_1$. For a remaining maximizer, the underlying triple has global codegree at least $T$, and both pairs containing its designated center have the bucket scale $D$. There are $O(D^2)$ choices of the two matching endpoints on the other side. Consequently failure implies
$$
 n^{-2\delta}H^4/E^4 \lesssim
 D_U^2 Z^{(U)}_{D_U}(T)+D_W^2 Z^{(W)}_{D_W}(T). \tag{5}
$$
The $Z$ orientation here specifies the side of the triple. For the untruncated version one can simply use $Z_D$ on the right.

Now take a bucket carrying $H\ge Q/O(\log^2 n)$. Phase 2's two-codegree cap gives $D_U,D_W\le\widetilde O(A+L_Q)$. For completeness the cap follows by counting at most $O(bD^2)$ cycles per root at scale $D$. The three hereditary regimes above give respectively $D\le A$, a total of $O(n\Lambda^5d^4/D^3)$ cycles, and a total of $O(n\Lambda^2 d^2)=o(H)$. Bounded sizes cause the same constant-factor terms as in (2).

Equations (2) and (5) therefore force
$$
 n^{-2\delta}Q^4/E^4 \le \widetilde O\left[
      Q(A^3+L_Q^3)+ n\Lambda^2 d^2 (Q/E)(A+L_Q)
 \right]. \tag{6}
$$
Put $\delta=\varepsilon/4$. Solving for $q=\log_n Q$ gives the following thresholds. A fixed strict excess in $q$ makes the corresponding term negligible, even with the polylogarithms.

| Term on the right of (6) | Threshold for $q$ |
|---|---|
| $QA^3$ | $73/30+3\varepsilon$ |
| $QL_Q^3$ | $49/20+(27/8)\varepsilon$ |
| $n\Lambda^2d^2(Q/E)A$ | $73/30+3\varepsilon$ |
| $n\Lambda^2d^2(Q/E)L_Q$ | $61/25+(63/20)\varepsilon$ |

The second threshold is largest. Thus for every fixed $\eta>0$ and fixed sufficiently small $\varepsilon>0$, the Phase 2 embedding criterion succeeds when
$$
 Q\ge n^{49/20+(27/8+\eta)\varepsilon}.
$$
Both failure modes are covered. The leading improvement over $86/35$ is $1/140$. The polynomial slack also ensures the lower-size hypothesis of Theorem 2 for the selected bucket. If the prism length can be chosen by taking $\delta=\lambda\varepsilon$ with arbitrarily small fixed $\lambda>0$, the binding coefficient is $(13+2\lambda)/4$. This gives $49/20+(13/4+\eta)\varepsilon$ for any fixed $\eta>0$ by choosing $\lambda<2\eta$ and absorbing the logarithms.

### What survives on the asymmetric bucket

On $\Gamma^*$ selected by the low-side two-path mass one can still apply (4) and (5), but $H$ can be smaller than the global $Q$. In particular the cap for its diagonal is $\widetilde O(A+(n\Lambda^5d^4/H)^{1/3})$. Replacing $H$ by $Q$ in the **lower** bound without knowing this bucket carries the global cycle mass would overstate the conclusion.

At $h=\log_n H=q=12/5+O(\varepsilon)$, $\gamma_U=0$, take opposite diagonal exponent $3/10$. It lies strictly between the given lower and upper cutoffs. With failure on that side the required exponent on $Z_D(T)$ in (5) is $13/5+O(\varepsilon)$. The intermediate hereditary regime in (4) allows $41/15+O(\varepsilon)$, a gap of $2/15$ even if the small-$b$ cascade contribution vanished. The corresponding intermediate regime is geometrically allowed by these bounds. At leading order $X$ just below $1/3$ has a possible partner class of size near $n^{11/15}$, between $d^{2/3}$ and $d^{3/2}$, by $b\le\Lambda^5d^4/X^5$. This comparison identifies a gap in the estimates and makes no claim that such heavy triples are jointly realizable. The triple bound in Section 1 precludes star failure in that example. Whether avoidance and the necessary asymmetric heavy triples can coexist remains open.

## Verification

Run the Python file beside this note with Python 3. It uses exact fractions to bound the logarithms deciding the counterexample's sign, enumerates the coordinate four-walk polynomial for alphabets 3 through 9, checks the oriented charge and the endpoint correction on all 4,096 labeled $3$-by-$4$ hosts in both orientations, and solves the four threshold lines exactly. The asymptotic existence claim uses the probability estimates in Section 1. The high-cycle conclusion uses the Phase 2 embedding implication.
