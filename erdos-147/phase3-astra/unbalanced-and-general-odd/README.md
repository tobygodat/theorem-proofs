# Unbalanced descent and the odd matching moment

**Outcome.** For fixed $t$ and sufficiently small positive surplus, the sharp exponent supplied by the one-root calculation for the four-cycle count on sides of sizes $a,a^\alpha$ is
$$
 q_{\rm cap}=\frac{1+\alpha}{2}\left(1+(3-1/t)\frac{2t-1}{2t+1}\right)
                 +(4-1/(2t))\varepsilon .
$$
At $t=2$ this is $5(1+\alpha)/4+15\varepsilon/4$. The two oriented moment bounds and the symmetric auxiliary-graph obstruction below give an embedding criterion on every admissible rectangle. At $t=2$ it gives the balanced exponent $86/35$. Counting further leaves in a pinned neighborhood improves the balanced $t=3$ threshold to $8927/3087<61/21$. At $t\ge3$ the direct generalization of that criterion has its balanced threshold **above** the four-cycle cap. Consequently it gives no further high-count interval inside the cap at vanishing surplus. On the dominant two-path scale the same calculation loses a positive power already at $t=3,\alpha=1$. There is a quantitative separation estimate for all $t$, with a positive exponent deficit in the low-count regime for $t>2$.

These are results for the hereditary, degree-regularized host specified below. The regularization in §1 can be carried out on every descended host satisfying (1). The universal same-side exclusion, the unbalanced low-count embedding, and Janzer's conjecture remain open in this analysis.

## 1. Hypotheses and the aspect ratio

Fix $t\ge2, r=2t+1, \beta=2t/r, 1\le\alpha\le1+1/t, L=1+\alpha$. Write $N_X=a^x,N_Y=a^y$ for either ordering of the sides, $x+y=L$. All exponents below use base $a$. Integer rounding changes absolute factors. Put
$$
 h_0=\beta L,\quad h=h_0+\varepsilon,\quad E\asymp a^h,\quad
 u=h-x,\quad v=h-y,\quad \lambda=a^\varepsilon.
$$
Assume maximum degrees $O(a^u),O(a^v)$ on $X,Y$, respectively, and the following bound on every subrectangle of dimensions $m,n$
$$
 e(m,n)\lesssim\lambda\max\{(mn)^\beta,m n^{1-1/t}, n m^{1-1/t}\}.                 \tag{1}
$$
The implicit constants are fixed. A constant lower size cutoff in (1) is harmless by the trivial edge bound. The maximum selects the first term on admissible rectangles and the term linear in the larger side otherwise. Sampling the larger side down to the admissibility boundary proves the latter estimate from the former. Tildes allow powers of $\log a$ for fixed $t$. Calculations at $\varepsilon=0$ describe leading exponents as $\varepsilon\downarrow0$. The closed formulas in powers of $a$ bound the extremal counts from above.

**Regularization follows from (1) at the full edge scale.** Each monomial in (1) has exponent at least $1-1/t$ in either variable. At the full admissible dimensions each is at most $(a^{x+y})^\beta$. Consequently $e(S,Y)\lesssim E (|S|/a^x)^{1-1/t}$, and likewise on the other side. The vertices of $X$ of degree above $K E/a^x$ are at most $a^x/K$ in number and carry $O(E K^{-(1-1/t)})$ edges. Delete the high vertices on both sides with a sufficiently large fixed $K$. At least $3E/4$ edges remain. Peeling any remaining vertex of degree below $E/(8a^x)$ on side $X$ or $E/(8a^y)$ on side $Y$ costs at most another $E/4$. The resulting host has $\Theta(E)$ edges and inherits (1). Its degrees on the support are within constant factors of the two original averages. Its support sizes are comparable to the original side sizes by the upper degree caps. This permits choosing a regularized host for the embedding argument on every admissible aspect. Bounds for $Q$ and moments apply to that chosen host. Deletion need not preserve the original cycle count.

**Restricted descent loses a power.** Fix $1\le\kappa<\alpha$. Sample $G(a,a^\alpha,p)$, $p=a^{\varepsilon-L/r}$, with $0<\varepsilon<(\alpha-\kappa)/r$. With probability tending to one the whole rectangle has normalized density $\asymp a^\varepsilon$, while *every* rectangle with aspect restriction $\max(m,n)\le\min(m,n)^\kappa$ has normalized density $O(\log a)$. Indeed, simultaneously over all rectangles,
$$
 e(m,n)\le C\{pmn+(m+n)\log a\}.
$$
For a specified rectangle the binomial upper tail at this threshold is at most $a^{-3(1+\alpha)(m+n)}$ on taking $C$ large, which pays for every choice of vertices and both sizes. On restricted rectangles $mn\le a^{1+\kappa}$ and $m+n\le 2(mn)^\beta$, proving the claim. The same event gives (1) on all rectangles since the maximum dominates the larger side and $p(mn)^{1/r}\le\lambda$. Chernoff bounds give the asserted edge count and degree caps. Even exclusion of a fixed sufficiently large $K_{s,s}$ is compatible with the example, by the first moment $a^{sL}p^{s^2}=o(1)$. This rules out a universal extraction step that must retain a polynomial surplus. It leaves open a different balanced-only embedding argument. Direct truncation to $a\times a^\kappa$ loses precisely $a^{(\alpha-\kappa)/r}$ in expected normalized density.

## 2. Sharp one-root envelopes

Fix $c\in X$. For a dyadic codegree $D=a^z\ge2$ let $b$ count $c'\in X\setminus\{c\}$ with $D\le d(c,c')<2D$. The sum of these codegrees is at most $O(a^{u+v})$. Pad $N(c)$ up to its degree cap if necessary, or use monotonicity of the right side of (1). Up to constants $0\le z\le u$, and $b\lesssim a^{s_x(z)}$, with
$$
 s_x(z)=\min(x,u+v-z,f(z)),\quad
 f(z)=\begin{cases}
 +\infty &z\le z_0=\varepsilon+(1-1/t)u,\\
 r\varepsilon+2tu-rz&z_0<z\le z_1=\varepsilon+tu/(t+1),\\
 t(\varepsilon+u-z)&z>z_1 .
 \end{cases}                                                     \tag{2}
$$
In fact $bD\le e(N(c),B_D)\lesssim\lambda\max\{(a^u b)^\beta,b a^{(1-1/t)u},a^u b^{1-1/t}\}$. Invert the three alternatives to obtain (2). Equivalently one may use all three closed intervals when maximizing, retaining the larger value at a shared endpoint. This convention also handles constant-factor uncertainty. Put $M_x(k)=\max_z [x+s_x(z)+kz]$. The root calculation gives
$$
 Q=\#C_4\lesssim_{\log} a^{\min(M_1(2),M_\alpha(2))},\qquad
 K_X=\#K_{t+1,2}^{(X)}\lesssim_{\log} a^{M_y(t+1)}.                  \tag{3}
$$
Here $t+1$ vertices lie on $X$. In particular its count uses **pairs on $Y$**. Factors for orderings are harmless. The four-cycle identity uses two distinct common neighbors.

Here are explicit evaluations. Write $U=h_0-1,V=h_0-\alpha,\ g=\alpha-1$, and
$$
 K^0_A=\alpha+tV+U,\quad K^0_B=1+(t+1)U,\quad
 k_\varepsilon=(2t+1)\varepsilon+\tfrac12(\varepsilon-g)_+ .
$$
Then $\log_a K_A\le K^0_A+k_\varepsilon+o(1)$ and $\log_a K_B\le K^0_B+k_\varepsilon+o(1)$. For $Q$ the cap is the displayed formula at the top. All three caps attain the optima of the relaxed one-root inequalities for each fixed $t$ and sufficiently small $\varepsilon>0$. This sharpness says nothing about simultaneous realizability.

**Optimization details.** Write $P=u+v, I=(r\varepsilon+(2t-1)u-v)/(2t)$. For the middle branch $bD^k\le\min(a^P D^{k-1},a^{r\varepsilon+2tu}D^{k-r})$, peaking at $z=I$. The first branch gives $P+(k-1)z_0$. For $k=t+1$ the last branch gives $t\varepsilon+(t+1)u$. Adding $x$ and comparing the three gives the two $K$ formulas since $I-z_0=(u-v+\varepsilon)/(2t)$. For $k=2$ the last branch gives $2\varepsilon+3tu/(t+1)$ or less, by combining $b\le a^{tu/(t+1)}$ in the small-partner regime with $bD^t\le a^{t(\varepsilon+u)}$. With the root on $A$, $I\ge z_0$ and the middle peak gives $1+P+I=q_{\rm cap}$.

For clarity the feasibility checks at zero surplus can all be made by linear interpolation in $g\in[0,1/t]$. For the $A$-root middle peak the four inequalities are $z_0\le I\le z_1, 0\le P-I\le1, I\le u$ and $P+I\ge 3tu/(t+1)$. At $g=0$, $u=v=d=(2t-1)/r, I=(1-1/t)d, P-I=(1+1/t)d<1$. At $g=1/t$, $u=1,v=1-1/t, I=1-1/t+1/(2t^2),\ P-I=1-1/(2t^2)$. Here $z_1-I=(t-1)/(2t^2(t+1))>0$ and $P+I-3t/(t+1)=(2t-1)(t-1)/(2t^2(t+1))>0$. The $B$-root first-branch peak has $P-z_0\le\alpha$ by the same endpoint check. It lies above the middle extrapolation in the two-cycle-moment objective when $I<z_0$. When $I\ge z_0$ the feasible middle peak agrees with the $A$-root one after adding the root exponent. For the $K$ bounds the large-codegree endpoint $z=u$ allows $s=t\varepsilon$, and first/middle peaks use $s=P-z$. Strict endpoint inequalities persist at small surplus. The tie at $I=z_0$ is handled by the positive part in $k_\varepsilon$. Formula (2) remains valid for larger surplus.

## 3. A unified obstruction for either failure of the auxiliary criterion

Let $\Gamma$ be any undirected subgraph on the edges of $G$, joining only opposite edges of a four-cycle. Set $Q_\Gamma=e(\Gamma)/2$. Assume its adjacencies have codegrees at most $D_X$ on each side. Put $n=a$ in the peeling parameter $a^\delta$, and take the cycle parameter $k>6t/\delta$. The size of the matching graph is at most $E^t\le a^{(1+\alpha)t}$. The sufficient criterion C'' is $e(F)>2t a^\delta\sum_y M_F(y)$, with $M_F(y)$ the largest number of neighbors of $y$ containing a fixed vertex of $G$. Weighted peeling and the conflict-free cycle lemma then embed $C_{2k}[t]\square K_2$, as in Phase 2 subgraph-core §2.1. The underlying cycle lemma is also stated as H3 in the workspace reduction. [Janzer's paper](https://arxiv.org/abs/2109.06110)

Define $H_y$ for a $t$-edge matching $y$ by intersecting the $\Gamma$-neighborhoods of its edges, regarding the result as a bipartite edge set in $G$. Write $e_y=e(H_y),\Delta_y=\Delta(H_y)$. Build $F$ on matchings by complete bipartite adjacency between their edge sets in $\Gamma$. Let good mean $e_y>L_t a^\delta\Delta_y$ for a sufficiently large constant $L_t$. Assume
$$
 Q_\Gamma\ge C_t E\Delta(G),\qquad R:=Q_\Gamma^t/E^{2t-1}\ge C_t a^\delta.          \tag{4}
$$
If C'' fails on the induced good subgraph, then
$$
 \boxed{\quad \sum_{X=A,B}D_X^{2t-2}K_X
    \ \gtrsim_t\ a^{-t\delta} Q_\Gamma^{t^2}/E^{2t(t-1)} .\quad}                 \tag{5}
$$
More precisely the terms can be $D_X^t S_X^{t-2}K_X$, where $S_X\le D_X$ bounds the maximum degrees of the charged stars centered on $X$. Only degrees at least $c_tR/a^\delta$ need be charged. Another valid left side is $C_t\sum_X D_X^t\#K_{t+1,t}^{(X)}$ if $R/a^\delta\gg_t1$.

**Proof.** An edge of $\Gamma$-degree $m\ge4t\Delta(G)$ has at least $c_t m^t$ matchings among its neighbors, by greedy choice, each chosen edge excluding at most $2\Delta(G)$ candidates. Vertices of degree at least half the mean carry at least half the degree sum. Jensen on those vertices gives $S_1:=\sum e_y\gtrsim Q_\Gamma^t/E^{t-1}$. Let $J=S_1^t/E^{t(t-1)}$. If at least half of $S_1$ is bad, Hölder gives $\sum_{\rm bad}e_y^t\gtrsim J$. Otherwise $\sum_{\rm good}e_y^t\gtrsim J$. A good $y$ has at least $c_t e_y^t$ matching neighbors in all of $F$, and $M_F(y)\le C_t\Delta_y e_y^{t-1}$. Failure bounds twice the good internal edge count by $4t a^\delta\sum_{\rm good}M_F(y)\le(c_t/2)\sum_{\rm good}e_y^t$ with $L_t$ large. The good-to-bad edges therefore number $\gtrsim J$, and bad vertices receive at most $\sum_{\rm bad}e_y^t$. This proves the same conclusion in both cases.

Bad vertices of degree $\Delta_y<c_t R/a^\delta$ contribute at most $E^t(L_t c_t R)^t$, an arbitrarily small constant times the lower bound for $J$. For each remaining $y$ fix a maximum-degree center $c$, choose two of its leaves, and charge the copy with $c$ and the $t$ same-side endpoints of $y$. The associated opposite endpoints of $y$ have at most $D_X^t$ choices, since each is adjacent to both its matched endpoint and $c$. The choice of distinguished center and ordering costs only a constant. Finally $\Delta_y^t\lesssim_t S_X^{t-2}\binom{\Delta_y}{2}$ when $\Delta_y\ge2$. Charging $t$ distinct leaves instead gives the last variant. All endpoint exclusions follow from disjoint opposite edges in $\Gamma$.

**Corollary 2A on rectangles.** In addition to (4), it suffices to have, for *both* $X$,
$$
 Q_\Gamma \gg_{\log} a^{[2t(t-1)h+K_X^0+k_\varepsilon+t\delta]/t^2}
                       D_X^{(2t-2)/t^2}.                                      \tag{6}
$$
In particular, the larger $K_B$ can be paired with the smaller $D_B$. At $t=2,\alpha=1$ this gives exponent $23/10+19\varepsilon/8+\delta/2$ times $\max_X D_X^{1/2}$.

## 4. Dominant buckets and unconditional upper thresholds

One double dyadic bucket carries $Q_\Gamma\gtrsim Q/\log^2 a$. Write $q=\log_a Q$. Up to logarithms its side $X$ has $q\le x+s_x(z)+2z$. The strongest closure cutoff obtained by this inequality and (5) is the following finite piecewise rational expression. Put $B_X=2t(t-1)h+K_X^0+k_\varepsilon+t\delta, \ell=2t-2$. Define
$$
 T_X=\max_{0\le z\le u}\min\{x+s_x(z)+2z,(B_X+\ell z)/t^2\}.                    \tag{7}
$$
To evaluate this maximum exactly, on each of the three intervals of (2) evaluate the minimum of the affine lines at both endpoints and at their pairwise intersections inside the interval, and take the largest value. A pair of lines $b+mz,c+kz$ contributes $z=(c-b)/(m-k)$ when $m\ne k$. The function is affine between these points. Under (4), failure implies $q\le\min(q_{\rm cap},\max_X T_X)+O_t(\log\log a/\log a)$. This inversion includes the small-partner regime. At $t=2,\alpha=3/2$, its upper contribution with root on $A$ is $a^{1+2u+2\varepsilon}=a^{3+4\varepsilon}$, exactly the four-cycle floor. It cannot be discarded at that floor by a strict exponent comparison.

For balanced hosts put $u=v=d+\varepsilon, h=1+d+\varepsilon, B=B_A=B_B$. Above the four-cycle floor $4d+4\varepsilon$, the small-partner contribution is negligible for sufficiently small surplus because $4d-1-3td/(t+1)=(4t-5)/(r(t+1))>0$. Thus $z\le\max(z_0,(1+r\varepsilon+2tu-q)/(2t-1))+o(1)$. Ignoring the independent cap, the resulting sufficient high-count threshold is
$$
 T=\max\left(\frac{B+\ell z_0}{t^2},
 \frac{(2t-1)B+\ell(1+r\varepsilon+2tu)}{(2t-1)t^2+\ell}\right).                 \tag{8}
$$
At $t=2$ the active second branch at small surplus gives $86/35+(93/28)\varepsilon+3\delta/7$. Conditions (4) hold above the floor with a polylog margin for $0<\delta<r\varepsilon$. The floor on a rectangle is $q_0+4\varepsilon, q_0=4h_0-2L$, by counting paths and convexity because both mean pair codegrees are polynomially large. Here $R\gtrsim_{\log} a^{r\varepsilon}$, and $q_0-(h_0+U)=2h_0-2L+1=1-2L/r\ge1-2/t\ge0$. The surplus in the latter comparison is another $2\varepsilon$.

| $t$ | balanced floor | cap | moment + codegree cutoff (8) | Phase 2 subgraph-core Thm 3, reported | Phase 2 H2 Thm 4 |
|---:|---:|---:|---:|---:|---:|
|2|12/5|5/2|86/35|2.4769|199/80|
|3|20/7|61/21|79/27|2.9683|3529/1197|
|4|28/9|113/36|919/288|3.2269|7843/2448|
|5|36/11|181/55|4613/1375|3.3838|49013/14575|
|10|76/21|761/210|5527/1500|15.5% of old band cut|805039/218400|

The entries omit surplus. For every $t\ge3$, the first branch of (8) alone exceeds the cap. Multiplying $B+\ell z_0-t^2q_{\rm cap}$ at zero surplus by $tr$ gives $2t(t-2)^2-2>0$. Also the cap exceeds the floor by exactly $1/(tr)$ when balanced. On a rectangle this width is $L/(2tr)$. These comparisons distinguish a combinatorial embedding criterion from an interval already excluded by the host hypotheses.

| $\alpha$, $t=2$ | floor | cap | $T_A$ | $T_B$ |
|---:|---:|---:|---:|---:|
|1|12/5|5/2|86/35|86/35|
|11/10|63/25|21/8|1821/700|517/200|
|6/5|66/25|11/4|961/350|68/25|
|13/10|69/25|23/8|23/8|571/200|
|7/5|72/25|3|3|299/100|
|3/2|3|25/8|25/8|25/8|


### A stronger closure by counting the other leaves

One can improve (8) by retaining the additional $t-2$ leaves in the last variant of (5). At $r=7$ the new threshold is
$$
 \frac{8927}{3087}+\frac{2761}{882}\varepsilon+\frac{15}{49}\delta
$$
for sufficiently small surplus and $\delta$. This closes a nonempty interval **inside** the balanced cap $61/21$, of leading width $40/3087$. Here and below the stated embedding cutoffs require the polylogarithmic margin from the dominant bucket.

The following rational recursion works on both orientations of every rectangle. Start with $(k,b,l)=(t,0,0)$. Apply each of these three replacements for $t-2$ steps, retaining all resulting triples
$$
\begin{array}{c|ccc}
 & k' & b' & l'\\ \hline
1&1+(k-1)(1-1/t)&b+1&l+k-1\\
2&k-(k-1)/(2t)&b+1-(k-1)/(2t)&l+r(k-1)/(2t)\\
3&k&b+(t-k)/(t-1)&l+t(k-1)/(t-1).
\end{array}
$$
Write $\mathcal L_t$ for this explicit set indexed by words of length $t-2$ on three letters. This is a finite closed expression in $t$ obtained by multiplying rational affine transformations along each word. For $t=2$ there is one empty word. In (6) replace the power $a^{K_X^0+k_\varepsilon}D_X^{2t-2}$ in the obstruction before taking the $t^2$-th root by the potentially smaller upper bound
$$
 \max_{(k,b,l)\in\mathcal L_t}a^{M_y(1+k)+l\varepsilon}D_X^{t+b}.           \tag{8a}
$$
One can take the minimum of the two bounds.

To see this, charge $t$ distinct leaves as at the end of §3. Distinguish two leaves $w_1,w_2\in Y$ with common degree $H$. They allow at most $H$ choices for $c$. Restrict their common neighborhood to eligible vertices $a_i$ with $d(c,a_i)\le D_X$, excluding $c$. Its size $m$ is at most $H$. All future leaves must lie in $N(c)$. Consequently **each eligible vertex has at most $D_X$ neighbors in the entire future leaf pool**. If $b'$ future leaves have between $R'$ and $2R'$ neighbors in a remaining set of size $m$, then $b'R'\lesssim m D_X$. In the three branches of (1) we also have, respectively,
$$
 R'\lesssim\lambda m^{1-1/t},\qquad b'(R')^r\lesssim\lambda^r m^{2t},
 \qquad b'(R')^t\lesssim\lambda^t m^t .
$$
For the first bound multiply $b'R'$ by $(R')^{k-1}$. For the second and third interpolate $b'R'$ with the displayed bound, weighting the latter by $(k-1)/(2t)$ or $(k-1)/(t-1)$ respectively. This bounds $\sum_{\text{next leaf}}(R')^k$ by the three transformed monomials, up to logs, with $m,D_X,\lambda$ as variables. The base case $m^t$ counts ordered choices for the $t$ remaining partners. Each transformation keeps $1\le k\le t$. Iterating gives $\max m^k D_X^b\lambda^l$ for the count after extending by $t-2$ leaves. Multiply by the $H$ choices of $c$, sum over opposite pairs using (2), and allow $D_X^t$ choices of the opposite matching endpoints. This proves (8a). Discarding distinctness in these upper bounds is valid.

For a rectangular dominant-bucket threshold apply (7) to each word with $B_X=2t(t-1)h+M_y(1+k)+l\varepsilon+t\delta$ and $\ell=t+b$, taking the maximum over words. For balanced hosts these same substitutions in (8) give the following sufficient thresholds before taking the independent cap.
 
| $t$ | with the additional leaves | direct (8) |
|---:|---:|---:|
|2|86/35|86/35|
|3|8927/3087|79/27|
|4|28967/9216|919/288|
|5|567841/171875|4613/1375|
|10|7650148903619/2100000000000|5527/1500|

For $t=3$ at zero surplus the three words give $8927/3087,4433/1533,23/8$ in order. The first is strictly largest. It uses $k=7/3,b=1,l=2$ and $M_1(1+k)=223/63$ at zero surplus. Substituting the middle-branch peak in (2) gives the stated surplus coefficients by continuity. The stronger estimate still leaves a positive same-side deficit at the balanced floor for $t=3$, where the exponent of (8a) there exceeds the required $t h_0$ by $8/63$. The numerical all-odd comparison does not replace the exact criterion (8a).

## 5. What the dominant two-path scale actually forces

Let $N=a^x$ on the star-center side $X$. There are $\asymp a^{y+2v}$ two-paths with both ends on $X$ by convexity and the opposite degree cap. A dominant dyadic codegree $D=a^z$ therefore satisfies
$$
 z\ge z_X^0+2\varepsilon-o(1),\quad z_X^0=y-2L/r,\qquad
 Q_\Gamma\gtrsim_{\log} a^{y+2v}D.
$$
Here $\Gamma$ retains all opposite edge pairs at this same-side scale. The mean pair codegree grows even if $z_X^0=0$, so codegree one is negligible. If side $X$ accounts for a fixed fraction of the lower bound in (5), apply its refined $D^t S_X^{t-2}$ version. The exponent of the required $K_X S_X^{t-2}$ increases with $z$ at slope $t^2-t>0$. At the floor, the right side *before dividing by* $D^t$ has exponent $t h_0+(2t^2+2t)\varepsilon-t\delta$. At zero surplus the exact differences are
$$
 K^0_A+t z_A^0-t h_0=g,\qquad K^0_B+t z_B^0-t h_0=0 .
$$
Thus writing $\sigma_X=\log_a S_X$ gives the necessary condition
$$
 (t-2)\sigma_X \ \ge\
 (2t^2-2t-1)\varepsilon-\tfrac12(\varepsilon-g)_+-t\delta
 -{\bf1}_{X=A}\,g-o(1).                                               \tag{9}
$$
Only one side needs to carry the obstruction. These inequalities concern the same side as the codegree restriction.

* For $r=5$, $z_A^0=(3\alpha-2)/5,\ z_B^0=(3-2\alpha)/5$. At the floor the two products $D_A^2 K_A,D_B^2 K_B$ have respective exponent caps $2h_0+g+9\varepsilon+(\varepsilon-g)_+/2$ and $2h_0+9\varepsilon+(\varepsilon-g)_+/2$, taking the random-scale upper values for $D_X$. Compare these with $Q_\Gamma^4/E^4$ of exponent $2h_0+12\varepsilon$. The margin improves at larger dominant $D$ after using the actual lower bound on $Q_\Gamma$. For $0<\delta<\varepsilon/2$ the large side is excluded throughout, and the small side is also excluded whenever $g<3\varepsilon-2\delta$ with fixed positive margin. At the far endpoint the two leading caps are $4.5$ and $4$, against the required $4$.
* For every $t\ge3$, replacing $S_X$ by $D_X$ loses a further $(t-2)z_X^0$ at zero surplus. Even balanced this is $(t-2)(2t-3)/r>0$. Formula (9) instead forces stars taller than the natural $a^{r\varepsilon}$ scale on the balanced dominant bucket when $t\delta<(t+1/2)\varepsilon$. At $t=3$ the zero-surplus loss from discarding this height information is $3/7$. These calculations do not establish either an actual failure or universal impossibility of same-side failure.
* Restricting to heavy triples of degree at least $a^{4\varepsilon}$ at $r=5$ does not by itself improve the upper bound. The proof of (5) already charges only degrees $\gtrsim_{\log} a^{5\varepsilon-\delta}$ at the floor. A bound on the **restricted count** could help. In the random host of §1 at $\alpha=3/2$, a fixed small-side triple has binomial mean $a^{3\varepsilon}$, and a union bound over all triples gives maximum $<a^{4\varepsilon}$ with high probability. This example explains why random baseline mass and the charged mass need different estimates.

### All odd degrees on independent-edge blocks

The full $t$-leaf obstruction gives a stronger adversarial test than the two-leaf slack. Consider any collection of independent-edge random bipartite blocks, each on $a^i$ vertices of $X$ and $a^j$ of $Y$, with marginal density $a^{-\gamma}$. Edges within each block are independent. Different blocks may be dependent. Assume $\sum_{\rm blocks}\mathbb E e(\mathrm{block})\lesssim a^h$. Write $u_0=h_0-x,v_0=h_0-y$. Each block is assumed to satisfy
$$
 i\le x,\ j\le y,\quad i-\gamma\le v_0+\varepsilon,\quad j-\gamma\le u_0+\varepsilon,\quad
 \gamma+\varepsilon\ge\min((i+j)/r,i/t,j/t).
$$
These express the degree and hereditary bounds at the whole-block scale. For every $t\ge2$, both orientations and the entire admissible aspect interval,
$$
 \boxed{\quad \sum_{\rm blocks}\mathbb E K_{t+1,t}^{(X)}(\mathrm{block})
       \ \lesssim_t\ a^{h_0+t v_0+t(t+1)\varepsilon}.\quad}                 \tag{10a}
$$
Thus stars whose distinguished $t+1$ vertices and $t$ leaves are supported within one such block cannot supply a positive fraction of same-side obstruction on the dominant two-path bucket, with probability tending to one if $\delta<(t-1)\varepsilon$. This allows any block size profile and does not require the matching endpoints on the other side to be inside the block. Copies whose biclique edges come from several blocks are outside the estimate.

**Proof.** Per expected block edge the moment exponent is at most $P=t i+(t-1)j-C\gamma$ with $C=t(t+1)-1$. It suffices to show $P\le t v_0+C\varepsilon$. If $j\le t(\gamma+\varepsilon)$, use $i\le v_0+\varepsilon+\gamma$ to get $P\le t v_0+t^2\varepsilon-(t-1)\gamma$. If $i\le t(\gamma+\varepsilon)$, use $j\le u_0+\varepsilon+\gamma$ to get $P\le (t-1)u_0+C\varepsilon\le t v_0+C\varepsilon$. For the middle alternative put $g'=\gamma+\varepsilon\ge(i+j)/r$. When $g'\le L/r$,
$$
 t i+(t-1)j-Cg'\le i+t(t-2)g'\le x+t(t-2)L/r .
$$
When $g'\ge L/r$, use $i\le x,j\le y$ directly to get the same upper bound. Finally $x+t(t-2)L/r\le t v_0$ since the difference is $(t-1)((t+1)x-ty)/r\ge0$. Similarly $t v_0-(t-1)u_0=(2t-1)((t+1)x-ty)/r\ge0$. Multiplying the bound per edge by the total edge budget proves (10a). The $t$-leaf version of (5) requires exponent at least $t h_0-t z_X^0+2t^2\varepsilon-t\delta=h_0+t v_0+2t^2\varepsilon-t\delta$ for the count at the floor, with the margin increasing at higher dominant $D$. The deficit in (10a) is $t(t-1)\varepsilon-t\delta$. Markov's inequality absorbs logarithmic factors, also for finitely many orientations. In particular $t=2$ gives a gap of $2\varepsilon-2\delta$ even at $\alpha=3/2$, where the unrestricted two-leaf envelope lost half a power.

## 6. Separation with all powers retained

Here are explicit hypotheses for the pinning step. Assume the clean bound of at most $U_4\asymp_{\log} Q/E$ four-cycles per edge (enlarge $U_4$ by constants as needed). Write $U_4=W$. For each $c\in X$ let $A_i(c)$ be the class of partners with codegree in $[D_i,2D_i)$, $D_i\ge2$, and let $m_c$ count selected ordered tuples of distinct partners with common degree of $(c,a_1,\ldots,a_t)$ in $[s,2s)$. Assume the first-moment weight
$$
 s\prod_i D_i\sum_c m_c \ \gtrsim_{\log}\ a^{-\xi}Q^t/E^{t-1}.            \tag{10}
$$
This condition must be checked for a proposed slice. Failure via good-to-bad edges proves a **bad $t$-moment** in §3 and need not furnish (10).

Put $D=\max_i D_i$ and let $i$ realize this maximum. If $s\gg_{\log} a^\xi\lambda^t$, then for every $c$ with nonzero degree, assuming opposite degrees $\gtrsim a^v$,
$$
 \frac{e(A_i(c),N(c))}{e(X,N(c))}
 \ \lesssim_{\log}\ \frac{1}{a^v}
 \max\left\{\frac{a^\xi\lambda^{r(t-1)/(2t)}W^{(t+1)/(2t)}}{s},
      \left(\frac{a^\xi\lambda^{t-1}W}{s}\right)^{t/(2t-1)}\right\}.       \tag{11}
$$
Without the lower degree bound the same upper bound holds with denominator $\deg(c)a^v$ in the fraction. This form keeps both aspect-ratio branches and also covers unequal $D_i$.

To prove it, set $H_i=G[A_i(c),N(c)]$. Each $w\in N(c)$ has degree $\lesssim W/D_i=:L_i$ in $H_i$ by counting cycles on $(c,w)$ using one partner of $c$. Every vertex on the other side has degree $\le2D_i$. For a fixed $w$, bucket $w'\ne w$ by their $H_i$-codegree $R'$, with $b$ partners. We have $bR'\lesssim L_iD_i$. Applying (1) to a neighbor set of size $O(L_i)$ and the $b$ partners gives three possibilities. In the small-partner case $b(R')^t\lesssim\lambda^t L_i^t$. In the middle case interpolate the bounds on $bR'$ and $b(R')^{2t+1}$ with weights $(t+1)/(2t),(t-1)/(2t)$. In the large-partner case use $R'\lesssim\lambda L_i^{1-1/t}$. In all cases $b(R')^t/L_i^t$ is bounded by a constant times
$$
 F(D_i)=\max\{\lambda^t,\ \lambda^{r(t-1)/(2t)}D_i W^{-(t-1)/(2t)},\
                \lambda^{t-1}D_i^{(2t-1)/t}W^{-(t-1)/t}\}.
$$
For each tuple count two distinct common neighbors in $\binom{s}{2}$ ways. Hölder on the sums over $c,w,w'$ bounds $s^2\sum_c m_c$ by $\tilde O(E\,\prod_i L_i\, F(D))$ because the power sum of order $t$ for family $i$ is bounded by $\tilde O(E L_i^t F(D_i))$ since $\sum_c |N(c)|=E$. Compare with (10) to obtain $s\lesssim_{\log}a^\xi F(D)$. Invert the last two alternatives and use $e(A_i(c),N(c))\lesssim \deg(c)W/D$ to get (11).

For balanced $r=5$, write $q=4d+4\varepsilon+\eta$, $\eta\ge0$, and assume $s\gtrsim_{\log}a^{5\varepsilon+2\eta-\delta}$, $\xi=\delta$. The exponent of the first branch of (11) is at most $-5\varepsilon/2-5\eta/4+2\delta$. The second has exponent at most $-1/15-5\varepsilon/3-2\eta/3+4\delta/3$. This gives polynomial separation under the stated slice hypotheses. In general the first branch at the natural height $s=a^{r\varepsilon+t\eta-\delta}$ has exponent
$$
 y-\frac{t^2+1}{tr}L
 -(t+1-1/t)\varepsilon-\left(t-\frac{t+1}{2t}\right)\eta+\xi+\delta .
$$
The leading term is $(t-2)/(tr)$ on balanced hosts, or $(\alpha-1)/2$ on the small side for $t=2$. Consequently this derivation certifies separation whenever both terms of (11) vanish, but does not give uniform separation all the way to the floor in the requested generality.

**Pinning check.** For a common $D_i=D$ and (10) with $\xi=0$ up to logs, some $c$ has $m_c\gtrsim_{\log} Q^t/(a^x E^{t-1}sD^t)$. In $H=G[A_D(c),N(c)]$, counting the two leaves of each tuple gives $Q(H)\gtrsim m_c s^2/(W/D)^{t-2}$ by applying to each leaf pair the bound $(k)_t\le C_t (W/D)^{t-2}\binom{k}{2}$, with $k$ its common degree. Hence $Q(H)\gtrsim_{\log} sQ^2/(a^x E D^2)$. Also $e(H)\lesssim a^u W/D$ and $\Delta(H)\lesssim (W/D)J$, $J=\max(1,D^2/W)$. The local ratios satisfy
$$
 \Delta(H)e(H)/Q(H)\lesssim_{\log} J/s,\qquad
 Q(H)^t/[e(H)^{2t-1}\Delta(H)]\gtrsim_{\log}s^t/(a^{(t-1)u}J).
$$
Here $a^{x+u}\asymp E$ cancels exactly. The greedy matching and C'' argument applies inside $H$ if $s\gg_{\log}J$ and $s^t\gg_{\log}a^\delta a^{(t-1)u}J$. Take all matching vertices, $\sum e_y^t\ge (\sum e_y)^t/|\mathcal M_t|^{t-1}$ and $\sum e_y^{t-1}\le |\mathcal M_t|^{1/t}(\sum e_y^t)^{(t-1)/t}$ to pay for the collision term $O_t(a^\delta\Delta(H)\sum e_y^{t-1})$. In particular a height $a^{4\varepsilon}$ alone is well below even the $J=1$ sufficient scale $a^{u/2+\delta/2}$ on the small side at $t=2$ for small surplus. This is a limitation of this pinning criterion.

## Reproduction and scope

Run `python3 verify.py` in this directory. It uses the standard library, exact rational arithmetic, and finite simple graphs. The run checks 3,088 orientation and surplus cases, 200 sampling and pin profiles, 97,020 block profiles, and 1,042 finite auxiliary-graph instances, with additional exact pinned-count checks. The rational sweep covers the two orientations, surplus corrections, the dominant thresholds, and the identities for (9) and (11). The finite tests count stars and matchings from actual adjacency sets. Passing these checks verifies those computations. The continuous bounds follow from the inequalities in the text. No Lean theorem for the remaining cases is claimed.
