# What survives a second pin in Erdős 147

**Result.** The proposed induction does not follow from the Phase 2 estimates. The first pin gives a polynomial lower bound on a moment ratio in the indicated upper strip. Rule 2 can use that bound under a local conflict hypothesis. If it empties, it gives a weighted high-codegree obstruction on at least one side. The weight it gives is a higher moment than the weight required by H2-Pin. Even granting the stronger weight and perfect cleaning, the calculated lower bound can fall below one at the very next pin.

There is a gain in the lower strip. With equal buckets and the heavy-bucket hypothesis of H2-Pin, counting only active source matchings gives, at odd degree five,
\[
 R_{\rm eff}(H_c)\ \gtrsim_{\log}\ 
 \frac{s_3^2(Q_4/E)}{D\min(\Delta,D^2)}.
\]
At the zero-slack scale this gives a positive exponent whenever
\(2\tau_3>\min(D_0-1/5,3D_0-4/5)\). In particular it gives a floor throughout \(1/5\le D_0\le4/15\) for positive fixed \(\tau_3\). This is a fiber-size estimate. The prism embedding and the two proposed unconditional strip closures remain open.

## 1. Finite identities for one step

Use disjoint vertex parts, simple edges, unordered simple four-cycles and unordered matchings. Write \(t=(r-1)/2\). A state consists of the current bipartite graph, the old pins on each side, and, when needed, a symmetric relation between *opposite edges* of four-cycles. For the two-color case let the relation be bipartite between edge classes of sizes \(e_i,e_j\), and write \(Z\) for its edge count. In the one-color case use two copies of the edge set and the symmetric directed relation, so \(Z=4Q\) for all opposite pairs of a graph with \(Q\) four-cycles. Use a single copy of the matching graph, or its bipartite double cover with conflicts evaluated on underlying vertices. A conflict-free cycle in the cover still projects injectively when all its host endpoints are distinct.

For a source matching \(y\) of size \(t\) in class \(i\), let \(B_y\) be the graph of edges in class \(j\) related to **every** member of \(y\). Put \(x_y=e(B_y),\ h_y=\Delta(B_y)\), zero for an empty graph. Two matchings are adjacent in the auxiliary graph precisely when all their cross pairs are related. Its degree at \(y\) is \(m_t(B_y)\), the number of unordered \(t\)-matchings in the fiber. Write \(S_i=\sum_y x_y\), \(N_i=|\{y:x_y>0\}|\). The ratio in direction \(i\to j\) is \(R_i=\sum x_y^t/\sum x_y^{t-1}\) when the denominator is nonzero.

* For each target edge \(f\) write \(z_f\) for its relation-degree and \(J_f\) for its graph of related source edges. Double counting gives \(S_i=\sum_f m_t(J_f)\) exactly. Of \(z_f^t\) ordered tuples, at most \(t(t-1)\Delta(J_f)z_f^{t-1}\) have a collision, by fixing two positions and the first edge. Thus if \(t(t-1)\Delta_i e_j/Z\le1/2\), where \(\Delta_i\) bounds all \(\Delta(J_f)\), Hölder and Jensen give \(S_i\ge Z^t/(2t!e_j^{t-1})\). Indeed \(\sum z^{t-1}/\sum z^t\le e_j/Z\). The exact double count remains available when this test fails.
* Moment log-convexity gives \(R_i\ge S_i/N_i\). Write \(A_i,B_i\) for the endpoint supports of class \(i\), and \(d_i,k_i\) for its maximum row and column degrees. In the underlying host put \(J_{ij}=H[A_i,B_j]\) and write \(e_{ij},d_{ij},k_{ij}\) for its edges, maximum row degree and maximum column degree. **Every active matching has a common neighbor of its rows in \(B_j\)**, the column endpoint of any edge in its fiber. For a fixed such column choose the rows among its neighbors, then choose the source edges incident to the rows. Summing, with the transposed bound as well, gives
\[
 N_i\le \frac1{t!}\min\{e_i^t,\ d_i^t k_{ij}^{t-1} e_{ij},\ k_i^t d_{ji}^{t-1} e_{ji}\}.
\tag{1}
\]
In one induced class all three edge sets coincide. In the two row buckets of H2-Pin, \(J_{ij}\) is contained in class \(i\), and \(J_{ji}\) in class \(j\). In particular the last term generally needs **target** row degrees. The argument still holds after filtering on both diagonal codegrees. Removing isolated vertices alone leaves every term of the moment sums unchanged.
* For any symmetric auxiliary subgraph \(F\), put \(M_F(y)=\max_v|\{y'\in N_F(y):v\in V(y')\}|\). The precise conflict test is the Phase 2 subgraph-core Theorem 1(a), \(e(F)>2t n^\delta\sum_y M_F(y)\), or a surviving Rule 2 graph with every local fraction at most \(1/(2t n^\delta)\). Use the ambient size parameter throughout, allowing a constant-factor enlargement for two copies. For all sufficiently large sizes in the embedding lemma this gives the specified conflict-free cycle. On the full auxiliary graph, \(M(y)\le h_y x_y^{t-1}/(t-1)!\) by fixing an edge at the conflicting vertex. This bound applies at *both* endpoints in different classes.

Here is the failure statement for all odd degrees. Use \(L=2t n^\delta\) if the full-graph sufficient test fails, or \(L=\lceil 2t n^\delta(1+\log |V(\mathcal A)|)\rceil\) if using only an empty execution of Rule 2. In the latter case each selection at \(y\) removes more than a \(1/(2t n^\delta)\) fraction of its remaining incident edges, so at most \(L\) vertices were selected there. Charge each deleted auxiliary edge at the endpoint that deleted it. In either case \(e(\mathcal A)\le L\sum M(y)\). If there are no positive fibers, the iteration stops without a new star. Otherwise define \(C=t(t-1)+2tL\). Counting unordered matchings as above gives
\[
 A:=\sum_y x_y^t\le C\sum_y h_y x_y^{t-1},\qquad
 \sum_{y:\ h_y\ge R/(2C)}h_y^t\ge A/(2C)^t,
 \quad R=A/\sum_y x_y^{t-1}.
\tag{2}
\]
The second inequality discards at most \(A/(2C)\) from the mixed sum and applies Hölder to what remains. Sum over both classes in the bipartite case, so \(R\ge\min_i R_i\); one cannot prescribe the direction witnessing failure. The logarithm in the empty-peeling version matters when comparing it with a C'' test at the same threshold.

Pick a vertex attaining \(h_y\). If it is a row, its \(h_y\) neighbors also neighbor all \(t\) source rows. In a left-pinned graph every such neighbor is adjacent to all earlier left pins. In particular after one left pin this certifies a common neighborhood of \(c_1,a_1,a_2,c_2\) at \(t=2\). If it is a column, the common neighbors instead lie in the current left side: it certifies a **restricted triple of columns**, without putting \(c_1\) into that triple. After a link pin there is an old pin of each color and either orientation extends the corresponding pinned tuple. These facts also hold after arbitrary edge deletions because all retained edges belong to the original graph.

## 2. Updating the state, including cleaning

At stage \(j\) retain pins \(P_U,P_W\), disjoint from the live vertices, with \(A_j\subseteq N_G(P_W), B_j\subseteq N_G(P_U)\), and \(P_U\times P_W\subseteq E(G)\). An empty intersection of constraints means the whole part. Apply Rule 2 directly to this state if desired. To use fresh clean caps for the next H2-Pin, run `clean_c4` on the **current underlying graph** before measuring the new moment and buckets. Its exact guarantee for a nonempty graph on \(m\) vertices is
\[
 F\subseteq H_j,\quad e(F)\ge e(H_j)/2,\quad
 \max_{f\in E(F)}c_4^F(f)\le16\log(m)\,Q(F)/e(F).
\tag{3}
\]
The factor eight converting labeled cycles to unoriented cycles cancels. Set \(e=e(F),\ V=4Q(F)/e\), and let \(u\) be an upper bound on the maximum edge load in \(F\). Rebuild any colored relation and recompute its mass. Alternatively use the original current graph with its inherited load cap and its actual \(Q\). No step may simultaneously use the fresh cap and the pre-cleaning moment without a retention estimate.

For a new row root \(c\in F\), let \(b=\deg_F(c)\), \(A_i=\{a\ne c:D_i\le d_F(c,a)<2D_i\}\), and take the new graphs \(F_i=F[A_i,N_F(c)]\). Add \(c\) to \(P_U\), exchange roles for a column pin. For distinct dyadic buckets the row classes are disjoint. The following are finite, stage-independent update rules:
\[
 d_i<2D_i,\quad k_i\le\min\{\Delta_{\rm opp}(F),u/(D_i-1)\},\quad
 e_i\le b k_i \quad(D_i\ge2).
\tag{4}
\]
Here \(d_i,k_i\) denote the maximum row and column degrees. For a column \(w\in N(c)\), every row adjacent to \(w\) produces at least \(D_i-1\) cycles on \(cw\). One can use actual degrees in (1). If \(T_c\) ordered, **distinct** row tuples with entries in their specified buckets have at least \(s\ge2\) common neighbors together with \(c\), they supply \(T_c\binom{s}{2}\) ordered-tuple/unordered-column-pair incidences. In equal buckets this yields
\[
 Q(F_1)\ge T_c\binom{s}{2}/(2 k_1^{t-2}).
\tag{5}
\]
Fix the first two rows and the column pair. There are at most two orders and \(k_1^{t-2}\) completions per four-cycle. With arbitrary unequal buckets, select **any two distinct tuple positions** \(i,j\). Once their rows and a column pair are fixed, every other position \(\ell\) has at most \(k_\ell\) choices, since its row neighbors the first column. A rectangle in distinct classes gives two opposite-edge pairs and the two row roles are fixed. In equal classes it gives four ordered opposite-edge pairs and at most two row orders. In both cases
\[
 Z_{ij}\ \ge\ \frac{2T_c\binom{s}{2}}{\prod_{\ell\ne i,j}k_\ell}.
\]
This also handles repeated bucket scales in different positions. Conditions on the *parent* relation need not be imposed on the child relation when running C'' on the underlying child host.

For transparent scale formulas, let \(T=\sum_c T_c\) in one orientation, \(\beta=T s\prod_i D_i/(e V^t)\). Select a root maximizing \(T_c/\deg_F(c)\) over positive degrees. Since their sum of degrees is \(e\), \(T_c s\prod_iD_i\ge\beta b V^t\). This weighted selection avoids assuming that the pinned graph is almost regular. Distinct tuples and a lower bound on this **linear** bucket mass are hypotheses. In the original almost-regular host, the collision estimate in §1 discards a vanishing fraction even relative to a fixed inverse-polylogarithmic bucket if \(\Delta e/Q\) is polynomially small. This justifies passing from the raw edge power to distinct source rows there. It must be checked again after cleaning. The exact inequalities (1), (3)–(5), with the new state in place of the old, give a recursion with observable inputs.

In particular, if \(u=O(V\log n)\), \(D_i^2\le u\), the equal-bucket specialization has \(k\lesssim u/D\), \(Q'\gtrsim_t \beta b s V^t/(D^2 u^{t-2})\). Its degeneracy ratio \(\Delta'e'/Q'\lesssim_t (u/V)^t/(\beta s)\). When this is sufficiently small, (1) gives
\[
 R'\ \gtrsim_{t,\log}\ \frac{\beta^t s^t V}{D\min(b^{t-1},D^t)}.
\tag{6}
\]
Indeed insert \(Z'=4Q'\), \(e'\lesssim bu/D\) and \(t!N'\lesssim\min((bu/D)^t,\,b u^t)\) into \(R'\ge Z'^t/(2t! e'^{t-1}N')\). For all \(t\ge2\) the two-position rectangle count above gives the mixed-bucket version
\[
 R_{i\to j}'\gtrsim_{t,\log}
 \frac{\beta^t s^t V}{D_j\min(b^{t-1},D_i^t)},\qquad
 \frac{\Delta_i e_j}{Z_{ij}}\lesssim_t \frac{(u/V)^t}{\beta s}.
\tag{7}
\]
Indeed \(Z_{ij}\gtrsim_t\beta b s V^t/(D_iD_j u^{t-2})\). Form a graph on **monochromatic \(t\)-matchings** on each side of this two-class relation, and insert this rectangle count in §1. The same formula with \(i,j\) exchanged controls the reverse direction. Thus the choice of two positions can optimize the weaker direction. Tuple positions discarded in making rectangles cost their column degree caps, while the matching size used to produce the target remains \(t\).

**Two missing induction hypotheses.** First (2) forces a high star and a lower bound on the sum of its \(t\)-th powers. It does not say that the corresponding bucket supplies \(\beta\gtrsim1/\mathrm{polylog}(n)\). Explicitly at \(t=2\), for a dyadic bucket of local stars of degree \([s,2s)\) choose one center per matching of the selected direction and orientation. If the bucket carries \(B=\sum h_y^2\), it has at least \(B/(4s^2)\) matchings. A fixed center and ordered row tuple can serve at most \(4D_1D_2\) of them, by choosing the opposite endpoints in the respective pair intersections. Thus \(T_c\) summed over centers gives \(T s D_1D_2\ge B/(16s)\). Larger ambient common neighborhoods can be bucketed separately; using local \(s\) gives a valid lower bound. Applying (2) and dyadic pigeonholing costs a factor \(C^2\mathrm{polylog}(n)\) in \(B\). Even when \(S=\sum x_y\asymp e V^2\), this recovers only a fraction of order \(R/(s C^2\mathrm{polylog}(n))\) as a guaranteed lower bound for the next linear bucket. The loss can be polynomial. For general \(t\) the same counting gives \(T s\prod D_i\gtrsim_t B/s^{t-1}\) from \(B=\sum h_y^t\) in the selected class. Secondly, (3) guarantees neither retention of \(Q\) nor either directional moment. Section 4 gives a graph where every permissible cleaning loses the polynomial four-cycle surplus. One can test a new degree slice or use the inherited cap without cleaning. Neither operation supplies a fresh relative cap and cycle lower bound for free.

One can carry the higher moment directly instead of introducing \(\beta\). At \(t=2\), bucket the orientation, direction, local \(h_y\), and the two actual center/row codegrees in the current underlying graph. There are \(J=O(\log^3 n)\) choices including the two orientations and directions. Some bucket of high stars from (2) has \(B\ge A/((2C)^2J)\). Use its chosen centers and distinct source row pairs, and select the root in proportion to degree as above. Each such pair has at least \(s\) common columns with its center. For \(R/(2C)\ge4\), (5) or its cross-rectangle version yields, in the **next** relation,
\[
 Z'\ \gtrsim\ \frac{b A}{e C^2 J D_1 D_2}.
\tag{T}
\]
Here \(e\) is the edge count of the current underlying graph. This follows by multiplying the preceding lower bound on \(T\) by \(b/e\) and by \(\binom{s}{2}\); for equal buckets count both row orders at most twice. Equation (T) only uses (2) on the graph whose buckets are being counted. It is an alternative to postulating linear mass at each stage. Its right side has no extra factor \(s\). In the general equal-bucket case the corresponding cycle floor is proportional, up to constants and the number of buckets, to \(b A/(e C^t D^t s^{t-2} k^{t-2})\). This comes directly from the multiplicity bound and (5).

For a finite example take the graph \(K_{3,m}\): every two-matching there has fiber \(K_{1,m-2}\), so \(R=m-2\) and the auxiliary graph has zero edges. It is \(K_{4,4}\)-free for all \(m\). Its degeneracy ratio is of constant order; it illustrates the high-star inference alone.

If a sequence really supplies fresh pins and at least \(q-|P_W|\) live columns at the first time \(|P_U|=q\), the pins and these columns with \(P_W\) form \(K_{q,q}\). The transposed statement is identical. At most \(2q-1\) successful pins suffice if enough opposite vertices persist. Freeness only excludes that terminal condition. Stars can reverse orientation, and the moment and common-neighborhood sizes must be proved anew along the path.

## 3. Exponents at five and the lower strip

Let \(E=n^{8/5+\varepsilon},\ \Delta\lesssim n^{3/5+\varepsilon},\ Q\asymp n^{12/5+4\varepsilon}\). Take the H2-Pin heavy-bucket assumption, hence inverse-polylogarithmic \(\beta\), and \(D=n^{D_0}\). Formula (6) gives the exponent floor, up to logarithms,
\[
 2\tau_3+\tfrac45+3\varepsilon-D_0-
 \min(\tfrac35+\varepsilon,2D_0).
\tag{8}
\]
This includes the claimed \(1/5+2\varepsilon+2\tau_3-D_0\) and improves it for \(D_0<(3/5+\varepsilon)/2\). For example \(D_0=1/4\) gives \(1/20+2\tau_3+3\varepsilon\). A uniform fiber degree cap below this floor by the factor in (2) suffices for C''. No such cap is automatic.

**A second pin can lose the gain even on favorable scalar inputs.** Set \(\varepsilon=0\) in leading powers, take \(D_0=.32,\ \tau_3=.065\). The first pin's saturated bounds give exponents \(b_1=.60,d_1=.32,k_1=.48,e_1=1.08,Q_1=1.625,V_1=.545,R_1\ge n^{.010-o(1)}\). Here and in this example numerical symbols for sizes stand for their base-\(n\) exponents. Grant retention of all first-pin cycles, \(\beta=1\) up to constants, a clean cap at exponent .545, and a heavy star at exponent .010. A **column** pin is allowed. Its root degree exponent is .48. Take new pair bucket exponent .23 (below .545/2). The column cap after swapping sides is \(\min(.32,.545-.23)=.315\), and (4)–(5) give \(e_2\le n^{.795+o(1)},\ Q_2\gtrsim n^{1.120-o(1)}\). The degeneracy margin is still .010. Even counting only active matchings, the guaranteed exponent in (6) is
\[
 2(.010)+.545-.23-\min(.48,.46)=-.125 .
\]
The transposed term of (1) is weaker here. Since positive fibers have integral size, the actual \(R_2\) is always at least one if defined. The negative exponent means that this calculation yields no polynomial gain over one. This is a failure of the scalar implication, not a constructed ambient extremizer. Strict margins persist for sufficiently small positive perturbations of \(\varepsilon,\delta\). Having an actual positive ratio arbitrarily far above these lower bounds would require another argument.

**Cross-side buckets and links.** On \(\Gamma_{D_U,D_W}\), the diagonal involving the star center on the large-codegree side has scale \(D_W\) for *each* matching edge. The other diagonal has scale \(D_U\). A star in that orientation produces an equal-\(D_W\) first pin. It does not justify putting \(D_U\) into one of the same-side denominator factors of (7). In particular each leaf has a low-codegree relation to the original opposite matching endpoints; that fact gives no upper bound on the codegree of two leaves chosen after discarding those endpoints. Formula (2) does apply with the two colors and on the restricted relation itself, with both moment directions retained.

For an edge pin, count the same distinct tuple with three distinct columns, designating the first as \(w_0\). Some edge \((c,w_0)\) has at least \(T s(s-1)(s-2)/e\) such ordered incidences for \(s\ge3\). In each bucket of its link, \(e_i\le u\), row degree \(<2D_i\), column degree \(\le u/(D_i-1)\) since each row uses at least \(D_i-1\) cycles on the pinned edge. The same two-position projection now gives \(Z_{ij}\gtrsim_t\beta s^2 V^t/(D_iD_j u^{t-2})\) for \(s\ge4\). Each tagged triple of columns leaves a pair in the link, where each discarded row position has at most \(u/(D_\ell-1)\) choices. Hence the collision ratios are at most \(O_{t,\log}(D_j/(\beta s^2))\) and its reverse. If both are small, each directional average is \(\gtrsim_{t,\log}\beta^t s^{2t}V/(D_iD_j)^t\). Dividing by the two target degree bounds recovers a sufficient embedding test \(\beta^t s^{2t}\gg_{t,\log} n^\delta\max(D_i^tD_j^{t-1},D_i^{t-1}D_j^t)\), subject to the collision tests and \(D_\ell^2\le u\). This holds for any two chosen positions. At \(t=2\), \(Z\gtrsim\beta s^2 V^2/(D_1D_2)\). In equal buckets the **formal** proxy \(Z^2/e_L^3\) is at least \(\gtrsim_{\log}\beta^2 s^4 V/D^4\); conversion to a fiber average by the collision bound in §1 requires \(\Delta_L e_L/Z\) small. The available bound is \(O_{\log}(D/(\beta s^2))\), not automatically small above \(\tau_3>D_0-1/5\). At \(D_0=.32,\tau_3=.13\) the proxy exponent is +.04 while the *upper bound* on the collision ratio has exponent +.06. For an exact illustration, the link at an edge of \(K_{3,m+1}\) is \(K_{2,m}\). Its proxy grows linearly in \(m\), but every opposite-edge neighborhood is a star and \(S=0\). This tests the proxy implication alone. At zero slack on \(1/5\le D_0\le1/3\), \(\tau_3>D_0/2\) suffices for both a polynomial proxy and this collision test. Accessing the smaller threshold requires a separate collision bound. The light–heavy conditions in H2-Link-LH do exactly this in their stated regimes; an edge pin does not extend them to this whole strip.

**Separation and feedback.** At the benchmark the cap of (4) is \(e(H_c)\lesssim_{\log} n^{1.40+4\varepsilon-D_0}\). The Phase 2 Separation Theorem, where applicable to the same slice and root, also bounds it by \(n^{1.20-.5\varepsilon+3\delta}\). Use the minimum. For fixed \(D_0>.20\) and sufficiently small \(\varepsilon\) the local cap is already stronger. In unequal buckets the separation statement is for the larger bucket; an upper bound there alone is not a simultaneous improvement to both directional denominators.

Even if all relevant stars obeyed the proposed residual upper bound \(s_3\le n^{(D_0-.20)/2}\), it can exceed the original average floor \(n^{5\varepsilon}\) by a power. For example \(D_W=n^{.32},\tau_3=.03,\varepsilon=.0001\) permits such stars, has a negative exponent in (8), and lies below the Phase 2 Theorem 3 codegree cliff (the high threshold must exceed \(\Lambda\sqrt{D_W}\)). For the quadratic-triple obstruction the crude uniform cap gives \(\sum h_y^2\le s_3\sum x_y\), which contradicts (2) only when the cap is sufficiently small relative to \(R/C^2\); the mixed inequality in (2) already tests the stronger \(R/C\). Agent 3's low-diagonal argument controls the same-side contribution; the term with \(D_W^2\) is still present. The unconditional Phase 2 Theorem 3 four-cycle threshold \(161/65+3\varepsilon\) also exceeds the benchmark here. These comparisons exhibit the missing inequalities, without asserting simultaneous realizability of all Phase 2 extremal parameters.

There is also a positive conditional feedback test on the pin itself. If *both* orientations of every fiber used by the child have degree at most \(n^\sigma\), (2) and (8) force the embedding whenever the exponent in (8) exceeds \(\sigma+\delta\) by a fixed margin. A global maximum bound on all triple codegrees is sufficient for this hypothesis by containment of neighborhoods. For example, imposing the suggested **uniform** bound \(\sigma=(D_0-1/5)/2\) gives a gain at zero slack for \(D_0<9/35\), even before counting \(2\tau_3\): \(4/5-3D_0>(D_0-1/5)/2\). One must allow room for \(\delta\) and logs. An upper bound only on buckets dominating the original failure does not bound exceptional triples inside a selected pin.

## 4. A cleaning obstruction with all edges active

There are \(K_{8,8}\)-free pinned-shaped graphs \(H\) with one dyadic row degree, every edge in a four-cycle and in a relation-star with two disjoint leaves, \(Q(H)/(\Delta H\,e(H))\to\infty\) and \(Q(H)^2/e(H)^3\to\infty\), for which **every** output permitted by (3) has \(Q(F)^2/e(F)^3=o(1)\). In this display \(\Delta H\) denotes the maximum degree. Here are the details.

Take \(m=2^{3k}, D=m^{2/3}\). On two parts of size \(m\) take a binomial bipartite core with edge probability \((3/2)m^{-1/3}\). With probability tending to one all degrees belong to \([D,2D)\) by the binomial tail bound and a union bound. Every two distinct vertices on the same side also have at least \(m^{1/3}\) common neighbors by the same argument, since their mean is \((9/4)m^{1/3}\). These properties give \(Q\gtrsim m^{8/3}\) and put each edge in a rectangle with two disjoint opposite-edge choices (choose distinct adjacent rows at its column, then distinct common columns). The expected number of \(K_{8,8}\)'s is \(O(m^{16-64/3})=o(1)\). Fix such a core, of \(\Theta(m^{5/3})\) edges. Pad it by disjoint copies of \(K_{3,D}\), the three vertices on the row side, until the total edge count is \(\Theta(m^{41/24})\). The padding has the same row bucket and every padding edge likewise has two disjoint opposite-edge choices. Adding one external row adjacent to every live column realizes \(H\) exactly as its dyadic pin in a \(K_{9,9}\)-free parent. This parent is used only to realize the shape; no ambient regularity or extremality is asserted.

Before cleaning the two surplus exponents in \(m\) are at least \(7/24\) and \(5/24\), respectively. In any output \(F\), at most \(O(m^{5/3}\log m/e(F))Q(F)=o(Q(F))\) cycle incidences can lie on core edges by (3). All remaining cycles are in padding, whose total four-cycle count is \(O(e(H)D)\). Thus \(Q(F)^2/e(F)^3=O(D^2/e(H))=O(m^{-3/8})\). This example distinguishes preservation of edges from preservation of the four-cycle proof input even after inactive vertices have been discarded. Selecting a special core instead of enforcing half-edge retention is a different possible lemma. Indeed the core of this example can be recovered by column degree. The example does not disprove that strategy in general.

## 5. Verification and the Test #19 normalization

Run `python3 -B verify.py` in this directory. It checks finite identities by explicit enumeration on small hosts and tests exponents with rational arithmetic. The cleaning obstruction is an asymptotic existence proof above. The script runs the heavy-edge deletion on a finite concentrated-cycle host and uses exact component counts to check an all-active, padded characteristic-two example. No finite pass establishes an asymptotic embedding.

The Test #19 construction in the [original exponent script](../../general-odd/check_exponents.py#L356) allows overlapping norm-graph copies. At the supplied scales the degree within a copy is \(n^{.4275}\), and the sum of copy sizes is \(n^{1.1725}\) per side. Overlap is therefore essential for a balanced host with \(n^{1.6}\) edges. The reported \(.405,.3825,2.4325\) are internal codegree and internal-cycle accounting exponents. The script checks them and both H2 threshold comparisons. The inequality \(2(.45)<1\) alone does not certify biclique freeness of an overlapping union: even copies having one vertex on each side can assemble an entire biclique. The verification makes no freeness or regularity inference about unspecified overlaps. For an actual characteristic-two instance, the norm of every nonzero element of \(\mathbb F_{2^{19}}\) is one, so its bipartite norm graph is complete bipartite minus the diagonal. This large finite instance admits exact counts by symmetry, including after a pin. Blow-up and cluster checks use deterministic finite instances of the two block constructions and check both orientations. For a full blow-up, one block already contains \(K_{d,m}\), and hence a fixed \(K_{q,q}\) as soon as \(\min(d,m)\ge q\). In the cluster construction with row support exponent \(.6+\tau/2\), block width exponent \(\tau\), and within-block edge probability \(n^{-\tau/2}\), the expected common-neighborhood exponents for three fixed supported rows and three fixed columns are \(-\tau/2\) and \(.6-\tau\) respectively. These are conditional expectations within one block, not upper bounds on maxima. The numerical corner describes a set of bounds; its graph realizability remains unresolved.

Source sections: [H2-Pin, H2-Link and H2-Link-LH](../../phase2/h2-generalization/README.md), [quadratic obstruction and separation](../../phase2/adversarial-extremizer/README.md), [Rule 2 and the cliff](../../phase2/subgraph-core/README.md), and [the Lean statement of clean_c4](../../../../open-math-agents/reductions/Erdos147.erdos_147.variants.cubic.R1.lean#L976).
