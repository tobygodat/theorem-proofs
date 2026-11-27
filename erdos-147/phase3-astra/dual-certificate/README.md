# Small covers of the matching auxiliary graph

**Verdict.** The balanced strip $n^{12/5+4\varepsilon}\le Q_4\le n^{86/35}$ remains open. The equivalence in the brief has a quantifier error. An arbitrary small cover can coexist with both a surviving Rule 2 core and a successful C'' witness. For certificates with an existential quantifier, there is a global fractional dual with an integrality gap at most eight. A switching count forces large matchings on three-edge path roots inside the strip. An asymmetric family shows why controlling reverse incidences matters.

Throughout, $G=(U,W;E_G)$ is simple, $E=|E_G|$, $Q=\#C_4(G)$, and $\Delta=\Delta(G)$. Vertices of $\Gamma\subseteq\Gamma_{C_4}$ are host edges. For a host two-matching $y=\{e,f\}$, let $H_y$ be the host graph with edge set $N_\Gamma(e)\cap N_\Gamma(f)$. Write $H_y^0$ for the full-$\Gamma_{C_4}$ link. The simple graph $A$ joins $y,z$ when $z$ is a two-matching of $H_y$. Write $S=\sum_y e(H_y)$, $Y=\mathcal M_2(G)$, and $b(A)$ for the least integer cover budget. A cover chooses host vertices at each $y$ and hits every auxiliary edge from at least one end. Isolated host vertices in a link never need to be selected.

## 1. Which duality holds

In Phase 2, Theorem 1(c)(3) refers to **the sets selected during the run**. An edge is deleted precisely when one of those sets hits its other end. Thus empty termination implies $b(A)\le K$, where $K=\lceil16n^\delta\log n\rceil$. Nonexistence of an arbitrary cover of that size suffices to force survival. The reverse implication with arbitrary sets is false. Part (2) of that theorem uses a stronger exponent and does not assert it.

For example, in $G=K_{m,m}$ every full link is $K_{m-2,m-2}$. A uniformly sampled neighbor contains any particular available vertex with probability $2/(m-2)$. Hence $e(A)/\sum_y M_A(y)=(m-2)/4$. Take $m=n=48$ and $n^\delta=2$. The C'' threshold is $8$, the ratio is $11.5$, and every heavy-star fraction is $1/23<1/8$, so peeling never starts. Nevertheless choosing the available left side at each $y$ costs just $46\le K$. For fixed $0<\delta<1$, the same example with $m=\lceil20n^\delta\rceil+2$ and padding to $n$ gives both properties for arbitrarily large $n$. These examples address the asserted formal equivalence. They do not meet the strip hypotheses.

The integral optimization also has an exact orientation form. Assign each auxiliary edge to one endpoint. At each $y$, form the hypergraph with hyperedges $V(z)$ for the edges $yz$ assigned to $y$. Then $b(A)$ is the minimum, over assignments, of the maximum transversal number of these hypergraphs. A certificate assigns each edge to a covering end, and conversely local transversals give a certificate. Each hypergraph has uniformity four, so its matching number bounds its transversal number from below and four times its matching number bounds it from above (take the vertices of a maximal matching).

**The fractional dual.** Give each $(y,v)$ a nonnegative weight $x_{yv}$, bound every row sum by $b$, and for every $yz\in A$ impose
$$
 \sum_{v\in V(z)}x_{yv}+\sum_{v\in V(y)}x_{zv}\ge1.
$$
Minimize $b$, calling the optimum $b_f(A)$. For nonempty $A$ and nonnegative auxiliary edge weights $w$, put $L_y(v)=\sum_{z:v\in V(z)}w_{yz}$. Then
$$
 b_f(A)=\max_{w\ne0}\frac{\sum_{yz\in E(A)}w_{yz}}{\sum_y\max_v L_y(v)},
 \qquad b_f(A)\le b(A)\le\lfloor8b_f(A)\rfloor.                 \tag{1}
$$
For the identity, let the dual variable on each edge requirement be $w_{yz}$ and the variable on each row budget be $p_y$. The dual maximizes total edge weight subject to $L_y(v)\le p_y$ and $\sum p_y\le1$. Finite LP strong duality applies since both programs are feasible with finite optimum. Eliminate $p_y$ and rescale. For rounding, choose all $v$ with $x_{yv}\ge1/8$. Every edge constraint has eight terms, so the chosen labels cover it. Integer covers give feasible fractional rows. Both optima are zero for empty $A$. For $t$-matchings the proof gives the factor $4t$. An unweighted C'' test is a special edge weighting. For example $w=1_F$ with $e(F)>K\sum M_F$ excludes every integer certificate of budget $K$.

There is a converse comparison to the strongest *unweighted* subgraph test, at logarithmic loss. Let $m_A=e(A)>0$ and $\rho=\max_{F\ne\emptyset}e(F)/\sum M_F$. Normalize the optimal $w$ to maximum 1. Weights below $1/(2m_A)$ have total at most $1/2$, at most half the total mass. Partition the remaining weights into at most $j=1+\lceil\log_2(2m_A)\rceil$ dyadic intervals. One interval $[a,2a]$ carries at least $1/(2j)$ of all mass. Its support $F$ has $\sum_y\max_v L_y(v)\ge a\sum_y M_F(y)$, while $2ae(F)$ bounds its mass. Hence $\rho\le b_f(A)\le4j\rho$. This recovers the scale comparison without interpreting a particular peeling history as a universal certificate.

**Two local corrections.** Deleting $k$ vertices from a maximum matching of size $s$ leaves at least $s-k$ matching edges. The guaranteed number of avoiding neighbors is $\binom{s-k}{2}$. At $s=2k$ it is $s^2/8-s/4$, strictly below the proposed $s^2/8$. A link which itself is a matching attains this bound. For $s\ge\max(2k,4)$, $s^2/16$ suffices. In the other direction, a bipartite link of rank $s\ge1$ has a cover of size $s$ by Kőnig. Omitting one cover vertex leaves a star or an empty graph, so $s-1$ labels hit **all two-matchings** there. The matching-deletion lower bound proves that the exact one-ended cost is $(s-1)_+$. More generally it is $(s-t+1)_+$ for hitting all $t$-matchings. In particular ranks at most $K+1$ everywhere suffice for an arbitrary budget-$K$ certificate.

Small rank gives $e(H_y)\le\nu(H_y)\Delta(H_y)$. The converse fails by an arbitrary factor. A star with $m$ leaves and $m$ isolated edges has $e=2m,\Delta=m,\nu=m+1$. Any bipartite graph can occur as a full link by adding two disjoint anchor edges and joining both anchor left endpoints to every old right endpoint, and vice versa. Thus the rank restriction is strictly stronger as a local hypothesis.

## 2. Global congestion and sampling a host matching

For any proposal mass $a_y\ge0$ supported on rows of rank $s_y\ge2$, propose $z$ uniformly from the two-subsets of one chosen maximum matching in $H_y$. Define the incoming load at $z,v$ as the total proposal mass arriving at $z$ from rows containing $v$. Write $B_K(z)$ for the sum of the largest $K$ such loads, adding zeros if needed. A certificate entails
$$
 \sum_y a_y(1-2K/s_y)_+\ \le\ \sum_z B_K(z).                     \tag{2}
$$
Each label at $y$ lies in at most one of its $s_y$ matching edges. A random pair uses this edge with probability $2/s_y$. All unhit proposals must be paid for at their destination, giving (2) by the union bound. The average size of $\mathcal M(v)=\{y:v\in C(y)\}$ does not bound these **weighted incoming** loads. On balanced sides the average is at most $K|Y|/(2n)$. Section 4 gives a graph where a single label pays for all returns.

There is also a test using any host matching $P$ of size $m$. Let $J=\Gamma[P]$, and write $d_{ij}=|N_J(i)\cap N_J(j)|$ for distinct members of $P$. A certificate of budget $K$ forces
$$
 \sum_{i<j} d_{ij}(d_{ij}-1)\le4K\sum_{i<j}d_{ij},\qquad
 \bar d(J)(\bar d(J)-1)\le(4K+1)(m-1).                         \tag{3}
$$
Indeed each row $ij$ has $\binom{d_{ij}}2$ neighbors on this slice. At most $K d_{ij}$ of them can be hit at that end since the members of $P$ are vertex-disjoint. Sum the covering requirement counting each undirected edge once. Cauchy–Schwarz gives $\sum d_{ij}\le(4K+1)\binom m2$, including the zero case. Use $\sum d_{ij}=\sum_i\binom{d_J(i)}2$ and convexity for the second claim.

This gives a quadratic test on the **original edges**. For any fractional host matching $h_e\ge0$ with $\sum_{e\ni v}h_e\le1$, let $m$ bound the matching number of its support. Sample each edge independently with probability $h_e/8$ and keep sampled edges that touch no other sampled edge. For $ef\in\Gamma$, conditional on sampling both, the chance of a conflicting third edge is at most $4/8$ by the four endpoint constraints. Expected surviving $\Gamma$-edges are therefore at least $\sum_{ef\in\Gamma}h_e h_f/128$. By (3) every outcome has at most $m(1+\sqrt{1+4(4K+1)(m-1)})/4$ such edges. This applies to any support, any symmetric bucket and arbitrary correlations between the two certificate ends. The uniform choice $h=1/\Delta$ only bounds $|E(\Gamma)|=O(\Delta^2 n^{3/2}\sqrt{K+1})$. Its exponent $2.7+2\varepsilon+\delta/2$ (up to logs) does not reach the requested strip.

## 3. A matching-number transfer in the strip

Write $P_0\subset Y$ for the roots with at least one cross edge between their two matching edges, i.e. the roots spanning a three-edge path. Let $D$ bound both same-side codegrees on every $\Gamma$-edge (one may take $\Delta$). Fix integers $1\le k<T$. Set
$$
 L=\sum_{\nu(H_y)>k}e(H_y),\qquad
 L_P^0=\sum_{z\in P_0:\nu(H_z^0)>k} e(H_z^0).
$$
Then
$$
 S\le L+(T+1)k|Y|+k\Delta(8Q+2E\Delta)+\frac{4D}{T}L_P^0.      \tag{4}
$$

Here is the switching proof, including the endpoint exclusion. In a row of rank at most $k$, a cover of size $k$ meets at most $k(T+1)$ edges whose endpoints both have degree at most $T$. For any remaining incidence orient the sides so its link edge is $xb$, with $x$ of degree at least $T+1$. Write the anchors $cd,uw$, with $x,c,u$ on the same side. The three host edges $cb,bx,xw$ make $z=\{cb,xw\}$ a path root. Each edge $xv\in H_y$, **except $xb$**, gives $uv\in H_z^0$. Indeed $u$ sees $b,w,v$, and $v$ sees $x,c$. The matching conditions exclude all coincidences with $V(z)$ after discarding $v=b$. Thus $u$ has degree at least $T$ in the switched link.

For fixed oriented path $c,b,x,w$, the number of choices of $d$ is at most $d_G(x,c)\le D$ on a contributing path. The other free choice is $u$. If $\nu(H_z^0)\le k$, every vertex of degree at least $T>k$ belongs to every size-$k$ cover, so at most $k$ choices of $u$ are possible. Over paths with $x\in U$, the sum of $d_G(x,c)$ is at most $\Delta\sum_{x\ne c\in U}d_G(x,c)^2$: there are at most $d_G(x,c)$ choices of $b$ and $\Delta$ of $w$. The sum of the two ordered squared-codegree sums is at most $8Q+2E\Delta$, by expanding $d^2=d(d-1)+d$. For switched rows of rank $>k$ there are at most $e(H_z^0)/T$ choices of $u$ on the specified side. Each $z$ yields at most four oriented paths, including side reversal. These bounds recover every original incidence and prove (4). The change of roots is related to the correlated-matching argument of Jiang, Ma and Yepremyan. Their generalized cube $H_{2,t}$ corresponds to a full link of rank at least $t$. [Jiang, Ma and Yepremyan, Section 3](https://arxiv.org/pdf/1806.02838)

**Consequence for the question about almost all of $S$.** Suppose $E\asymp n^{8/5+\varepsilon}$, $\Delta=O(n^{3/5+\varepsilon})$, and $|E(\Gamma)|\ge n^{12/5+4\varepsilon}/(\log n)^{O(1)}$. Counting disjoint pairs in each $N_\Gamma(e)$ gives $S\ge 2|E(\Gamma)|^2/E-2\Delta|E(\Gamma)|$, since at most $\Delta d_\Gamma(e)$ pairs per row are lost from the quadratic $d_\Gamma(e)^2/2$. For $k=K$, $0<\delta<5\varepsilon$, and the nonempty strip in the brief, $k\Delta(8Q+2E\Delta)=o(S)$ and $kE^2=o(S)$. For the first bound use $86/35+3/5<16/5$, $\delta<5\varepsilon$, and the lower bound $S\ge n^{16/5+7\varepsilon}/(\log n)^{O(1)}$. If $L<S/2$, take $T=\lfloor S/(8kE^2)\rfloor$. The use of (4) further requires $T>k$, so take **$2\delta<5\varepsilon$** here (including the Phase 2 choice $\delta=\varepsilon/4$). For large $n$,
$$
 L_P^0=\Omega\!\left(\frac{S^2}{kD E^2}\right).                \tag{5}
$$
This forces actual large matchings on path roots even if almost all source mass is on small links. It need not force a positive *fraction* of $S$. Moreover the switched pair $uv\sim cb$ needs the new same-side codegrees of $u,c$ and $v,b$; neither membership test follows from the original dyadic constraints.

Each marked path-root incidence is a $K_{3,3}$ missing at most one edge. More precisely let
$$
 Z=\sum_{\text{host squares }(a_1,a_2;b_1,b_2)}
 (d_G(a_1,a_2)-2)(d_G(b_1,b_2)-2).
$$
Then $\sum_{z\in P_0} e(H_z^0)\le4Z\le2\sum_{z\in P_0} e(H_z^0)$. Count a link edge together with the choice of an internal cross edge of its root. The two endpoints of the link edge and of the chosen cross edge form the central square. Choose the two extra vertices independently from the two common neighborhoods, excluding that square. Four choices of which central left and right vertices form the chosen cross edge invert this count. Each root has one or two cross edges. Thus (5) also lower-bounds a mixed, square-weighted codegree moment. Replacing $L_P^0$ by $S$ in (4) would discard the main structural information.

### Reverse hits after switching

The same count gives a direct implication for the labels. Let $k$ be the actual budget and $T\ge k+2$. Let $P$ count oriented three-edge paths in the proof of (4), over both choices of side. For each such path $p=(c,b,x,w)$ retain every **distinct** high-incidence choice $u$ for which $u\notin C(z)$, writing $a_p$ for their number. Only source rows of rank at most $k$ are used. Let $B=\sum_p a_p$. Then
$$
 DB\ \ge\ S-L-(T+1)k|Y|-k\Delta(8Q+2E\Delta).
$$
Indeed, deleting $u\in C(z)$ costs at most $k$ choices per path before multiplying by $d_G(x,c)$, exactly as in (4). For each remaining $u$ the switch supplies at least $T-k$ distinct $uv$ in $H_z^0-C(z)$. Each two of the $a_p$ left-side choices make at least $(T-k)(T-k-1)$ two-matchings there, by taking different right endpoints. Side reversal gives the identical estimate.

Let $R$ count ordered $(z,y')$ with $z$ a path root, $y'\in\mathcal M_2(H_z^0-C(z))$, and **either** $zy'\notin A$ **or** $V(z)\cap C(y')\ne\varnothing$. A certificate forces every proposed pair into this count. At most four paths represent each $z$. If $P>0$,
$$
 R\ \ge\ \frac{(T-k)(T-k-1)}4\sum_p\binom{a_p}2
 \ \ge\ \frac{(T-k)(T-k-1)}8\max\{0,B^2/P-B\}.                 \tag{6}
$$
Here $P\le2E\Delta^2$ by choosing the oriented middle edge and its two extensions. For a full-auxiliary certificate every contribution is an actual reverse hit at $y'$. For the asymmetric bucket, (6) displays exactly where missing bucket edges can absorb this lower bound. For example at the lower endpoint, if $D\le n^{1/3+O(\varepsilon)}$ and the three error terms consume at most a fixed fraction of $S$, the leading exponents of $S/D$ and $P$ are at least $43/15$ and at most $14/5$ respectively, with gap $1/15$ at $\varepsilon=0$. This does not bound the available reverse charges.

## 4. An asymmetric bucket with a budget-one certificate

Let $s\ge8$. Take core edges $a_0b_0,a_1b_1$, spoke edges $c_i d_i$ for $1\le i\le s$, and all $a_jd_i,c_i b_j$. For each $(j,i)$ add three private left vertices joined just to $b_j,d_i$. Use the genuine bucket $d_U\in[2,4$,\ d_W\in[4,8

The only eligible right pairs are $b_j,d_i$, of codegree five. The two core right vertices have codegree $s$, and distinct spoke right vertices have codegree two. For each eligible pair its five common left neighbors are $a_j,c_i$ and the three private vertices. Every pair among the five has left codegree two. Thus the bucket consists exactly of opposite edges in the indicated $K_{5,2}$ blocks.

The center $y_*=\{a_0b_0,a_1b_1\}$ has link exactly the $s$-edge spoke matching. Every other root on the two core right vertices has link supported on at most one spoke column, since any choice other than $a_jb_j$ on a core column is attached to only one block with that core column. Every root on two spoke columns has link supported on at most the two core right vertices. A mixed root has empty link. Consequently $A$ is just the star with $\binom s2$ leaves and isolated vertices. All leaves may select $a_0$, and the center selects nothing. This proves $b(A)=1$ for all $s$. Each leaf contributes at least two to $S$, while the center contributes $s$. All other rows have rank at most two. Hence the $S$-fraction on rank at most two tends to one.

This family is 3-degenerate by deleting private vertices first and then the spoke vertices. It is $K_{4,4}$-free. Every subgraph on sides $a\le b$ has at most $3(a+b)\le6b$ edges, below the Phase 2 density cap for sufficiently large $a$ (on $b\le a^{3/2}$, $(ab)^{4/5}\ge b\sqrt a$). Thus **yes** to the small-rank-mass question under just freeness and absence of density increment. The family has only $O(s)$ edges on $O(s)$ vertices and fixed bucket scales. It does not answer the question under regularity, the required edge count, polynomial codegrees and dominant-bucket mass together. It provides a concrete failure of the proposed inference from reverse charging alone.

## 5. The named host families

**Growing $W$-blowup.** One twin block induces $K_{a,m}$ with $m=n^\tau$, $a\asymp n^{3/5+\varepsilon}$. On a square $K_{h,h}$ inside it, $h=\min(a,m)$, restricted matching rows have link rank $h-2$. The calculation in Section 1 and (1) force budget at least $(h-2)/4$ on the full auxiliary whenever this block exists. This excludes the proposed budget for $\tau>\delta$ in the source range. A certificate on a selected bucket is excluded by this argument only if it retains the slice. In particular the two host codegrees must be measured in the ambient graph.

For the Phase 2 random quotient with fixed $0<\tau<1/5$, the same conclusion **does** hold for every bucket retaining at least $n^{12/5+4\varepsilon}/(\log n)^c$ auxiliary edges, including a dominant bucket above that threshold. Here is a separate argument. Write $p=n^{-2/5+\varepsilon}$. With high probability each of the $n/m$ blocks has $\Theta(np)$ neighbors on the left and every two different blocks have $\Theta(np^2)$ common left neighbors, by binomial Chernoff bounds and a union bound (hypergeometric bounds for fixed-size independent left neighborhoods). Squares using only one right block number $O((n/m)m^2(np)^2)=o(n^4p^4/(\log n)^c)$. For any distinct pair of right blocks $I,J$ the right codegree is fixed. If it qualifies, form the graph on their common left set whose edges are the left pairs qualifying for the bucket. Each such pair contributes exactly $m^2$ host squares with right vertices from $I,J$. Since the total number of candidate squares over all block pairs is $O((n/m)^2 m^2(np^2)^2)=O(n^4p^4)$, some block pair has qualifying left graph density $\alpha=\Omega(1/(\log n)^c)$. The common set has more than $2m$ members for large $n$. Choose two disjoint random $m$-subsets of it, match one bijectively into $I$ and the other into $J$. The expected number of qualifying pairs between these host matchings is $\alpha m^2$. Some resulting matching $P$ therefore has $\bar d(\Gamma[P])\ge\alpha m$. Equation (3) forces $b(A)+1=\Omega(\alpha^2m)\gg K$ for $\tau>\delta$. Averaging the common-neighbor counts on that same matching also gives a row of rank $\Omega(\alpha^2m)$. This test uses the codegrees of the actual bucket even when it discards every square internal to one twin block.

There is a sharper contrast in this very family when $5\varepsilon<\tau<1/5$ and $\varepsilon<1/15$. With high probability rank **one** carries $1-o(1)$ of $S$ in every such dense bucket, despite the absence of a certificate. To see this, the expected number of seven-edge incidences with repeated right blocks is $o(n^6p^7/(\log n)^B)$ for each fixed $B$: each block identification costs $O(n^{-1+\tau})$ and saves at most two $p$ factors, as in the three-role count below. Condition instead on one incidence with distinct right blocks $I,J,L$, where $L$ is the extension block and $x$ is its extension's left vertex. For a second extension on any left vertex other than $x$, its block has three possibilities.

- In $I$ or $J$ a missing anchor membership is needed, with conditional probability $O(p)$ altogether.
- In $L$ a fresh left vertex must belong to $I,J,L$, with probability at most $O(np^3)$ by a union bound.
- In a fourth block a fresh left vertex must belong to $I,J$ and the new block, and both anchors must belong to the new block. The union bound over left vertices and blocks gives $O((n^2/m)p^5)=O(n^{5\varepsilon-\tau})$.

For independent Bernoulli memberships these estimates follow by conditioning on seven specified memberships. For fixed-size independent blocks the conditional chance of any specified fresh membership is at most $O(p)$ after exposing those finitely many positive memberships. All three bounds decay polynomially. A row of rank at least two must have such a second left vertex. Markov and $S\ge n^6p^7/(\log n)^{O(1)}$ give the stated weighted fraction, uniformly by taking the bad-incidence upper bound on the full host. Thus the large matching slice that refutes the certificate can carry a vanishing fraction of first-moment mass.

**Three twins and the balanced cluster model.** There is a uniform estimate even over data-dependent dense buckets. Partition $W$ into blocks of size $m=n^\tau$, $0<\tau<2/5$, with $n$ vertices per side. Independently select a uniform subset of $U$ of size $nh$ for each block, then retain each eligible edge independently with probability $r$, where
$$
 h=n^{-2/5+\tau/2+\varepsilon},\quad r=n^{-\tau/2},\quad p=hr.
$$
Rounding sizes by bounded factors changes only constants. This specifies the positive-$\varepsilon$ version tested here. For three twins take $m=3, h=p, r=1$. Fix $0<\varepsilon<1/15$. With probability tending to one, **simultaneously** for every $\Gamma$ with $|E(\Gamma)|\ge n^{12/5+4\varepsilon}/(\log n)^c$, for fixed $c$, small ranks $\nu(H_y)\le K$ carry $o(S)$ and $b(A)>K$, provided $\delta<5\varepsilon$.

Here are the estimates.

1. $E=O(n^2p)$ and $\Delta=O(np)$ with high probability. For a fixed left vertex its number of eligible blocks is binomial of mean $nh/m$, a positive power of $n$, and conditional on those blocks its degree is binomial (deterministic when $r=1$). Right degrees are binomial on $nh$ eligible vertices. Chernoff bounds and a union bound suffice.
2. Every left triple has bounded codegree, uniformly. For a fixed triple count selections of $j$ distinct common right neighbors in $l$ occupied blocks. Their expected number is at most $O_j((np^3)^l(mr^3)^{j-l})$, by the block choices, the choices of right vertices, and the probability at most $h^{3l}r^{3j}$. Both $np^3=n^{-1/5+3\varepsilon}$ and $mr^3=n^{-\tau/2}$ decay by a power. Taking $j$ sufficiently large and union bounding over triples proves the claim. For three twins, $l\ge j/3$ and $mr^3=3$ gives the same conclusion. For a fixed right triple in distinct blocks the expected number of $j$-subsets of common left neighbors is at most $(np^3)^j$. Sampling fixed-size subsets without replacement only decreases each required joint probability. These right triples therefore also have bounded codegree. Call the common bound $D_0$.
3. In $S$, each incidence has three distinct left and right vertices and seven required edges. Relative to the count $n^6p^7$, identifying the blocks of two right roles costs $O(n^{-1+\tau})$ in assignments and saves at most two factors of $h$ in probability. If all three blocks coincide there are two identifications and at most four factors saved. This follows from the three right-neighbor sets $\{1,3\},\{2,3\},\{1,2,3\}$. The net factor per identification is at most $O(n^{-1/5-2\varepsilon})$, also for constant-size twin blocks with $\tau=0$. By Markov, incidences with repeated blocks are $o(n^6p^7/(\log n)^B)$ with high probability for each fixed $B$. These upper bounds use the full host and so hold for all buckets.
4. Delete these incidences. The surviving link $J_y$ has $\Delta(J_y)\le D_0$ by step 2, since any three right roles used for a degree at a right vertex are in distinct blocks. Write $S'=\sum e(J_y)$. The wedge count preceding (5) gives $S'=(1-o(1))S\ge n^{16/5+7\varepsilon}/(\log n)^{O(1)}$. Small-rank rows contribute at most $KD_0|Y|=o(S')$ after deletion. For cubes, $\sum_y m_2(J_y)\ge(S')^2/(2|Y|)-D_0 S'$. Among these directed proposals the only remaining block collision can be between the two **proposed** right vertices. The twelve-edge cube has four right roles with three left neighbors each, any two sharing exactly two. The expected number with just that collision is $O(n^8p^{12} n^{-1/5-2\varepsilon})$. Markov makes it $o((S')^2/|Y|)$ simultaneously for the stated buckets. All remaining proposals are symmetric since all four right blocks are distinct. Each row's maximum label load in this symmetric graph is at most $D_0 e(J_y)$. Its ratio in (1) is therefore $\Omega(S'/(D_0|Y|))\gg K$. This proves both assertions.

**Unbalanced cluster at the $a^{3/2}$ boundary.** Use the two variants of the Phase 2 construction with the $a$-side partitioned into blocks of size $a^\tau$ and the other side of size $a^{3/2}$. Each block samples a uniform fraction $h$ of that other side and has independent eligible-edge density $r$. Write $h=a^{-\alpha},r=a^{-\beta}$, with $\alpha+\beta=1/2-\varepsilon$, and take either $\beta=\tau/2$ or $\beta=\tau/2-\varepsilon$. For $0<\varepsilon<\min(\tau/6,1/15)$ both variants admit an unfiltered symmetric cube subgraph with ratio at least $a^{2\varepsilon}/(\log a)^{O(1)}$ in (1).

Keep only cubes with all four small-side vertices in different blocks. For the seven-edge incidence and twelve-edge cube respectively, transversal counts have expectations of orders $a^{15/2}(hr)^7=a^{4+7\varepsilon}$ and $a^{10}(hr)^{12}=a^{4+12\varepsilon}$. Both counts concentrate. Indeed for two copies of the same pattern, let $i$ count shared large-side labels, $j$ shared small-side blocks, and $l$ shared small-side vertices. The fraction of such assignments is $O(a^{-3i/2-(1-\tau)j-\tau l})$. Coincidences save at most $3\min(i,j)$ membership trials and $3\min(i,l)$ edge trials, because both patterns have maximum degree three. Fixed-size sampling agrees with the independent-membership estimate up to $1+o(1)$ for these bounded patterns. By $2\min(u,v)\le u+v$, the ratio of this contribution to squared expectation has exponent at most
$$
 [-3/2+3(\alpha+\beta)/2]i+[-(1-\tau)+3\alpha/2]j+[-\tau+3\beta/2]l.
$$
All three coefficients are strictly negative using $\alpha\le(1-\tau)/2$ and $\beta\le\tau/2$. Disjoint assignments give the leading term. This proves concentration by the second moment inequality.

For three small-side vertices in distinct blocks, common large-side neighbors have mean $a^{3\varepsilon}$. The expected number of $k$-subsets of such neighbors is at most $\binom{a^{3/2}}k(hr)^{3k}\le(ea^{3\varepsilon}/k)^k$, so their codegrees are uniformly $O(a^{3\varepsilon})$. For three large-side vertices use step 2 above with $a(hr)^3=a^{-1/2+3\varepsilon}$ and $a^\tau r^3\le a^{-\tau/2+3\varepsilon}$. These give a constant uniform codegree for these triples. Thus every clean link has maximum degree $O(a^{3\varepsilon})$. Multiplying this cap by the transversal incidence count bounds the sum of the loads of the transversal cube graph. The two counts give the asserted ratio. Moreover the expected host edge count is $a^{2+\varepsilon}$, so by Markov it is at most $a^{2+\varepsilon}\log a$ with high probability. Rows of rank at most $K$ contribute at most $O(Ka^{4+5\varepsilon}\log^2 a)$ to the transversal incidence mass, a vanishing fraction for $\delta<2\varepsilon$ with budget $O(a^\delta\log a)$. This calculation concerns the transversal mass and the full auxiliary. It does not settle a prescribed bucket of a general unbalanced host.

**Test #19.** A single unthinned balanced norm-graph block with side size $m\asymp n^{9/20}$, density $p\asymp m^{-1/20}$ and maximum degree $O(mp)$ suffices. There are $\Omega(m^4p^4)$ squares in it by counting pairs of common neighbors twice (the mean codegree is $\Omega(mp^2)\gg1$). Some ambient-codegree bucket retains a $1/O(\log^2 n)$ fraction of the internal $\Gamma$-edges. Apply (3) with $h_e=1/\Delta_{\rm block}$ inside the block and zero outside. It forces $K+1=\Omega(mp^4/\log^4 n)=n^{9/25-o(1)}$. The internal wedge count gives $S_{\rm int}/|Y_{\rm int}|=\Omega(m^2p^5/\log^4 n)$ in that bucket. Internal rank at most $K$ can account for at most $Km|Y_{\rm int}|$, a vanishing fraction when $K\ll mp^5/\log^4 n=n^{27/80-o(1)}$. These thresholds apply to the small $\delta$ in the strip. The argument proves a result on the full auxiliary and on **some** bucket, without requiring any claim about the arrangement of the other blocks or the globally dominant bucket.

There is an exact finite check on a genuine block of the $s=20$ norm graph. In characteristic two with base field $\mathbb F_2$, the scalar coordinate has only the choice 1 and every nonzero field element has norm 1. Its bipartite block is $K_{m,m}$ minus the diagonal with $m=2^{19}$. For a row with four distinct coordinate indices the full link is the same crown graph on $m-4$ per side, of rank $m-4$ (use a cyclic shift). Keep cubes with all eight indices distinct. Each row's degree is $2\binom{m-4}2\binom{m-6}2$ and its relative load on any available label is $2/(m-4)$. This gives the explicit lower bound $(m-4)/4$ on the budget. The script evaluates these orbit counts exactly without materializing the graph. It does not simulate an unspecified union of norm graphs.

## 6. Cycles, the torus, and what remains

An edge of $A$ is a cube **with a selected matching direction**. For the full auxiliary, a single cube edge-subgraph contributes three auxiliary edges, one per direction. For instance the cube host has six host squares, three auxiliary edges and optimal integer budget one. Bucketing can keep only one presentation. The certificate restricts pairs of opposite two-matchings on these clean 4-cycles in $\Gamma$. It does not prohibit long cycles in $\Gamma$ or a torus. For instance take the torus witness itself, $G=(C_{2g}\times C_{2\ell})_{\rm comp}\mathbin\square K_2$. Its maximum degree is five, so taking the left side of each link costs at most five. The vertical matching edges over any base cycle form a cycle in $\Gamma$. Taking $g=\ell$ gives diagonal base cycles of length $2g$, arbitrarily large. The script constructs $g=\ell=3$ and checks a six-cycle and a stronger budget-one cover. This bounded-degree example addresses the logical implication only.

The unresolved step is to control incoming loads in (2), or the large switched path roots in (4), **under the simultaneous** density, dyadic, regularity and no-increment assumptions. Low total label incidence, existence of an $H_{2,t}$, and even the exact fractional dual do not give that estimate by themselves.

## Verification

Run `python3 verify.py` in this directory, with SciPy installed. The verifier enumerates links, maximum matchings and covers, reconstructs individual switches, checks the marked-square count, and verifies both sides of the LP exactly as rational feasible solutions at the same objective for three finite hosts. It also checks the arithmetic behind the block collisions and the finite-field count. The probabilistic and asymptotic claims rely on the proofs above. Finite tests cannot certify a theorem throughout the strip.

| Finite host | $Q$ | $e(A)$ | $S$ | $S$ at rank at most one | Max rank |
|---|---:|---:|---:|---:|---:|
| Cube | 6 | 3 | 12 | 0 | 2 |
| $K_{4,4}$ | 36 | 72 | 288 | 0 | 2 |
| Seeded four-twin blowup | 196 | 1080 | 2736 | 576 | 2 |
| Seeded three-twin blowup | 306 | 1296 | 6552 | 2952 | 2 |
| Seeded cluster | 171 | 531 | 2466 | 1357 | 4 |
| Unbalanced cluster, larger eligible set | 130 | 33 | 1091 | 968 | 3 |
| Unbalanced cluster, larger edge probability | 90 | 27 | 713 | 582 | 2 |
| Asymmetric bucket, $s=9$ | 252 | 36 | 1296 | 1215 | 9 |
| Torus $(3,3)$ | 72 | 54 | 324 | 108 | 2 |

The last line of the successful run is `100% PASS (finite assertions and exponent arithmetic)`.
