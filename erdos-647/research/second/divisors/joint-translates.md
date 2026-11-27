# Short differences of complete survivors

Let \(P_D=\operatorname{lcm}(1,\ldots,D)\) and let \(S_D\subset\mathbb Z/P_D\mathbb Z\) satisfy all the strong inequalities \(2H_D(r-h)\le h+2\), \(h\ge1\). The full-period lower bound gives two members at distance less than \(D^2\) for large \(D\) by the pigeonhole principle. The positive difference can fail at shift 1. Two conclusions below quantify the issue. [Full-period count](../full-divisor-period.md)

## A fixed bad distance occurs at every cutoff

For each fixed positive integer \(t\), there exists \(M_t\) such that for every set of integer offsets \(E_1,\ldots,E_t\) divisible by \(M_t\), and for every finite \(D\), infinitely many ordinary positive \(a\) satisfy
\[
                       a+E_i\bmod P_D\in S_D\qquad(1\le i\le t).
\]
The modulus \(M_t\) is independent of the offsets and of \(D\). Under Dickson's conjecture, each fixed window of **genuine** inequalities can simultaneously hold at all these endpoints, including their mandatory primes.

Fix \(t\). Take a sufficiently large integer \(W\), put \(A_p=\lceil2\log W/\log p\rceil\) for \(p\le W\), and take \(M_t=\prod_{p\le W}p^{A_p}\). For \(p\le W\) choose \(r_p\) uniformly in \(p^{A_p}\mathbb Z_p\). At each prime \(p>W\) choose a residue for \(r_p\) avoiding
\[
         \bigcup_{i=1}^t \{1-E_i,\ldots,\lfloor p/(2t)\rfloor-E_i\}\pmod p
\]
and choose a uniform lift in \(\mathbb Z_p\). At least \(p/2\) residues remain. Make the choices independently at all primes. Define \(G_i(h)=\prod_p p^{v_p(r_p+E_i-h)}\). Every valuation is almost surely finite simultaneously for all \(i,h\), and no prime larger than \(\max(W,2th)\) can divide the product. At \(h\le W/(2t)\) one has \(G_i(h)=h\) exactly.

For other \(h\), the deterministic contribution to the small-prime divisor count is at most \(\tau(h)\). If \(p^{A_p}\nmid h\), the valuation is precisely \(v_p(h)\). For \(p^{A_p}\mid h\) it is \(A_p+Z_p\) with \(\Pr(Z_p\ge j)=p^{-j}\). Relative to the factor \(v_p(h)+1\), its second moment costs at most \(\mathbb E(1+Z_p)^2\le6\). At most \(\log h/(2\log W)\) primes qualify. At every large prime, \(\Pr(v_p(r_p+E_i-h)\ge j)\le2p^{-j}\), so its second moment is \(1+O(1/p)\). Independence and the sum of prime reciprocals give absolute \(B,C\) with
\[
 \mathbb E\,\tau(G_i(h))^2\le C\tau(h)^2 h^{\log(6)/(2\log W)}(\log(4th))^B.
\]
The expected number of pairs \((i,h)\) with \(h>W/(2t)\) and \(\tau(G_i(h))>h^{3/4}\) tends to zero as \(W\to\infty\) for fixed \(t\). Indeed the union bound sums the right-hand side divided by \(h^{3/2}\), and \(\tau(h)=h^{o(1)}\). This estimate is uniform in the offsets. Fix a successful profile. For large enough \(W\) it satisfies \(2\tau(G_i(h))\le h+2\) for every \(i,h\), using \(2\tau(h)\le h+2\) in the early range. For a finite \(D\), choose \(a\) in the prescribed residues of \(r_p\) modulo each maximal \(p\)-power at most \(D\). Every divisor counted by \(H_D(a+E_i-h)\) divides \(G_i(h)\). CRT gives the claimed unbounded set of ordinary representatives.

For Dickson's conjecture, fix a window \(1\le h\le K\), enlarging it to at least 24. Include every prime up to \(\max(W,2tK)\) and prescribe enough powers to fix the exact valuations at all these \(tK\) rows. The coefficients of the resulting linear forms \((a+E_i-h)/G_i(h)\) are integral and their values are units at all prescribed primes. At every other prime the forms have nonzero leading coefficients and at most \(tK\) roots in total. Omit duplicates and apply Dickson's conjecture. At arbitrarily large common prime values the divisor counts are \(2\tau(G_i(h))\). The initial rows have \(G_i(h)=h\) and \(16\mid a+E_i\) by construction. [Erdős's fixed-window argument](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

In particular, take \(E_1=0\). Fix a prime \(q>W\) and a positive multiple \(E=E_2\) of \(M_2\) with \(E\equiv1\bmod q\), \(E>q^2+1\). Then \(1,q,(E-1)/q,E-1\) are distinct divisors of \(E-1\). The difference \(E\) fails its genuine test at shift 1 and fails its strong test at every \(D\ge q\). Nevertheless it occurs between two complete strong survivors at every \(D\), in particular at arbitrarily large cutoffs with \(E<D^2\).

A numerical instance uses two certified fourteen-prime tuples. Both \(a=77733076741658784646200\) and \(a+E=211190846135912079877440\) pass the strong test through \(D=1109\). Their difference \(E=133457769394253295231240\) has \(23\mid E-1\). This finite example concerns the two displayed endpoints. The preceding theorem supplies a single distance for all cutoffs. [Endpoint certificates and exact cutoffs](joint-shell.jsonl)

## A finite arithmetic description works at every cutoff

The preceding simultaneous profile can be replaced by **two ordinary negative integers** \(b,c\) and a finite set of exceptional primes \(F\). Set \(r_p=b\) for \(p\in F\), \(r_p=c\) at every other prime. All the bounds \(2\tau(G_i(h))\le h+2\) still hold. The resulting choice can be verified by finite integer calculations.

Choose \(c<\min(0,-\max_i E_i)\). For all sufficiently large \(h>H_0\) one has \(\tau(|c+E_i-h|)\le h^{1/8}\) for every \(i\), and \(2h^{7/8}\le h+2\). Take \(H_0>W\). Include in \(F\) all primes through \(2tH_0\) and all prime divisors of every \(|c+E_i-h|\) with \(h\le H_0\). Initially keep the successful random coordinates on \(F\) and put \(r_p=c\) elsewhere. For \(h\le H_0\) the products agree with the original ones. For \(h>H_0\) the new divisor count is at most \(h^{3/4}\tau(|c+E_i-h|)\le h^{7/8}\). This proves every bound for the intermediate profile.

For every fixed \(p,i\), the original random lifts almost surely satisfy \(v_p(r_p+E_i-h)\le 2\log_p h+O_{p,i}(1)\) simultaneously at all \(h\ge2\). The probability of valuation at least \(\lceil2\log_p h\rceil\) is \(O_{p,W}(h^{-2})\), so the first Borel–Cantelli lemma applies. This probability-one assertion holds at all primes and may be included when fixing the successful profile. For \(H\ge H_0\), let \(e_p\) exceed by one the greatest original valuation at \(i\le t,h\le H\). The product \(\prod_{p\in F}p^{e_p}\) is bounded by \(O(H^{C_F})\) with constants independent of \(H\). CRT now supplies an integer \(b<\min(0,-\max_i E_i)\) in the prescribed classes with \(|b|=O(H^{C_F})\). Making this replacement on \(F\) preserves all rows through \(H\). For \(h>H\), every valuation of \(|b+E_i-h|\) is \(O(\log h)\) uniformly in \(H\), and the complementary primes contribute at most \(\tau(|c+E_i-h|)\). Thus \(\tau(G_i(h))\ll_F (\log h)^{|F|}h^{1/8}\), which is at most \((h+2)/2\) at all \(h>H\) once \(H\) is chosen sufficiently large. This fixes one integer \(b\) for every row.

For given \(b,c,F,E_i\), the tail bound is effective. Beyond \(h\ge |b|+|c|+\max_i|E_i|+1\) one has \(2\tau(G_i(h))\le8(2h)^{1/3}(1+\log_2(2h))^{|F|}\) using the elementary bound \(\tau(m)<4m^{1/3}\). Beyond a computable threshold the displayed function is smaller than \(h\). It suffices to factor finitely many earlier values of two linear functions. [Elementary divisor bound](../full-divisor-period.md)

There is an explicit cost in representative size for this particular realization. Its congruences require \(a\equiv c\bmod Q_D\), where \(Q_D\ge P_D/D^{|F|}\) is the product of all the maximal prime powers in \(P_D\) outside \(F\). As \(c<0\), every positive representative is at least \(Q_D+c\), which eventually exceeds \(D^2\). Thus this proof constructs simultaneous membership at every finite cutoff while giving a rigorous lower bound for the positive representatives it produces.

## The size of a set with surviving forward differences

Let \(D\ge260\) and \(A\subset[0,P_D)\) be a set of integers such that \(b-a\bmod P_D\in S_D\) for **every** \(a<b\) in \(A\). Then
\[
                  |A|<5+5P_D\,5^{-(\pi(D)-2)} .
\]
This includes the case where one proposes to find a small survivor by taking a shortest forward difference in a set with this property. The bound on \(|A|\) is far below \(P_D/D^2\) for large \(D\).

Every such difference \(m\) is divisible by \(360360\). For \(5\le p\le D\) prime it cannot equal any of \(1,2,3,4\bmod p\). Indeed the divisors of \(k\) already lie in \(m-k\) at those four shifts. Adding the distinct divisor \(p\) gives \(2H_D(m-k)\ge2(\tau(k)+1)>k+2\). [Finite forcing of the modulus](joint.md)

Split the ordered set into five consecutive blocks \(A_0,\ldots,A_4\) of size \(m_0=\lfloor|A|/5\rfloor\), discarding any excess. For every \(5\le p\le D\), the five sets \((A_i\bmod p)-i\) are pairwise disjoint. An overlap for \(i<j\) would produce a forward difference congruent to \(j-i\in\{1,2,3,4\}\). Their projection sizes therefore have product at most \((p/5)^5\) by AM–GM. For each block CRT bounds its size by \(P_D\prod_{5\le p\le D}|A_i\bmod p|/p\), the product being over primes. Multiplying the five bounds proves the inequality. It applies even when the reversed differences may fail.

One restriction on clustered constructions follows already from the first shift. If \(a,a+E,\ldots,a+(t-1)E\) all survive and \(p\le\min(D,t)\), then \(p\mid E\). Otherwise the first \(p\) endpoints cover every residue modulo \(p\), including the forbidden residue 1. Thus the progression result naturally requires a step divisible by small primes as its prescribed length grows.
