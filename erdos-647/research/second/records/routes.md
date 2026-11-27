# Four disjoint paths in the divisor interval graph

Put a directed edge from \(m\) to every integer in \([m+1,m+\tau(m)]\). Four vertex-disjoint infinite paths started by 39 are impossible. The separator is \(\{36,38,39\}\), although 36 fails the Erdős–Selfridge inequality. For arbitrary later starting points, four paths exist exactly when two explicit kinds of three-vertex cuts cease. The second kind adds an arithmetic condition to the original problem. A global obstruction for *every* starting point would in particular imply infinitely many simultaneous prime quintuples described below. The unrestricted late-start question remains open.

## Exact cut classification

Let \(J\ge4\) be an integer jump cap, or let \(J=\infty\). Write \(d_J(m)=\min(\tau(m),J)\), and define
\[
 E_J(n)=\max_{m<n}\big(m+d_J(m)-n\big),\qquad
 A_J(h)=\{m<h:m+d_J(m)\ge h\}.
\]
Fix \(T\ge12\). The maximum number of vertex-disjoint infinite directed paths with distinct starting vertices at most \(T\) is
\[
                      \min_{h>T}|A_J(h)|.                       \tag{1}
\]
Every path must meet \(A_J(h)\) in the last vertex before its first visit to \([h,\infty)\). The reverse inequality has a constructive proof. To route \(b\) disjoint paths, start single-vertex paths at the \(b\) vertices in \([1,T]\) with largest right endpoints \(m+d_J(m)\), breaking ties arbitrarily. Process \(v=T+1,T+2,\ldots\). Maintain the right endpoint of the last vertex of each path.

1. If the smallest maintained endpoint is below \(v\), stop. The maintained endpoints are the \(b\) largest endpoints among all prior vertices, so fewer than \(b\) sources reach \(v\).
2. If \(v+d_J(v)\) exceeds the smallest endpoint, append \(v\) to a path attaining that minimum and replace its endpoint. Otherwise skip \(v\).

Step 2 preserves the stated invariant about the \(b\) largest endpoints, including multiplicities. The appended edge exists since that path reaches \(v\), and a new vertex is used on at most one path. If \(|A_J(v)|\ge b\) at every step, the process continues indefinitely. Every path is infinite because a path that ceased to advance would retain a fixed endpoint eventually below \(v\). This proves (1), gives actual paths, and detects the first obstruction without looking ahead.

Always \(h-1,h-2\in A_J(h)\). If \(h-3\) is even it also belongs. If \(h-3\) is odd and composite it belongs as well. The remaining possibility is that \(h-3\) is an odd prime, in which case \(h-4\) is even with at least four divisors and belongs. In particular (1) is at least 3, also witnessed by the two even residue classes modulo 4 and the sequence of odd integers. These three baseline paths together occupy every sufficiently large vertex, so a fourth requires rerouting at least one of them.

There are exactly two possibilities for \(|A_J(h)|=3\):

| Removed vertices | First vertex beyond the cut | Necessary and sufficient arithmetic condition |
|---|---|---|
| \(n,n+1,n+2\) | \(h=n+3\) | \(E_J(n)\le2\) |
| \(u,u+2,u+3\) | \(h=u+4\) | \(u\) even, \(u+1\) prime and \(E_J(u)\le3\) |

For the first row, no source less than \(n\) can reach \(n+3\). The inequality forces \(n\) even for these \(h\), since the predecessor of a large odd \(n\) has at least four divisors. Then \(n,n+1,n+2\) all reach \(h\). For the second row, \(h-3=u+1\) is missing from \(A_J(h)\) precisely when it is prime. No \(m<u\) reaches \(u+4\) precisely when \(E_J(u)\le3\). These exhaust the possibilities because the three compulsory vertices above already account for every member.

At \(h=40\), the full running maximum through 35 is 39, and \(37+\tau(37)=39\). The three remaining sources crossing 40 are exactly \(36,38,39\). Hence even unrestricted jumps cannot give a fourth disjoint path starting by 39. For general \(T\), a quartet exists if and only if both rows are absent whenever their displayed \(h>T\). In the uncapped graph the first row is precisely a solution of #647 beyond the chosen base. In the second row any large \(u\) is itself a strict record because \(\tau(u)\ge4>E(u)\). Unless it already solves #647, its incoming reserve is exactly 3 and its successor integer \(u+1\) is prime. Eliminating reserve 2 alone leaves this case. [Record equivalence](records.md#the-exact-induction-step)

## Only strict records need long edges

There is an exact reduction of the nonperiodic routing problem. From every strict record source \(w\) of \(G(m)=m+\tau(m)\), keep the whole interval of edges. From every other vertex keep only edges of lengths through \(\min(4,\tau(m))\). **The reduced graph has four rays from a given prefix exactly when the full graph does.**

Indeed, for each \(n\) the *first* \(m<n\) attaining the running maximum \(F(n)\) is a strict record. Its edge interval is unchanged, so the reduced graph has exactly the same running maximum and excess at every \(n\). It still has jumps through 2 at every large vertex, through 4 at every large even vertex, and through 3 at every large odd composite. A large prime still has maximum jump 2. The proof of the two-row classification applies verbatim with these bounds. Both kinds of three-vertex cut are therefore identical in the two graphs. Formula (1) gives the assertion. In particular, on the full sequence of successive strict records the only possible obstructions are incoming reserve 2, or incoming reserve 3 at an even record \(u\) for which \(u+1\) is prime.

A single long jump does provide four disjoint paths across an entire large record interval, with finite endpoints. For an even record \(w\) of jump \(D\ge12\), take the edge \(w\to w+D\) as one path. Take the three baseline paths restricted to the open interval \((w,w+D)\) as the others. Each of the four paths starts in \([w,w+4]\) and ends in \([w+D-4,w+D]\). For the primorial records these spans have maximal logarithmic order by Theorem 2 of the record note. Concatenation is the additional condition tested by (1). The identity \(G(2m)=2G(m)\) for odd \(m\) holds throughout, and the cut at 40 still prevents such a concatenation from 24. [Primorial spans and the doubling counterexample](records.md)

## Unconditional obstructions and their limits

**Jumps through five.** Put \(u=p-1\) where \(p\) is prime and \(p-2\) has at most two prime factors counted with multiplicity. Then \(\tau(u-1)\le4\), hence \(E_5(u)\le3\). All shifts at least 2 automatically satisfy their threshold \(j+3\) under this cap. Thus each such \(p\) supplies a three-vertex cut in the graph with jumps through five. Chen's theorem in the \(p-2\) form supplies \(\gg X/(\log X)^2\) of these primes below \(X\). There is no quartet of rays, periodic or arbitrary, with all jumps at most five. [Montgomery and Vaughan, Theorem 21.15 and proof](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf)

Any quartet in the *full* graph would in fact have to use \(\gg X/(\log X)^7\) distinct edges of length at least 6 with starting vertex at most \(X+3\), for all large \(X\). At a Chen cut \(\{u,u+2,u+3\}\) beyond the starts, some path avoids all three vertices. Its edge crossing \(h=u+4\) has length at least 6. One edge can serve at most its length in different values of \(h\). If \(B\) such edges begin by \(X+3\), Cauchy–Schwarz bounds their combined length by
\[
 \sqrt{B\sum_{m\le X+3}\tau(m)^2}\ll \sqrt{BX(\log X)^3}.
\]
Here the sources are distinct, and \(\tau^2\le d_4\) gives the moment bound by summing fourfold factorizations. Comparison with the count of Chen cuts proves the assertion. In particular, allowing arbitrarily long jumps at only \(o(X/(\log X)^7)\) sources up to \(X\) cannot support a quartet.

**Periodic arithmetic rules.** Suppose a rule with period \(M\) permits certain edges of fixed lengths from residue \(a\pmod M\), each valid for every sufficiently large source of that residue. Every such length is at most \(2\tau((a,M))\). Indeed, with \(g=(a,M)\), choose arbitrarily large primes \(p\equiv a/g\pmod{M/g}\) away from the factors of \(g\). Then \(gp\) lies in the residue class and \(\tau(gp)=2\tau(g)\). At every sufficiently large multiple \(N\) of \(M\), a permitted edge from \(N-k\) can advance at most \(2\tau((k,M))\le2\tau(k)\le k+2\). The three consecutive vertices beginning at \(N\) therefore cut this subgraph. This rules out four eventually periodic paths and even nonperiodic choices among the edges of any such fixed periodic rule.

**Unbounded jumps certified by small prime factors.** Fix \(0<c<1/100\). Even if jump lengths can grow without bound, there is no quartet using just edges certified at each sufficiently large \(m\) by
\[
 t-m\le 2\tau(m_{\le f(m)}),\quad f(m)\le c\log m/\log\log m.
\]
One may additionally intersect these edges with the true graph. Theorem 3 of the record note gives infinitely many *strict record endpoints* \(N= w+\tau(w)-2\) at which \(2\tau((N-k)_{\le z})\le k+2\) at every shift, where \(z\sim \log N/(100\log\log N)\). For every sufficiently large \(m<N\), \(f(m)\le z\) by eventual monotonicity of \(\log m/\log\log m\). Finitely many earlier edges cannot reach arbitrarily large endpoints. The triple from \(N\) to \(N+2\) therefore cuts the certified graph. In the true graph these same endpoints fail at shift 1. Any genuine quartet must sometimes use sources with at least two prime factors above this growing cutoff, counted with multiplicity, even at the expiry of an actual record. [Strict-record construction](records.md#theorem-3-large-primes-can-be-necessary-at-a-strict-record-endpoint)

## Why a late obstruction is difficult

For \(J\ge8\), every sufficiently large three-vertex cut yields a Sophie Germain pair. In either row with even base \(v=n\) or \(u\), we have \(\tau(v-2)\le5\) and \(\tau(v-4)\le7\), since these thresholds are strictly smaller than the cap. The only large even numbers with at most five divisors are twice an odd prime. Thus \(v-2=2p\) and \(4\mid v\). Similarly a large multiple of 4 with at most seven divisors is \(4q\) with \(q\) an odd prime. Hence \(v-4=4q\) and \(p=2q+1\).

For \(J\ge16\), including the full graph, there is a stronger common conclusion. In either row, \(\tau(v-k)\le k+3\) at \(k=2,4,6,8,10,12\). The six-shift divisor argument of the record note still gives \(2520\mid v\) for sufficiently large \(v\). Its table uses only \(2\tau(d)>k+2\) with even \(k\), so in fact \(2\tau(d)>k+3\). The finitely many possible smooth multiples under the relaxed threshold only change the finite cutoff. At \(k=2,4,6,12\), \((k,v/k-1)=1\), and \(\tau(k)\tau(v/k-1)\le k+3<3\tau(k)\). Thus all four cofactors are prime. In the contiguous case \(v-1\) is prime since \(\tau(v-1)\le3\) and \(v-1\equiv7\pmod8\). In the nonconsecutive case \(v+1\) is prime by the classification. Consequently if no late quartet exists, one fixed choice of sign gives infinitely many simultaneous prime quintuples
\[
        v/12-1,\quad v/6-1,\quad v/4-1,\quad v/2-1,\quad v\mathbin{\pm}1.
\]
In particular, either infinitely many Sophie Germain primes exist or there are four infinite disjoint paths from some finite prefix with all jumps at most eight. A quartet starting sufficiently late would still allow isolated earlier solutions.

Under Dickson's conjecture, every fixed cap admits infinitely many nonconsecutive cuts whose base \(u\) itself fails #647. Choose a fixed prime \(l>J+2\), take \(M=\operatorname{lcm}(1,\ldots,J)\), and parameterize \(u\equiv0\pmod M,\ u\equiv1\pmod l\). Require simultaneous prime values of
\[
 u+1,\qquad (u-1)/l,\qquad (u-i)/i\quad(2\le i\le J).
\]
These are distinct, nonproportional integral linear forms. For a prime \(p\ne l\) one can take \(u\) divisible by \(p^{1+v_p(M)}\) within the prescribed progression, so none vanishes modulo \(p\). At \(p=l\), only \((u-1)/l\) can vanish, and one can choose a nonzero lift. Hence the family is admissible. With all prime values sufficiently large, \(\tau(u-1)=4\) and \(\tau(u-i)=2\tau(i)\le i+2\) for \(2\le i\le J\). The base actually fails at shift 1 while \(E_J(u)=3\), giving the asserted cut for \(J\ge4\). This does not constrain jumps growing with the location. [Erdős's fixed-window construction](https://users.renyi.hu/~p_erdos/1979-23.pdf#page=2)

## Reproduction

Run `python3 research/second/records/routes.py`. For each of jump caps 4, 5, 8 and the full graph, it deletes every three-element subset of the first 55 vertices and checks ordinary reachability against the complete list predicted from the two formulas. It also checks that shortening all nonrecord jumps through four gives the same list in the full graph. The greedy construction then produces four disjoint paths from the prefix through 40 to vertices at least one million in the reduced graph, and every edge is verified directly. [Exact output](route-checks.txt) · [Program](routes.py)
