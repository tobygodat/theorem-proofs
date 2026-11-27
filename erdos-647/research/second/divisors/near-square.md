# How far a truncated divisor test can miss a violation

Let \(H_D(m)=\#\{d\le D:d\mid m\}\). Three results below concern the cutoff for one endpoint. The first gives an exact arithmetic test for extending it. The other two produce strict violations that are difficult to detect by lowering the cutoff. Neither construction asserts survival at every shift.

## An exact extension using differences of squares

Write \(s=\lfloor\sqrt n\rfloor\), \(R=n-s^2\). Take \(0<J<s-1\) such that every shift \(k>J\) passes the genuine divisor bound. One choice is \(J=\max_{m\le n}\tau(m)-3\). For \(1\le k\le J\), a divisor \(d\le\sqrt{n-k}\) and its complement have the unique form
\[
       d=s-u,\quad (n-k)/d=s+u+t,\qquad
       k=R-st+u(u+t).                                             \tag{1}
\]
Here \(0\le u<s\) and \(t\ge0\). To see the latter, \(t\le-1\) would give \(n-k\le(s-u)(s+u-1)\le s^2-s\), whereas \(n-k>s^2-s\). Conversely a solution of (1) in the stated range gives a divisor on the small side.

For fixed \(t\), the least eligible \(u\) is the least nonnegative integer satisfying
\[
                   u(u+t)\ge st-R+1 .
\]
It is found by taking an integer square root. If its associated \(k\) exceeds \(J\), the entire \(t\) can be skipped. These least eligible \(u\)'s are nondecreasing as long as \(u<s\), because for fixed \(u\) the expression \(R-st+u(u+t)\) decreases by \(s-u\) when \(t\) increases. Once the next lower bound reaches the best \(u\) already found, the search has proved optimality. It terminates since the divisor 1 occurs.

Let \(d_*=s-u_*\) be the resulting largest small divisor over all \(1\le k\le J\). If \(2H_{d_*}(n-k)\le k+2\) for those shifts, then \(n\) is a genuine witness. When \(d_*<s\), all \(m=n-k\) in this window exceed \(d_*^2\), so in the absence of a square the equality \(\tau(m)=2H_{d_*}(m)\) holds. A square in the window would itself force \(d_*=s\). The case \(d_*=s\) uses the usual correction of one at \(m=s^2\). Thus (1) gives an endpoint-dependent exact cutoff with no factorization of the interval.

There is a simpler bound when \(D=s-h\), \(1\le h\), and \(H=h-1\) satisfies \(H^2+3H<s+1\). A missed small divisor has \(0\le u\le H\). Formula (1) gives \(t\in\{0,1,2\}\), since \(R\le2s\), \(k\ge1\), and \(R-k+u^2<3(s-u)\). Each of these three parabolas contributes at most \(1+\sqrt J\) labels in the window, since \(u\mapsto u^2+tu\) increases by at least \(j^2\) over \(j\) consecutive increments. The three possible intervals for \(k\) are disjoint because \(H^2+2H<s\). Hence **at most one divisor pair is missing at any shift**. The exact correction there is two, except for \(u=t=0\), where it is one. At every other shift the truncated count already gives the genuine divisor count. If \(J<R<s-H^2-2H\), or \(s+J<R<2s-H^2-2H\), every parabola misses the window and no correction is necessary. This covers explicit portions of each square interval at a depth of order \(n^{1/4}\).

In particular, if \(n=P^2+b\) for fixed \(b>0\), \(P\) sufficiently large and \(b+H(H+1)\le P\), all missed pairs at cutoff \(D=P-H-1\) lie at \(k=b+u^2,\ 0\le u\le H\). Every \(t\ge1\) in (1) gives \(k\le b-P+u(u+1)\le0\). Each remaining row arrives with the exact factorization \((P-u)(P+u)\), and only \(u\le\sqrt{\max(0,J-b)}\) need genuine checks. If \(P\) is prime, the central row already passes since \(\tau(P^2)=3\). Thus a complete survivor in this family at a cutoff almost \(n^{1/4}\) below \(P\) can be promoted by checking this explicit list of pairs of factors of size \(O(\sqrt n)\).

The calculation agrees with a direct scan at every \(64\le n\le10000\) with \(J=\lfloor s/3\rfloor\). The per-endpoint table gives \(J,s,s-d_*,k,t\) and the first and last true failures visible as \(D\) increases. At \(n=30\,393\,457\,069\,309\,262\,969\,040\), the last is \(k=140\), where
\[
 n-140=2^2\,5^2\,7\cdot51449\cdot110899\cdot7609874477,\qquad \tau(n-140)=144 .
\]
The 72nd positive divisor is \(159757994228\), or \(0.91637\ldots\sqrt n\). All 71 smaller divisors together meet the budget \(142\) exactly after pairing. The endpoint passes the fourteen mandatory primality tests. [Integer-square-root calculation](joint_shell.py) · [All certified endpoints in the snapshot](joint-shell.jsonl) · [Original primality certificate](../construct/runs/low0/fourteen-30393457069309262969040.json)

## A fixed nonmandatory shift hidden up to constant distance from the square root

Assume Schinzel's Hypothesis H. For every fixed \(K\ge29\), there are infinitely many \(n\) with the following three properties.

1. \(\tau(n-h)\le h+2\) for all \(1\le h\le K\) other than \(h=29\). The actual fourteen mandatory primes all occur.
2. \(\tau(n-29)=32>31\).
3. The first rejection in this whole window occurs at \(D=Y\), where \(\sqrt n-Y\) tends to a finite constant depending only on \(K\).

Take \(L=\operatorname{lcm}(1,\ldots,2K+4)^2\), a fixed prime \(q>2K+4\), and \(g=29q^3\). Choose \(B\equiv-q^{-3}\pmod L\), \(B\equiv1\pmod q\), large enough that \(\Delta=B-g>2K+1\). Put
\[
 Q(t)=Lt+1,\quad Y=gQ(t),\quad P(t)=gLt+B=Y+\Delta,\quad n=29+Y(Y+\Delta).
\]
Then \(L\mid n\). For \(h\ne29\), \(1\le h\le K\), the polynomial \(F_h(t)=(n-h)/h\) is integral and irreducible over the rationals. In the variable \(Y\) its quadratic discriminant is \(\Delta^2+4(h-29)\), strictly between the neighboring squares of \(\Delta^2\) and different from \(\Delta^2\). An invertible rational affine substitution preserves irreducibility.

The family of \(P,Q\) and the \(F_h\) is admissible. At each prime dividing \(L\), both linear forms are units and each \(F_h\equiv-1\), since \(\ell h\mid L\). At \(q\) one has \(P\equiv1\), while \(hF_h\equiv29-h\ne0\); at most one residue is forbidden by \(Q\). Every remaining prime exceeds \(2K+4\), divides none of the leading coefficients, and has at most \(2K\) forbidden roots. In particular the polynomials are primitive. Hypothesis H gives arbitrarily large positive \(t\) where all these values are prime. Then \(\tau(n-h)=2\tau(h)\le h+2\) at each \(h\ne29\). Because \(16\mid n\), the compulsory extra shift is 16 and every mandatory cofactor is one of these primes. [Erdős's finite-window argument, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2) · [Fourteenth-prime criterion](../../prime-branches/obstruction.md)

At shift 29 the integer is \(gPQ\), and \(\tau(g)=8\). It is nonsquare with exactly 16 divisors on the small side. For large \(t\), the largest of them is \(gQ=Y\). Divisors of \(g\) or of the form \(aQ\) with \(a\mid g\) do not exceed \(Y\). Each divisor containing \(P\) is at least \(Y+\Delta>\sqrt{n-29}\). Thus \(H_{Y-1}(n-29)=15\) and \(H_Y(n-29)=16\). For the other fixed shifts \(n-h>Y^2\) for large \(t\), so their truncated tests pass through \(Y\). Finally \(\sqrt n-Y\to\Delta/2\). In particular, subtracting any unbounded function from \(\sqrt n\) can conceal this sole violation in an arbitrarily long prescribed window.

There is an unconditional relative version at the single row. Fix \(L\) above and let \(Q\equiv1\bmod L\) run through primes. The prime number theorem in a fixed progression supplies primes \(P\equiv-q^{-3}\bmod L\) with \(P>gQ\) and \(P/(gQ)\to1\), by a diagonal choice in intervals \((gQ,(1+\varepsilon)gQ]\). The same \(n=29+gPQ\) has \(L\mid n\), and its 16th divisor at shift 29 is \((1-o(1))\sqrt n\). This retains any prescribed fixed complete congruence cutoff by taking \(K\) large. Actual primality at the other shifts uses the conditional construction above.

## The sharp depth inside a square interval

Fix \(\eta\in(0,1)\cup(1,2)\), and consider any sequence of endpoints with \(R/s\to\eta\). Write
\[
                    c_\eta=\sqrt{\lceil\eta\rceil-\eta}.
\]
For every fixed \(0<\varepsilon<c_\eta\), the cutoff
\[
                  D=s-\lfloor(c_\eta-\varepsilon)\sqrt{s}\rfloor        \tag{2}
\]
retains all small divisors at every potentially violating shift, for all sufficiently large endpoints in the sequence. Indeed \(J=\max_{m\le n}\tau(m)-3=n^{o(1)}=o(s)\). If (1) held with \(0\le u\le(c_\eta-\varepsilon)\sqrt{s}\) and \(1\le k\le J\), then uniformly
\[
               t=\frac{R-k+u^2}{s-u}=\eta+u^2/s+o(1)
\]
would lie strictly between \(\lfloor\eta\rfloor\) and \(\lceil\eta\rceil\). This contradicts the integrality of \(t\). There is no square among the potentially violating shifts since \(R/s\to\eta>0\).

For these endpoints the **complete strong test at (2) is equivalent to the original question**. Apply the same argument with the longer cutoff \(J'=2\max_{m\le n}\tau(m)=n^{o(1)}\). For \(h\le J'\), \(n-h>s^2\) and the truncated pairing is exact. For \(J'<h<n\) both tests pass since \(2H_D(n-h)\le2\tau(n-h)\le J'\). For \(h\ge n\), \(2H_D(n-h)\le2D<h+2\). This extends the deterministic test a distance of order \(n^{1/4}\) below the square root throughout any fixed interior position of the square interval.

There is a joint version when \(v=v(n)>0\) shifts genuinely fail. In (2) one may replace \(c_\eta-\varepsilon\) by \(\sqrt{\lceil\eta\rceil+v-1-\eta-\varepsilon}\), for any fixed \(0<\varepsilon<\lceil\eta\rceil-\eta\), and **at least one** true failure is still detected. In fact \(v\le J=n^{o(1)}\). For \(u^2/s=O(v+1)\), the displayed expansion for \(t\) has uniform error \(o(1)\), since the extra denominator error is \(O((v+1)^{3/2}/\sqrt{s})\). Every admissible \(t\ge\lceil\eta\rceil\) forces \(u\gg_\eta\sqrt{s}\). For a fixed \(t\) two consecutive such \(u\)'s give labels separated by at least \(2u+t+1>J\), so at most one potentially violating shift can have a missed pair of that \(t\). At the proposed depth the possible integers \(t\) run from \(\lceil\eta\rceil\) to at most \(\lceil\eta\rceil+v-2\). At most \(v-1\) distinct bad shifts can remain hidden.

**Sharpness under Hypothesis H.** For every rational \(\eta\) in either open interval and every fixed \(K\ge44\), there are arbitrarily large \(n\) with \(R/s\to\eta\) and with exactly one true violation through \(K\). Its first detecting cutoff is
\[
                         D=s-(c_\eta+o(1))\sqrt{s}.
\]
All fourteen mandatory cofactors are prime. Thus increasing the depth in (2) by any fixed positive multiple of \(n^{1/4}\) can conceal the sole violation throughout an arbitrarily long fixed window. The position \(\eta\) can be specified in advance.

Put \(m_0=\lceil\eta\rceil\) and \(\alpha=(m_0-\eta)/2=u/v\) in lowest terms. If \(m_0=1\), take \(k=44,\ e=1\). If \(m_0=2\), take \(k=29,\ e=3\). Put \(L=(uv\operatorname{lcm}(1,\ldots,4K+4))^2\), take a prime \(q>\max(4K+4,u,v)\), and define
\[
 g=kq^e,\qquad A=8guv,\qquad B=8gu,\qquad z=Lt,\qquad
 Q=Az^2+1,\quad Y=gQ,\quad P=Y+Bz+\mu,\quad n=k+YP.
\]
In particular \(B^2/(8gA)=\alpha\). Choose \(\mu=\mu_0+LqC\) with \(g+\mu_0\equiv-q^{-e}\bmod L\) and \(\mu_0\equiv1\bmod q\). The endpoint is divisible by \(L\).

For each \(h\ne k,\ 1\le h\le K\), the polynomial \(n-h\) is irreducible in \(\mathbb Q(C)[t]\). As a polynomial in \(C\) it is linear, with coefficient \(LqY\) and a constant term congruent to \(k-h\) modulo \(Y\). These two coefficients are coprime in \(\mathbb Q[t]\). Its leading coefficient in \(t\) is a nonzero rational constant, so Gauss's lemma also gives irreducibility in the stated direction. The same argument applies to \(P\), and \(Q\) is an irreducible quadratic with negative discriminant. Integral Hilbert irreducibility allows one fixed integer \(C\) preserving irreducibility at all these forms simultaneously. [Integral Hilbert irreducibility, Theorem 1.2](https://davidzywina.github.io/papers/Quantitative-HIT.pdf#page=2)

Apply Hypothesis H to \(P,Q\) and \((n-h)/h\) for \(h\ne k\). At \(p\mid L\) the two prime factors are units and every normalized cofactor is \(-1\bmod p\). At \(q\), \(P,Q\equiv1\) and \(n-h\equiv k-h\ne0\). At every other prime all leading coefficients are nonzero, and there are at most \(4K<p\) roots. Thus arbitrarily large \(t\) make every required value prime. Each \(h\ne k\) has \(\tau(n-h)=2\tau(h)\le h+2\). At \(k=44\), \(\tau(g)=12\) and \(\tau(n-k)=48>46\). At \(k=29\), \(\tau(g)=8\) and \(\tau(n-k)=32>31\). In either case every one of the \(\tau(g)\cdot2\) small divisors is necessary. Exactly the divisors of \(gQ\) lie on the small side, the largest being \(Y\). The other shifts satisfy \(n-h>Y^2\) eventually.

Write \(\Delta=P-Y=Bz+\mu\). Taylor expansion gives
\[
       \sqrt n=Y+\Delta/2-\Delta^2/(8Y)+o(1)
               =Y+\Delta/2-\alpha+o(1).
\]
Here \(\Delta\) is odd for \(k=44\) and even for \(k=29\), because \(P\) is odd and \(Y\) has the parity of \(g\). In the first case \(\alpha=(1-\eta)/2\), in the second \(\alpha=(2-\eta)/2\); in both cases \(\sqrt n-s\to\eta/2\). Therefore \(R/s\to\eta\) and \((s-Y)/\sqrt{s}\to\sqrt{2\alpha}=c_\eta\), as claimed.

Two unconditional finite checks realize these row geometries on multiples of \(360360\). With \(Q=2^{61}-1\) and \(q=47\), the \(k=44\) row has \(R/s=0.49999857\ldots\) and \((s-Y)^2/s=0.50000143\ldots\); the \(k=29\) row has \(R/s=1.49999955\ldots\) and \((s-Y)^2/s=0.50000045\ldots\). Their divisor counts are 48 and 32, respectively. The checker rebuilds Lucas certificates for both large factors and verifies their CRT classes. These examples concern the designated row. Simultaneous success elsewhere uses the conditional theorem. [Exact integers and outputs](joint-depth-check.jsonl) · [Independent prime and divisor checks](joint_depth_check.py)

## A strict failure detectable only at the final integer cutoff

For every fixed \(K\ge29\) there is a fixed \(k_0>K\) and an infinite, unconditional family \(n\equiv0\bmod L\), with \(L\) as above, such that \(n-k_0=\lfloor\sqrt n\rfloor^2\),
\[
 2H_{\lfloor\sqrt n\rfloor-1}(n-k_0)=k_0+2,\qquad
 \tau(n-k_0)=k_0+3 .
\]
Under Hypothesis H one may require genuine success at every \(1\le h\le K\), including all fourteen mandatory prime cofactors. The larger intervening shifts are unrestricted.

Put \(s_0=6^5\) and take a unit \(b\bmod L\) with \(s_0b\equiv27\bmod121\). Such a unit exists by CRT, and \(27^2\equiv3\bmod121\). Since \(726=6\cdot121\) divides \(L\) and \((s_0b)^2+360\) is divisible by 726, choose a positive integer \(a\) solving
\[
           726a\equiv-(s_0b)^2-360\pmod L,\qquad k_0=726a+360>K.
\]
Fix a prime \(q>k_0+2K+4\), set \(s=s_0q^a\), and take \(c\equiv bq^{-a}\pmod L\). For a prime \(P=Lt+c\), put \(Y=sP\) and \(n=Y^2+k_0\). Dirichlet's theorem gives infinitely many such \(P\), and \(L\mid n\). These satisfy
\[
 \tau(n-k_0)=3\cdot 11^2(2a+1)=k_0+3 .
\]
For large \(t\), \(Y=\lfloor\sqrt n\rfloor\). Pairing about the central divisor \(Y\) proves the two asserted equalities. A square correction of one at \(D=Y\) still leaves a true strict violation.

To enforce the finite prefix, adjoin \(F_h=(Y^2+k_0-h)/h\) for \(1\le h\le K\). These integral quadratics have negative discriminant. At primes dividing \(L\) they are \(-1\) and \(P\) is a unit. At \(q\) the values \(hF_h\equiv k_0-h\) are nonzero. At every remaining prime there are at most \(2K+1\) roots and no identically zero form. Applying Hypothesis H again gives \(\tau(n-h)=2\tau(h)\le h+2\) for all \(h\le K\).

For a finite arithmetic example on the mandatory modulus, take
\[
 Y=139\cdot2^{20}3^9 7^5=48216558177091584,\quad
 k_0=25704,\quad n=Y^2+k_0=2324836482444857293857173123654760 .
\]
Here \(360360\mid n\), \(\tau(Y^2)=3\cdot41\cdot19\cdot11=25707\), and the cutoff \(D=Y-1\) returns \(2H_D(Y^2)=25706=k_0+2\). This example asserts the square-row obstruction independently of the other shifts.
