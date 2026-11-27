# Erdős–Selfridge 647: counting short prefixes and testing the tail

Write \(C_K(I)\) for the number of integers \(n\in I\), \(n>K\), for which
\(\tau(n-k)\le k+2\) at every \(1\le k\le K\). A full witness has this property for every \(K<n\). Mathlib gives \(\sigma_0(0)=0\), so the additional shift \(k=n\) in the formal question is automatic.

## Exact fixed-shift exclusions and 57 additional residue classes

**Proposition.** Put \(Q=360360\), \(S=17\cdot19\cdot23\cdot29=215441\), and \(M=QS\). Among the \(S\) residue classes of \(t=n/Q\) modulo \(S\), **4,374 survive every eventual single-shift exclusion**. Every positive multiple \(n\) of \(Q\) in each of the other 211,067 classes fails its assigned shift. The set of 4,374 is contained in the published list of 4,431. The 57 extra exclusions appear in the accompanying CSV with one verifiable divisor and shift per class. Tölö's theorem makes \(Q\mid n\) necessary for every full witness \(n>10^5\). [Published table at the compared revision](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/data/rung4_survivors.json.gz) · [Published sieve and hypotheses](https://github.com/fjordmindlabs/math/tree/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse)

For one of the 57 classes, \(n\) is congruent to \((0,7,22,16)\) modulo \((17,19,23,29)\) respectively. At \(k=45\) the divisor
\[
 570285=3^2\cdot5\cdot19\cdot23\cdot29
\]
divides \(n-45\). Its \(48\) divisors already exceed the permitted \(47\). This particular exclusion needs neither a size bound beyond \(n>45\) nor the congruence modulo 17.

**Sharp criterion.** For any modulus \(M\ge1\), residue \(r\), and fixed \(k\ge1\), let \(d=\gcd(M,r-k)\) (positive gcd). Then
\[
 \liminf_{t\longrightarrow\infty}\tau(Mt+r-k)=2\tau(d). \tag{A}
\]
All the integers \(m=Mt+r-k\) are multiples of \(d\). Once \(m>d^2\), each divisor \(b\mid d\) gives distinct divisors \(b\le d\) and \(m/b>d\). Conversely, \((Mt+r-k)/d\) ranges over a primitive progression, hence equals primes \(q>d\) infinitely often by Dirichlet's theorem (Euclid suffices for modulus 1). Along those terms \(\tau(dq)=2\tau(d)\). Thus a single fixed shift disproves all sufficiently large members of a residue class **if and only if** \(2\tau(d)>k+2\). In particular, no \(k>2\tau(M)-3\) can do so. For a surviving class, the infinitely many integers that satisfy any particular shift may depend on that shift.

**Finite exceptions.** If \(d\mid m\), write \(m=du\). Whenever \(\tau(du)<2\tau(d)\), every prime of \(u\) already divides \(d\), since a new prime would double the divisor count. Write \(d=\prod p^{e_p}\), \(u=\prod p^{f_p}\) on this support. Then
\[
 2>\prod_p\left(1+\frac{f_p}{e_p+1}\right)
 \ge 1+\sum_p\frac{f_p}{e_p+1}
 \ge 1+\frac{\Omega(u)}{1+\max_p e_p}.
\]
For \(d>1\) this gives \(\Omega(u)\le\max_p e_p\). At \(d=1\) the exceptional \(u\) is just 1. Here \(M=2^3 3^2 5\cdot7\cdot11\cdot13\cdot17\cdot19\cdot23\cdot29\), so only products of at most three of its ten primes need be considered. Also \(\tau(Mu)/\tau(M)\le\tau(du)/\tau(d)\) for \(d\mid M\), from the same prime-power ratios. Keeping the \(u\) with \(\tau(Mu)<2\tau(M)\) leaves 23 possible values including 1; the largest is 58. For any selected \(d,k\) with \(2\tau(d)>k+2\), take \(u_{\max}\) as the greatest of these with \(\tau(du)\le k+2\), using zero for an empty list. Every \(n>k+du_{\max}\) in that fixed-shift progression fails.

**Enumeration.** For every \(d\mid M\), enumerate \(1\le k\le 2\tau(d)-3\) with \(a=\gcd(d,Q)\mid k\). The condition \(d\mid Qt-k\) then means exactly
\[
 t\equiv (k/a)(Q/a)^{-1}\pmod{d/a}.
\]
For every residue \(t\bmod S\) reached, retain the certificate minimizing \(k+du_{\max}\). The largest retained threshold is \(47,397,240\). In every discarded class, its least positive representative \(n=Qt\) already exceeds its own threshold. As a separate completeness check, for each of the 4,374 survivors the script computes \(\gcd(M,Qt-k)\) and tests (A) at *every* \(1\le k\le 6141=2\tau(M)-3\). All these shifts pass that test. The published generator uses the stricter size test \(d^2+k\le10^{11}\) on its full forced divisor, even where \(\tau(d)\) alone suffices or a smaller divisor suffices. [Published generator](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/scripts/gen_rung4_certs.py)

From this folder run `python3 wheel.py` for the full local enumeration, `python3 wheel.py --compare-published` to compare the pinned archive, and `python3 check.py` for the independent finite checks. The classification concerns this exact modulus and one fixed shift assigned to each discarded class. A surviving class can still be eliminated by an argument in which the shift varies with the integer.

**A 58th class, using three shifts.** The class \(t=60268\bmod S\) survives every fixed-shift test modulo \(M\). It has \(n\bmod(17,19,23,29)=(16,0,14,7)\). Nevertheless every positive \(n\) in it fails one of \(k=8,16,152\). Thus **at most 4,373** of the 4,431 published residue classes can contain a full witness. The least positive \(n\) in the new class is \(Q\cdot60268=21,718,176,480\).

- If \(16\mid n\), then \(272=16\cdot17\mid n-16\). Pairing its ten divisors with their complements in \(n-16>272^2\) gives at least 20, exceeding 18.
- If \(n\equiv8\bmod32\), \(32\mid n-8\); pairing gives at least 12, exceeding 10.
- The remaining case is \(n\equiv24\bmod32\), since \(8\mid n\). Now \(d=32S=6,894,112\mid n-152\) and \(\tau(d)=96\). Write \(n-152=du\). If \(\tau(du)\le154\), no new prime divides \(u\). A prime among \(17,19,23,29\) in \(u\) multiplies the count by at least \(3/2\), so it can occur just once, without any other such prime and without \(2\), since \((3/2)(7/6)\cdot96=168\). Otherwise \(u=2^j\) with \(16(6+j)\le154\), hence \(j\le3\). In both cases \(u\le29\), whereas \(n>152+29d=199,929,400\).

The independent CSV audit tests 44,340 small representatives by direct partial factorization and handles every larger representative by divisor pairing. It uses neither the exceptional cofactor enumeration nor the asymptotic counting estimate.

**Lean verification of all 58 exclusions.** For every candidate \(n>100000\), the theorem `Erdos647Residues.excludes_58` proves that \((n/360360)\bmod215441\) lies outside the displayed list. A second theorem verifies that the list has 58 distinct elements. The arithmetic proof writes \(n-k=du\) on each progression. Induction on \(u\) gives a short list of multipliers that could meet the divisor budget. A prime factor of \(u\) outside \(d\) already doubles \(\tau(d)\). For primes dividing \(d\), Lean checks all transitions from a permitted multiplier after multiplying it by that prime. Every allowed multiplier is at most 34. The arithmetic progression gives \(u>34\) in every row. The 58th residue splits into four lifts corresponding to the three shifts above.

From the workspace root, run `bash research/frontier/kernel/replay.sh research/analytic/lean/Exclusions.lean`. The script checks Tölö's pinned structural lemma and the 58 exclusions with Lean 4.33.1. [Lean proof](lean/Exclusions.lean) · [Kernel output](lean/replay.log)

## All 41 earlier residue classes have compatible local data at every depth

Let \((a,b)=(n\bmod17,n\bmod19)\) run over the 41 pairs left by the published sieve with \(Q\mid n\). **For each such pair, no finite cover by congruence classes carrying one eventual failing shift apiece can eliminate the pair, even if the cover uses arbitrary new primes and higher prime powers.** Moreover, under Dickson's conjecture, for each pair and each fixed \(K\), infinitely many actual integers in that pair satisfy the first \(K\) inequalities. This strengthens the familiar conditional fixed-window construction by allowing each of the 41 non-excluded residue pairs.

For a given pair prescribe one local value \(c_p\) at every prime. Take \(c_2=-8\). If \(a>0\), take \(c_{17}=a-17\), otherwise \(c_{17}=0\). Define \(c_{19}\) from \(b\) in the same way. At every remaining prime put \(c_p=0\). For \(k\ge1\) let
\[
 D(k)=\prod_p p^{v_p(k-c_p)} .
\]
This is a finite positive integer, since away from three primes it has the factorization of \(k\). The essential claim is
\[
                 2\tau(D(k))\le k+2 \qquad(k\ge1). \tag{B}
\]
For \(k<32768\), the accompanying check reconstructs the 41 pairs using (A), then computes (B) with an ordinary divisor sieve and the three exact valuation replacements. There are \(41\cdot32767\) checks.

For the remaining shifts note that \(\tau(k)\le4k^{1/3}\). Indeed the maximum of \((e+1)^3/p^e\) over \(e\ge0\) at \(p=2,3,5,7\) is respectively \(8,3,8/5,8/7\), since consecutive ratios decrease. Primes \(p\ge8\) contribute at most one by \(e+1\le2^e\). The product of the four exceptions is \(1536/35<64\).

Write \(2^j\le k<2^{j+1}\), \(j\ge15\). The factor \((1+v_2(k+8))/(1+v_2(k))\) is at most one unless \(v_2(k)=3\), and in all cases is at most \((j+2)/4\). For \(p=17,19\) the corresponding factor is at most \(1+(j+2)/4\), since \(0<k-c_p<2^{j+2}\) and \(p>2^4\). It suffices to check
\[
 8\frac{j+2}{4}\left(1+\frac{j+2}{4}\right)^2\le 2^{2j/3}.
\]
At \(j=15\) the left side is \(937.125<1024\). Each subsequent left-hand ratio is at most \((18/17)^3<2^{2/3}\). Hence \(2\tau(D(k))\le k\) for every \(k\ge32768\), proving (B).

For the unconditional assertion, consider any proposed finite collection of progression certificates for a fixed pair. Form a common multiple \(U\) of their moduli and \(Q\cdot17\cdot19\). The Chinese remainder theorem gives a residue \(R\bmod U\) agreeing with \(c_p\) at each prime power in \(U\). It has \(Q\mid R\) and the desired pair of residues. For every divisor \(V\mid U\) and every fixed \(k\), \(\gcd(V,R-k)\mid D(k)\). By (A) and (B) the residue \(R\bmod V\) cannot carry a fixed eventual failure. Thus no certificate in the proposed collection can cover this progression.

For the conditional assertion, fix \(K\), take all primes dividing \(Q\cdot17\cdot19\) and all primes \(p\le K\), and choose \(A\) supported on precisely those primes. Give each exponent in \(A\) a value greater than \(\max_{1\le k\le K}v_p(k-c_p)\) and at least its exponent in \(Q\cdot17\cdot19\). Use CRT to impose \(R\equiv c_p\bmod p^{v_p(A)}\). The \(K\) forms
\[
  F_k(t)=\frac{At+R-k}{D(k)}
\]
are distinct primitive linear forms with positive leading coefficients. For \(p\mid A\) each has nonzero constant term modulo \(p\) and slope divisible by \(p\). For \(p\nmid A\) one has \(p>K\), so the forms cannot collectively cover every residue. Dickson therefore predicts simultaneous prime values exceeding all the \(D(k)\), which gives \(\tau(At+R-k)=2\tau(D(k))\) throughout the chosen window. The modulus \(A\) and integers \(t\) depend on \(K\).

## A uniform bound for the prefix

**Proposition.** Fix
\[
0<a<\frac{\log 2}{1+\log 2}=0.40938\ldots .
\]
For \(X\) sufficiently large, let \(H=\lfloor(\log X)^a\rfloor\). There is \(c_a>0\) such that, uniformly over every interval \(I\) of \(X\) consecutive integers,
\[
 C_H(I)\le X\exp\{-c_aH\log\log X\}.
\]
In particular, at \(a=1/4\) one may take \(c_a=1/9\) for all sufficiently large \(X\). This bounds the count of full witnesses as well, with at most \(H\) extra integers if the interval starts below \(H\). The estimate strengthens the asymptotic savings in the growing-window bound stated in Hughes's consolidation paper. The argument below is independent of the modular classification. [Hughes, §3](https://github.com/scottdhughes/erdos647-proof-chain/blob/main/paper/main.tex)

**1. A necessary condition.** Take any finite set \(P\) of primes greater than \(H\). Put
\[
 Z(n)=\#\{p\in P:n\bmod p\in\{1,\dots,H\}\},\qquad
 T=\sum_{k=1}^H\lfloor\log_2(k+2)\rfloor .
\]
Here \(\log_2 u=(\log u)/(\log 2)\). Each \(p\) counted by \(Z\) divides exactly one of the shifts. The \(2^{\omega(m)}\) squarefree divisors of \(m\) give \(2^{\omega(m)}\le\tau(m)\). Consequently \(Z(n)\le T\) for every counted prefix, and \(T\le H\log_2(H+2)\).

**2. A finite inequality.** Let \(0<\lambda<1\), \(r\ge2\) be even, and \(M=\lambda H\sum_{p\in P}1/p\). Then
\[
 C_H(I)\le(1-\lambda)^{-T}
 \left[
 X e^{-M}+\frac{XM^{r+1}}{(r+1)!}
  +\sum_{j=1}^r{\lvert P\rvert\choose j}(\lambda H)^j
 \right]. \tag{1}
\]
For an integer \(s\ge0\), the Taylor polynomial of degree \(r\) of \((1-\lambda)^s\) at \(\lambda=0\) is an upper bound, and its excess is at most \(\lambda^{r+1}\binom{s}{r+1}\). This follows from the sign of the derivative of order \(r+1\) and the Taylor remainder, with equality when \(r\ge s\).

For a set \(J\) of \(j\) primes of \(P\), the simultaneous divisibility events select exactly \(H^j\) classes modulo \(\prod_{p\in J}p\) by the Chinese remainder theorem. Their count on \(I\) equals \(X\prod_{p\in J}(H/p)\) with absolute error at most \(H^j\), regardless of the location of \(I\). Thus sums of the coefficients \(\binom{Z(n)}{j}\) agree, up to errors at most \(\binom{|P|}{j}H^j\), with \(X\) times the corresponding expectations for independent Bernoulli variables with parameters \(H/p\).

For the independent sum \(Z_*\), the exact expectation of \((1-\lambda)^{Z_*}\) is \(\prod_{p\in P}(1-\lambda H/p)\le e^{-M}\). Its degree-\(r\) truncation has excess at most \(\lambda^{r+1}\mathbb E\binom{Z_*}{r+1}\le M^{r+1}/(r+1)!\). Combining the two truncation bounds and the CRT errors gives (1), since a counted prefix contributes at least \((1-\lambda)^T\). Independence is used only in evaluating the main term of a finite polynomial.

**3. Choice of parameters.** Let \(L=\log\log X\), \(r=2\lceil10HL\rceil\), \(y=X^{1/(4r)}\), and \(P=\{p:H<p\le y\}\). Here \(y>H\) for large \(X\). The prime harmonic sum \(\sum_{p\le u}p^{-1}=\log\log u+O(1)\) gives
\[
 M=(\lambda(1-a)+o(1))HL,
\]
because \(\log\log y=L-\log(4r)=(1-a)L+O(\log L)\) and \(\log\log H=O(\log L)\).
For large \(X\), \(M\le 2HL\) and
\[
 \frac{M^{r+1}}{(r+1)!}\le(e/10)^{r+1}.
\]
The CRT error in (1) is at most \(r(Hy)^r=X^{1/4+o(1)}\), since \(r\log H=O(HL^2)=o(\log X)\). Finally put \(s=-\log(1-\lambda)\). The prefactor in (1) is at most
\(\exp\{(sa/\log 2+o(1))HL\}\).
The main saving has coefficient
\[
 b=\lambda(1-a)-\frac{sa}{\log 2}.
\]
As \(\lambda\downarrow0\), \(s/\lambda\to1\), so a fixed \(\lambda>0\) with \(b>0\) exists throughout the stated range of \(a\). Choose it small enough that \(sa/\log 2<1\). Both error terms in (1) are then smaller than the main upper bound for large \(X\). Any \(0<c_a<b\) works. Taking \(a=1/4\), \(\lambda=1/2\) gives \(b=1/8\), hence the stated \(1/9\).

The right side still grows like \(X^{1-o(1)}\). It does not settle whether one witness exists. Hughes's paper uses \(\Omega(m)+1\le\tau(m)\), allowing an aggregate budget quadratic in \(H\). Counting distinct large primes gives the stronger budget \(H\log_2(H+2)\), enabling a power of \(\log X\) in the window.

The same estimate holds if the permitted excess \(2\) is increased to \(H\). Indeed, \(\tau(n-k)\le k+H\) then gives \(T\le H\log_2(2H)\), with the same leading coefficient. In particular, outside an exceptional set of the size in the proposition, some \(1\le k\le H\) satisfies \(\tau(n-k)-k>H\). This quantitative density-one statement addresses the proposed limit without proving convergence for every \(n\).

## How many good prefixes would suffice?

Let \(B_K(X)\) count \(24<n\le X\) satisfying the first \(\min(K,n-1)\) shifts, and let \(B(X)\) count full witnesses in the same range. For \(X,K\ge1\),
\[
 0\le B_K(X)-B(X)
 \le \sum_{1\le m<X}(\tau(m)-K-3)_+
 \le \frac{X(1+\log X)^3}{4(K+3)}. \tag{2}
\]
For a missed failure, \(m=n-k\) and \(K+1\le k\le\tau(m)-3\). The number of such \(k\) for a given \(m\) is at most the positive part in (2). For \(A>0\), \((t-A)_+\le t^2/(4A)\). On prime powers, \((e+1)^2\le\binom{e+3}{3}\), hence \(\tau(m)^2\le d_4(m)\) multiplicatively. Counting ordered quadruples of positive integers gives \(\sum_{m\le X}d_4(m)\le X(\sum_{j\le X}1/j)^3\).

Thus a lower bound for \(B_K(X)\) exceeding the right side of (2) would give a witness. For any fixed polylogarithmic \(K\) longer than the window of the proposition, the upper bound on the prefix count is already smaller than this coarse tail allowance as \(X\to\infty\). Such an averaging proof would need a conditional estimate for tail failures among the rare good prefixes, or a substantially longer window together with a corresponding prefix lower bound.

## What a congruence or reverse-factorial construction can give

In particular (A) shows why the zero class survives for every modulus \(M\). Its liminf is \(2\tau(\gcd(M,k))\le2\tau(k)\le k+2\), since each proper divisor of \(k\) is at most \(\lfloor k/2\rfloor\).

**Two shifts already encode Sophie Germain primes.** For \(n>10\), shifts \(1,2\) pass together precisely when \(n=2q+2\) and both \(q,2q+1\) are prime. Indeed \(n\) must be even, since an even positive integer with at most three divisors is \(2\) or \(4\). Then \(n-1\) is prime or an odd prime square. In the latter case \(8\mid n-2\), whereas the only multiple of 8 with at most four divisors is \(8\). The even integer \(n-2>8\) with at most four divisors consequently equals twice an odd prime. The converse follows directly.

**The known fixed prefix always stops early for R1.** Let \(Q_K=\operatorname{lcm}(1,\ldots,K)\). If all \((Q_K/k)t-1\) are primes greater than \(k\), then \(n=Q_Kt\) has \(\tau(n-k)=2\tau(k)\le k+2\) for \(1\le k\le K\). For fixed \(K\) these distinct primitive linear forms are admissible since \(t\equiv0\pmod p\) avoids all their roots for every prime \(p\). Dickson's conjecture would give infinitely many such \(t\) for each fixed \(K\). Erdős explicitly distinguished this assertion from the full condition. [Erdős, Acta Math., p. 72](https://users.renyi.hu/~p_erdos/1979-23.pdf) · [Hughes's finite-window lemma](https://github.com/scottdhughes/erdos647-proof-chain/blob/main/lean/Erdos647ConditionalFiniteWindow.lean)

For every \(K\ge1\) and every such multiple \(n>24\), even without the primality assumption, the first unchecked shift \(k=K+1\) still satisfies the site's R1 test
\[
 (K+4)^6\le139^6(n-K-1). \tag{3}
\]
For \(K\le12\), \(K+4\le16<139\) and \(n-K-1\ge1\). For \(K\ge13\), take the largest power \(\le K\) of each of \(2,3,5,7,11,13\). Each exceeds \(K/p\) and their product divides \(Q_K\), giving \(Q_K>K^6/30030\). Also \(Q_K\ge K(K-1)\ge2(K+1)\). Thus \(n-K-1\ge Q_K/2>K^6/60060\), and \(139^6/60060>2^6\), while \(K+4\le2K\). This proves (3). The fixed-prefix guarantee alone can therefore never discharge all shifts demanded by R1. The next shift may of course pass after a separate check. [Exact R1 hypotheses](https://lefttosolve.com/p/Erdos647.erdos_647/agent.txt)

Even the exact monotone envelope \(D(x)=\max_{1\le m\le x}\tau(m)\) cannot make this cutoff work at \(K\). For \(K\ge16\), \(Q_K/2\) is divisible by every prime \(\le K\). Thus \(D(n-K-1)\ge\tau(Q_K/2)\ge2^{\pi(K)}>2K\). For the last inequality, \(\pi(16)=6\) and Bertrand's postulate gives \(\pi(2^j)\ge j+2\) for all \(j\ge4\). This is an obstruction to a single uniform bound on \(\tau(m)\) after the prefix. It gives no failure at \(m=Q_K/2\) itself.

## Relevant primary sources and their precise scope

- Erdős, §4 of the 1979 *Mathematics Magazine* paper, records \(n=24\) and proposes the global divergence of the excess. Page 72 of the other 1979 paper gives the conditional fixed-window assertion. [Mathematics Magazine](https://users.renyi.hu/~p_erdos/1979-22.pdf) · [Acta Mathematica](https://users.renyi.hu/~p_erdos/1979-23.pdf)
- Tao and Teräväinen, Theorem 1.1, prove a linear bound on \(\Omega(n+k)\) for infinitely many \(n\) and every \(k\ge1\). Remark 1.2 explicitly identifies #647 as beyond that result. [Paper](https://arxiv.org/html/2512.01739v2)
- Lau, Theorem 1.3, proves that for infinitely many \(n\) one has \(\Omega(n-k)\le C\log k\) simultaneously for \(2\le k<n\). The inequality \(\tau(m)\le2^{\Omega(m)}\) gives \(\tau(n-k)\le k^{C\log2}\). The theorem leaves \(k=1\) unrestricted and gives no \(C\le1/\log2\). Lau's §7 short-interval assumptions are conjectures. [Paper, pp. 2–3 and 30–32](https://arxiv.org/pdf/2604.15042v3)
- The Grimm representative theorem discussed by Erdős and Pomerance guarantees one distinct prime divisor per shift in a window of order \((\log n/\log\log n)^3\). That is compatible with the upper budgets \(\tau(n-k)\le k+2\). Goldston, Graham, Pintz and Yıldırım obtain two almost-prime values among three admissible forms and related simultaneous divisor counts. A prespecified pair of prime forms is already necessary at shifts \(1,2\) of #647. [Erdős–Pomerance, p. 45](https://renyi.hu/~p_erdos/1983-01.pdf) · [Goldston et al.](https://arxiv.org/abs/0803.2636)
- Pliego, Sun and Wang prove averaged divisor correlations for almost all intervals **and** almost all shifts in specified ranges. A full-witness assertion requires a common \(n\) and every shift. [Paper](https://arxiv.org/abs/2503.02962)
- Tölö reports a Lean kernel certificate through \(10^{13}\), extending Mian–Siddique's \(10^9\). Veljjanoski reports a GPU exclusion through \(10^{22}\). These are the authors' reported runs. [Tölö's certificate and theorem](https://github.com/fjordmindlabs/math/tree/main/erdos647-sparse) · [Mian–Siddique](https://arxiv.org/abs/2608.17880) · [Veljjanoski's logs and scope](https://github.com/veljjanoski/erdos647)
