# Dividing a tight source in Erdős–Selfridge #647

Write \(\mathcal P(n)\) for \(\tau(n-k)\le k+2\) at every \(1\le k<n\), \(G(m)=m+\tau(m)\), and \(E(n)=\max_{m<n}G(m)-n\), with positive integer sources throughout. For a large solution \(n\), the sources at distances \(2,4,6\) all reach \(n+2\). The earliest source \(w\) reaching this endpoint is the preceding strict record of \(G\). A *tight source* below is any \(w=n-b\) with \(b\ge1\) and \(D=\tau(w)=b+2\). Its existence alone makes sense even when some other source goes farther.

1. At a full solution \(n=2u\), the odd sources at \(u\) have maximum excess exactly 1. If the even sources have excess at most 3, one specific even square decides whether \(u\) is a smaller solution.
2. A long tight source itself rules out all but \(O(\log D)\) of the \(D\) possible ceilings \(\lceil n/d\rceil\), \(d\mid w\). Most choices also fail throughout an interval of length \(D^{1/2-\epsilon}\) to their right.
3. For any fixed \(0<\epsilon<1/2\) there are strict records with \(D\to\infty\), with \(n=w+D-2\) divisible by any prescribed modulus and all of its violations confined to shifts \(O((\log n)^4)\), at which **every** rounded quotient by a divisor \(d\ge2\) of \(w\) above 24 fails. For co-divisors \(w/d>2\), every signed translation by at most \(\exp((\log n)^{1/2-\epsilon})\) also fails.

These statements leave open the existence of a genuine solution above 24. The third construction produces an actual violation at its parent.

## The one-unit parity test

For even \(t\), define \(E_o(t)\) and \(E_e(t)\) by taking the maximum only over odd and even sources. On nonsquares the divisor count is even. Thus at an odd nonsquare the excess is odd and the cutoffs 1 and 2 agree. At an even nonsquare it is even and the cutoffs 2 and 3 agree. Let \(x=\lfloor\sqrt{t-1}\rfloor\). Every square \(y^2<x^2\) has \(\tau(y^2)\le2y-1\) by pairing divisors, and \(t-y^2\ge2y+2\). All such squares pass both cutoffs. It follows that the tests \(\mathcal P(t)\) and
\[
S(t):\qquad E_o(t)\le1,\qquad E_e(t)\le3
\]
can differ at only \(x^2\). In \(\mathcal P(t)\setminus S(t)\) it is an odd square with \(t=x^2+\tau(x^2)-2\). In \(S(t)\setminus\mathcal P(t)\) it is an even square with \(t=x^2+\tau(x^2)-3\). In each case all other sources still have to pass.

Suppose now that \(n=2u>2\cdot10^5\) satisfies \(\mathcal P(n)\). Known first-shift conditions force \(Q=360360\mid n\) and \(n-2=2p\) with \(p\) prime, so \(u\) is even. For every odd \(m=u-j\), apply the parent test to \(2m\). Since \(\tau(2m)=2\tau(m)\), we obtain \(\tau(m)-j\le1\), with equality at \(m=u-1=p\). This gives three exhaustive alternatives.

* \(E_e(u)\le2\), and \(u\) is a smaller solution.
* \(E_e(u)=3\), and the only failing source at \(u\) is its largest proper square \(x^2\), with \(x\) even and \(u=x^2+\tau(x^2)-3\).
* A source \(u-j=2^a v\), with \(a\ge1\) and \(v\) odd, satisfies
\[
 \left\lceil\frac{j+4}{a+1}\right\rceil
 \le \tau(v)\le
 \left\lfloor\frac{2j+2}{a+2}\right\rfloor .
\]
The left side expresses an excess of at least 4 at \(u\). The right side uses the actual constraint at distance \(2j\) from \(n\). The third alternative is equivalent to the existence of such a source under the parent hypothesis. [First-shift conditions](../../obstruction/obstruction.md#thirteen-compulsory-primes-for-a-genuine-candidate)

Some residue classes already decide the half. If \(8\parallel n\), then \(n-8=16p\), so \(u-4=8p\) has eight divisors. Shifts 1 through 3 pass, so 4 is exactly the half's first failure. If \(n\equiv16\bmod64\), the fourteenth-prime condition gives \(n-16=2^e p\) with \(6\le e\le8\). Hence \(\tau(u-8)=2e>10\). Shifts 1 through 7 pass, making 8 the first failure. If \(n\equiv48\bmod128\), then \(u\equiv24\bmod64\) implies \(192\mid u-24\), so \(\tau(u-24)>26\) for \(u>10^5\). Indeed, a multiple of \(192=2^6\cdot3\) having at most 26 divisors has no further prime factor and is at most \(2^{12}3\) (enumerate \((a+1)(b+1)\le26\) for \(a\ge6,b\ge1\)). Thus a large solution whose half is also a solution must have \(32\mid n\) or \(n\equiv112\bmod128\).

On either of these latter two classes the half actually passes through shift 13. All odd shifts pass by doubling. At the even shifts \(2,4,6,8,10,12\) the respective sources are \(2p,4p,6p,2^{e-1}p,10p\) or \(50p\), and \(12p\), with the primes allowed to differ. At shift 8 one has \(e=4\) if \(32\mid n\), and \(e=5\) if \(n\equiv112\bmod128\). The same first seven checks with the appropriate \(e\) prove the first-failure statements above. [Fourteenth-prime alternatives and the initial factorizations](../../prime-branches/obstruction.md#a-disjunction-at-16-56-and-120)

At small numbers both possible square discrepancies occur. At \(t=10\) the odd square 9 has excess 2, while at \(t=18\) the even square 16 has excess 3. At \(n=120\), all even sources have excess at most 2 and all odd sources have excess at most 3. Its half has odd maximum 1 and an even failure \(\tau(56)-4=4\). [Replay of the parity checks](descent_check.py)

The possible square in the middle alternative has restricted exponents. Write \(D_x=\tau(x^2)\). Because \(9\cdot5\cdot7\mid u\), \(D_x\equiv3-x^2\) modulo each of \(9,5,7\). The residue 3 is a quadratic nonresidue modulo 5 and 7, so neither prime divides \(D_x\). If \(3\nmid x\) then \(3\nmid D_x\), while \(3\mid x\) gives \(D_x\equiv3\bmod9\). Consequently every positive exponent in \(x^2\) is at least 10, apart from at most one exponent 2. Indeed the exponents \(2,4,6,8\) contribute factors \(3,5,7,9\) to \(D_x\). The exceptional exponent 2 requires \(3\mid x\).

For comparison, an odd-square tie at a full solution obeys \(D_x\equiv2-x^2\bmod Q\). All four primes \(3,5,11,13\) have 2 as a quadratic nonresidue, so all positive exponents in \(x^2\) are at least 6. If \(7\mid x\), then \(7\nmid D_x\) as well, making all positive exponents at least 16. These conditions use only the integer square root and prime valuations.

The three compulsory ties give exactly the four rounded proper quotients \(n/2,n/3,n/4,n/6\) above 24 at large \(n\). Indeed their sources are \(2p,4p,6p\). Any divisor involving the large prime gives a quotient at most 7. The other divisors belong to \(\{1,2,3,4,6\}\), and all divide \(n\). A genuinely growing choice from unshifted proper divisors of tied sources would need another tie. On the \(8\parallel n\) branch the tie at 8 supplies one. Conversely the prime-prefix construction below realizes only \(2,4,6\) as ties in any fixed prefix of length at least 6, since these are the only \(i\) with \(2\tau(i)=i+2\).

## Exact restrictions under a common divisor

Suppose \(\mathcal P(c)\) holds with \(c>10^5\). For every \(d\ge3\) and \(1\le j<c\),
\[
 \tau(d(c-j))\le dj+2 .
 \tag{1}
\]
Equality occurs exactly for \((d,j)=(4,1),(6,1),(3,2)\). In particular, if a putative solution \(n\) has a tie at \(b>6\), no divisor \(d\ge3\) of \(\gcd(n,b)\) can give another solution \(c=n/d>10^5\).

To prove (1), use \(\tau(ab)\le\tau(a)\tau(b)\). For \(d\ge5\) other than 6 one has \(\tau(d)\le d/2\). For odd \(d\ge7\), every proper divisor is at most \(d/3\), and \(\tau(5)=2\). For even \(d\ge8\), the number \(d/2-1\) in the list of possible proper divisors does not divide \(d\), since it would divide 2. For \(j\ge2\) this gives \(\tau(d)(j+2)\le dj\). At \(j=1\), \(c-1\) is prime and \(2\tau(d)\le d\). At \(d=3,4,6\), use \(\tau(d)(j+2)\) for \(j\ge2\), checking separately the few cases where it reaches \(dj+2\). These occur at \(j=2\) for \(d=3\), \(2\le j\le4\) for \(d=4\), and \(2\le j\le3\) for \(d=6\). The initial factorizations \(c-i=i p_i\) for \(1\le i\le4\), with prime \(p_i>6\), give precisely the three stated equalities including \(j=1\).

For \(d=2\) and even \(j\ge2\), \(\tau(2(c-j))\le(3/2)(j+2)\le2j+2\), with equality only at \(j=2\). At odd \(j\), \(\tau(2(c-j))=2\tau(c-j)\), so the doubled source exceeds \(2j+2\) precisely when \(c-j\) is an odd square tight at \(c\). Thus a tie at \(b>4\) with \(4\mid b\) also rules out the half \(n/2\) as a large solution. These are pointwise implications using every shift of the proposed smaller solution.

## Variable divisors of any tight source

Set \(u_d=w/d\), \(v_d=\lceil n/d\rceil=u_d+\lceil (D-2)/d\rceil\) for \(d\mid w\). The single source \(u_d\) rules out every integer in
\[
 [u_d+1,u_d+\tau(u_d)-3].
 \tag{2}
\]
For \(3\le d\le D\), we have \(\tau(d)\le3d/4\) by the preceding bounds and the cases \(3,4,6\). Thus
\[
 \tau(u_d)-\left\lceil (D-2)/d\right\rceil
 \ \ge\ \frac{D}{\tau(d)}-\frac{D}{d}-1
 \ \ge\ \frac{D}{4\tau(d)}-1
 \ \ge\ \frac{\sqrt D}{8}-1 .
 \tag{3}
\]
The last step uses \(\tau(d)\le2\sqrt d\). In particular all these ceilings fail for \(D\ge1024\). Uniformly in the same range the right margin in (2) is actually \(D^{1-o(1)}\), by the elementary maximal-order upper bound \(\max_{d\le D}\tau(d)=D^{o(1)}\). Floors with \(d\le D-2\) also lie in (2). When \(d=2\mid w\), \(4\mid w\) gives \(\tau(w/2)\ge2D/3\) and again excludes the quotient for large \(D\). If \(2\parallel w\), then \(D\) is even and the projected source has excess exactly 1 at \(n/2\).

If \(d>D\), then \(v_d=u_d+1\). It can pass its predecessor only when \(u_d=1,p,p^2\) for a prime \(p\). Consequently at most \(3+2\omega(w)\le3+2\log_2 D\) of all \(D\) ceilings can survive (2), including \(d=1,2\). Further, a surviving large solution must be \(p+1\), with \(p\mid w\) and \(p\equiv-1\bmod Q\), because \(p^2+1\) is never a multiple of 8. For the floors beyond \(D-2\), a large solution equals \(u_d\) and forces \(Q\mid w\). If also \(Q\mid n\), this forces \(D\equiv2\bmod Q\). Then exactly one prime exponent in \(w\) is odd, is \(1\bmod4\), and is either 1 or at least 33. All other positive exponents are at least 16. This follows by factoring \(D=\prod_{p^a\parallel w}(a+1)\), since \(v_2(D)=1\) and \(3,5,7,11,13\) all miss \(D\).

**Right translations for most divisors.** For every \(0<\beta<1/2\) there is a \(\delta>0\) such that all but \(O_\beta(D^{1-\delta})\) divisors \(d\) simultaneously exclude \(v_d+t\) for all integers \(0\le t\le D^\beta\) by (2). Formula (3) with the maximal-order bound handles \(3\le d\le D\). For the other divisors it suffices to show that few co-divisors have \(\tau(u_d)\le D^\alpha\), with \(\beta<\alpha<1/2\). Choose a small fixed \(s>0\), and put \(\rho=\log_2(1+2^{-s})=1-s/2+O(s^2)\). For every integer \(m\ge1\),
\[
 \sum_{i=1}^m i^{-s}\le m^\rho .
\]
Equality holds at 1 and 2. At \(m\ge3\), the increment of the right side is at least \(\rho m^{\rho-1}\ge m^{-s}\) because \(\rho+s-1>0\) and \(\log(\rho 3^{\rho+s-1})=\tfrac12(\log3-1)s+O(s^2)>0\). Multiplying over the prime powers of \(w\) gives \(\sum_{u\mid w}\tau(u)^{-s}\le D^\rho\). The number of small co-divisors is at most \(D^{\rho+\alpha s}\), whose exponent is strictly below 1 for sufficiently small \(s\).

The exponent \(1/2\) for exclusion by this one projected source is optimal. Take any squarefree \(w\) with \(r\to\infty\) prime factors and \(n=w+2^r-2\). A uniform co-divisor has \(\log_2\tau(u)\) distributed as \(\operatorname{Bin}(r,1/2)\). For \(\beta>1/2\), a proportion tending to one have \(\tau(u)<D^\beta\), so (2) cannot exclude the translation \(\lfloor D^\beta\rfloor\). The squarefree strict records in the next construction furnish examples where other sources exclude these translates.

## Strict records with no solutions near any of their large divisors

**Theorem.** Fix an integer \(M\ge1\) and \(0<\epsilon<1/2\). Infinitely many squarefree strict records \(w\) have the following simultaneous properties. Write \(D=\tau(w)\), \(N=w+D-2\) and
\[
 H=\left\lfloor\exp\big((\log N)^{1/2-\epsilon}\big)\right\rfloor .
\]
Here \(D\to\infty\), \(M\mid N\), \(N\) fails at shift 1, and every violation at \(N\) has shift \(O_{M,\epsilon}((\log N)^4)\). The successor strict record lies between \(w+D-O_{M,\epsilon}((\log N)^4)\) and \(N-1\). The divisor choices obey the following bounds.

* For **every** divisor \(u>2\) of \(w\), every pair \(1\le a,d\le H\), and every integer \(c\) with \(|au-dc|\le H\), the integer \(c\) fails the original divisor inequality.
* For every divisor \(d\ge2\) of \(w\) with \(w/d>2\), both \(\lfloor N/d\rfloor+t\) and \(\lceil N/d\rceil+t\) fail for **every** integer \(|t|\le H\). For \(t=0\) this accounts for every rounded quotient above 24, since the two omitted co-divisors \(w/d=1,2\) give outputs at most 3.
* In fact all the failures asserted in these two bullets have a violating shift \(O_{M,\epsilon}(\log N)\).

Both the numerator and the denominator in the first bullet can depend on everything known about the record. In the second the indexing divisor can be arbitrarily larger than \(H\).

**A uniform affine use of the window bound.** In an interval of \(Y\) consecutive integers \(x\), test the values \(sx+b>\log Y\), where \(s\ge1\). Put \(h=\lfloor\log Y\rfloor\), \(z=\exp(10^{-3}\sqrt{\log Y})\). If
\[
 \sum_{\substack{h<p\le z\\p\mid s}}\frac1p=o(1)
 \tag{4}
\]
uniformly in the family, then the number passing all shifts through \(h\) is
\[
 \ll Y\exp\left(-c\frac{\sqrt{\log Y}}{\log\log Y}\right).
 \tag{5}
\]
To apply the existing proof, remove the primes dividing \(s\). At every remaining prime the \(h\) labels become the distinct residues \(s^{-1}(k-b)\), so every compatible product of labels still has CRT discrepancy at most \(1/Y\). The removal changes \(\prod(1+1/p)\) by a factor \(1+o(1)\) by (4). The remaining primes have the same label probabilities and negative association used in the proof of the finite-prefix bound (5). [Growing-window proof](../../obstruction/obstruction.md#a-growing-window-of-shifts) · [Independent audit](../../review/growing-window.md)

**Parameters.** Put \(\beta=1/2-\epsilon\). Choose a fixed integer \(A>2\) and a real number \(\nu\) such that
\[
 \max(1,(A+1)\beta)<\nu<A/2.
\]
Let \(r\to\infty\), subject to the fixed congruence below, put \(Z=\exp(r^A)\), \(U=\lceil\exp(r^\nu)\rceil\), and choose an ordered sample of \(r-1\) distinct primes in \((Z,2Z]\) uniformly without replacement. Write \(C\) for the product, \(T=C^5\), \(L_0=r\log(2Z)\). Take
\[
 w=2Cq,\quad T<q\le2T,\ q\ \mathrm{prime},\qquad
 D=2^{r+1},\quad R=w+D,\quad N=R-2 .
\]
All odd prime factors of \(w\) exceed \(Z>D\). We have \(\log T\asymp\log N\asymp L_0\asymp r^{A+1}\), \(D\gg L_0^4\) and \(H+D+4<U\).

**Removing small solutions near divisors.** For an interval of length \(Y\asymp Z\) or \(Y\asymp T\), consider \(u=e x\) with \(e\) a product of other prime factors from the construction, possibly including 2. Given \(1\le a,d\le U\) and \(|h'|\le U\), seek a passing integer \(c=(aex+h')/d\). In each residue class \(j\bmod d\) giving integral values, put \(x=j+d x'\). The coefficient of \(x'\) in \(c\) is \(ae\). Each interval in \(x'\) has length \(Y/d+O(1)\), with logarithm \((1+o(1))\log Y\). Every prime factor of \(e\) is 2 or exceeds \(Z\). Even on the \(T\) range, \(\exp(10^{-3}\sqrt{\log(3T)})<Z\), since \(A>1\). The remaining forbidden reciprocal sum in (4), from \(a\), is at most \(\log a/(h\log h)=o(1)\). Also \(c\ge(Z-U)/U\gg\log(3T)\). Applying (5) to each class and adding their sizes bounds the exceptional \(x\) for this triple by
\[
 O\left(Y\exp\left(-c_1\frac{\sqrt{\log Y}}{\log\log Y}\right)\right)
 \tag{6}
\]
with an absolute \(c_1>0\) after decreasing the constant. Each excluded output outside this exceptional set has an actual violating shift at most \(\log(3T)\).

For a divisor \(u>2\) of \(2C\), choose the least slot of the sample that contributes to this divisor and condition on the other slots. The prime in this slot is uniform on a set of \(\gg Z/\log Z\) primes, by the prime number theorem. Divide (6) by this cardinality, then sum over the at most \(2^r\) slot subsets with the optional factor 2 and \(O(U^3)\) triples. The probability of any passing output is
\[
 \ll 2^rU^3\log Z\,\exp(-c_1r^{A/2}/\log\log Z)=o(1).
\]
For each fixed \(C\), the same argument over \(Y=T\) removes \(o(T/\log T)\) prime multipliers having any passing output from any \(u=e q\), \(e\mid2C\). Here dropping the primality of \(q\) in the upper bound is permitted. The factors \(2^rU^3\) are absorbed even at \(Y=Z\), since \(\nu<A/2\). These arguments give the first bullet with height \(U\).

**Retaining an actual strict record.** Choose an odd prime \(p_*\ge5\) coprime to \(M\), and take \(r\equiv1\bmod\varphi(M_{\mathrm{odd}}p_*^3)\). Require
\[
 Cq\equiv 1-2^r\bmod M,\qquad 2Cq\equiv3-D\bmod p_*^3 .
\]
These give a reduced residue class of \(q\) modulo a fixed modulus. At odd primes dividing either modulus the relevant numerator is \(-1\), and the first numerator is odd. Thus \(\gg_M T/L_0\) eligible primes exist for every \(C\). They give \(M\mid N\) and \(p_*^3\mid N-1\).

For clarity, the earlier strict-record estimate applies to this larger prime pool as follows. For \(X=2CT\), any nonzero \(h'\) and \(g=(2C,|h'|)\), the shifted moment bound is
\[
 \sum_{\substack{T<q\le2T,\ q\ {\rm prime}\\1\le2Cq+h'\le3X}}
 \tau(2Cq+h')^2\ll(T/L_0)L_0^3\,\tau(g)^2 .
 \tag{7}
\]
Its proof splits one largest factor off the four-fold divisor function of \((2Cq+h')/g\). The remaining three have product at most \((3X)^{3/4}\ll C^{9/2}\), and \(\log(T/(3X)^{3/4})\gg L_0\). Brun–Titchmarsh and \(\sum_{l\le(3X)^{3/4}}d_3(l)/\varphi(l)\ll L_0^3\) give (7) with constants independent of \(r,C,h'\). For \(0<|h'|\le10(2Z)^{6r}\), at most \(O(r)\) pool primes divide \(h'\). There are \(J\asymp Z/\log Z\) pool primes. The without-replacement bound therefore gives
\[
 {\mathbb E}_C\,\tau((2C,|h'|))^2\le4\exp(O(r^2/J))\ll1.
\]
[Detailed moment calculation, (2)–(4)](records.md#theorem-1-small-reserves-at-prescribed-multiples) · [Montgomery–Vaughan, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

Take \(K=\lceil L_0^4\rceil\). Discard \(q\) if \(\tau(w-j)\ge D+j\) for some \(j\ge1\) with \(w-j\ge1\), or if \(\tau(w+D-j)\ge j\) for \(K\le j<D\). In the latter sum the shift from \(w\) is positive, so (7) never sees \(h'=0\). Dividing the number discarded by \(T/L_0\), averaging over \(C\), and using (7) gives
\[
 O\left(L_0^3\left(\sum_{j\ge1}(D+j)^{-2}+
                    \sum_{j\ge K}j^{-2}\right)\right)=o(1).
\]
The stated uniform range for \(h'\) covers every possible nonzero summand. The preceding probability estimate for the divisors of \(2C\) now leaves a \(C\) with all its required exclusions and with fewer discarded primes than half the fixed-progression lower bound. The further \(o(T/\log T)\) exclusions for divisors involving \(q\) still leave a prime \(q\).

Every earlier source is strictly below \(G(w)=R\), and every \(w<m\le R-K\) also has \(G(m)<R\). Since \(G(N-1)>R\), the successor occurs in \((R-K,N-1]\). In particular, every shift \(k\ge K\) passes at \(N\). For \(d\ge3\) dividing \(w\), \(d>Z>D\), so the two rounded quotients are \(w/d\) and \(w/d+1\). For \(d=2\) they both equal \(w/2+(D-2)/2\). Applying the first bullet with coefficient and denominator 1 and using \(H+D+4<U\) proves the second. The proof of (6) gives the asserted bound on failing shifts.

There is an exact limit to removing the divisor condition. For every fixed \(c>24\) and \(N\ge c(c+1)\), the interval \((N/(c+1),N/c]\) has length at least 1 and contains an integer \(d\). Thus \(c=\lfloor N/d\rfloor\). Proving that every rounded quotient above 24 fails for unbounded \(N\) and completely unrestricted \(d\) would already prove that 24 is the last solution.

## All tight sources at a parent with a passing prefix

There is also a version for every tight source of the same integer when one prescribes initial prime values. Fix \(J\ge1\) and \(0<\epsilon<1/2\). On \(X<n\le2X\) put
\[
 L=\log X,\qquad W=\lfloor\exp(L^{1/2-\epsilon})\rfloor,\qquad
 B=\lceil\exp(L^{1-\epsilon})\rceil,\qquad T=\lceil L^{J+5}\rceil .
\]
There are \(\gg_J X/L^J\) integers \(n\), unconditionally for \(J=1\) and under the quantitative Hardy–Littlewood prime-tuples conjecture for fixed \(J\ge2\), with the following two properties.

* Each \(n\) is divisible by \(Q\), its first \(J\) shifts pass, shift \(J+1\) fails, and \(\tau(n-k)<k+2\) for every \(T\le k<n\).
* For every \(1\le b<T\), every \(u\mid n-b\), and every \(c>B\) with \(|au-dc|\le W\) for some \(1\le a,d\le W\), the integer \(c\) fails the original inequality.

In particular the second statement applies to **all** tight sources, with all their divisors, even when \(J\) includes the fourteen compulsory prime shifts. It covers both roundings of \(n/d_0\) at every \(d_0\mid n-b\), with every signed translation through \(W/2\), whenever the output exceeds \(B\). Indeed the difference from the co-divisor \((n-b)/d_0\) has absolute value at most \(T+1+W/2\). The growing lower cutoff \(B=X^{o(1)}\) is part of the assertion.

To obtain the prime prefix, take \(n\) a multiple of \(M_0=(Q J!)^2\) and make the \(J\) forms \((n-i)/i\), \(1\le i\le J\), prime. Prescribe also \(n\equiv J+1\bmod s^{J+4}\) at a fixed prime \(s>\max(J+1,Q)\). Admissibility follows because at primes through \(J\) they equal \(-1\), at \(s\) none vanish, and at any other prime larger than \(J\) there are at most \(J\) roots (forms with a zero linear coefficient there equal \(-1\) if the prime divides \(M_0\)). They have distinct rational roots. The quantitative conjecture on this single fixed progression gives the stated lower bound before exclusions. For \(J=1\) the prime number theorem in a fixed reduced progression gives the bound. The resulting divisor counts at the prefix are \(2\tau(i)\le i+2\), and \(s^{J+4}\mid n-(J+1)\) forces failure. The number of integers with a tie or a violation at some \(k\ge T\) is \(O(XL^3/T)\), by \(\sum_{m\le2X}\tau(m)^2\le\sum_{m\le2X}d_4(m)\ll XL^3\) and \(\sum_{k\ge T}k^{-2}\ll1/T\).

Write \(C(Y)\) for the number of full solutions in \((24,Y]\). Partial summation of the existing counting bound gives
\[
 \sum_{\substack{c>B\\\mathcal P(c)}}\frac1c
 \ll\exp\left(-c_0\frac{\sqrt{\log B}}{\log\log B}\right).
\]
For example, integrate the counting bound over dyadic intervals in \(\log c\), absorbing the lengths into its exponential. For fixed \(b,c,a,d,h\), with \(|h|\le W\), the equation \(au=dc+h\) specifies at most one positive integer \(u\), and \(u\ge c/(2W)\) since \(c>B\). The condition \(u\mid n-b\) has at most \(X/u+1\) solutions in our interval. Every relevant \(c\) is at most \(3WX\), so the number of exceptional parents is
\[
 \ll TW^3\left(XW\sum_{\substack{c>B\\\mathcal P(c)}}1/c+C(3WX)\right)=o(X/L^J).
\]
Here \(\sqrt{\log B}/\log\log B\gg L^{1/2-\epsilon/2}/\log L\), which dominates \(\log W\), and the exponent for \(C(3WX)\) likewise dominates it. Subtracting both exceptional sets proves the result. [Counting bound](../../obstruction/obstruction.md#a-growing-window-of-shifts) · [Earlier fixed-window descent result under qualitative Dickson](../algebra/descent.md)

## Certified integer checks

The snapshot contains fifteen distinct integers whose complete fourteen-prime certificates and full failure lists were available. At each integer the checker recovers **all** sources with positive excess, hence every tight shift. It factors every tight source, enumerates all its divisors \(d\ge2\), takes both roundings of \(n/d\), and certifies the first failure at every distinct output above 24. The fifteen inputs yield **1,633 parent–output pairs** after deduplication within each parent. Every output fails by shift 14. The earliest failures at the halves range from 4 to 14. [Complete per-integer results](descent-check.jsonl) · [Checker](descent_check.py)

At \(n=594789596582406292267200\) the tight shifts are \(2,4,6,30,510\). The last source factors as
\[
 n-510=2\cdot3\cdot5\cdot17\cdot73\cdot223\cdot7187\cdot155251\cdot64207153.
\]
It has exactly 512 divisors. The five ties together give 1,024 distinct rounded outputs above 24, each of which fails by shift 8. The earlier source at distance 1950 already exceeds \(n+2\).

A separate input \(N=177521263920\) realizes the three compulsory ties at the expiry of an actual strict record. Its complete tie set is \(2,4,6,14,18,126\), and \(w=N-126=177521263794\) is strict. All 245 distinct rounded outputs above 24 fail by shift 5. This parent passes through shift 6 and fails at shift 7. [Earlier independent strict-record check](checks.txt) · [Full divisor and quotient replay](descent-check.jsonl)

Reproduce this fixed set from the workspace root with

```sh
python3 research/second/records/descent_check.py --replay research/second/records/descent-check.jsonl
```

The checker bounds all shifts using the exact divisor maximum and a small-prime sieve. Testing the original strict inequality at \(n-2\) recovers precisely the possible sources at \(n\) with excess at least 1 after shifting the indices by 2 and inserting the two boundary terms. It checks source factorizations by multiplication and recursive Lucas primality certificates. A separate divisor sieve verifies both parity discrepancies on the entire range through 50,000.

## Relation to the original literature

Erdős defined the same \(H_d(n)=E(n)\), asked whether it tends to infinity, and observed that Schinzel's Hypothesis H would produce arbitrary fixed passing windows. In the same paper his Theorem 1 proves positive-density barriers for the different function \(\prod_{p^a\parallel n}a\). Its proof controls the tail on suitable multiples. His separate 1979 account records the barrier at 24. Mian and Siddique's 2026 certificate chains explicit covering intervals over a bounded range and discusses the unproved propagation step in an earlier claim. None of these papers supplies the needed halving implication. [Erdős, *Some unconventional problems in number theory*, §1 and pp. 79–80](https://www.renyi.hu/~p_erdos/1979-23.pdf) · [Erdős, *Some unconventional problems in number theory*, Mathematics Magazine, §4](https://www.renyi.hu/~p_erdos/1979-22.pdf) · [Mian and Siddique, §§2–3](https://arxiv.org/html/2608.17880v1#S2)


Hughes derives the two prime-chain families from shifts \(1,2,4,8\). This accounts for the original 2-adic branch used in the explicit half calculation above. Its prime cofactors and a putative full barrier at \(n/2\) impose different requirements on the later shifts. [Hughes, Stage 2](https://github.com/scottdhughes/erdos647-proof-chain/blob/main/paper/main.tex)

The remaining descent question is whether the full hypothesis at \(n\) forces an earlier barrier even when the half has the specified even-source failure. The strict-record construction fails at shift 1, and the prime-prefix construction fails at shift \(J+1\). Neither supplies that implication or a solution above 24.
