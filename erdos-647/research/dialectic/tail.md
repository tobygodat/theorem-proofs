# Which shifts remain after conditioning on primes

Write \(\tau(m)\) for the number of positive divisors of \(m\) and put
\[
   \alpha=\min_{s>1}(2^s-1)/(s-1)=2.9882062978\ldots .
\]
A shift \(k\) fails at \(n\) when \(1\le k<n\) and \(\tau(n-k)>k+2\). The two results below concern actual integers. The second conditions on simultaneous primality at a prescribed finite set of shifts.

## The tail on a growing progression

Fix \(\varepsilon>0\) and let \(H=(\log X)^{\alpha+\varepsilon}\). Uniformly for every integer \(1\le M\le X^{1/4}\), a proportion \(1-o(1)\) of the multiples of \(M\) in \((X,2X]\) pass **every** shift \(k>H\). This applies to the growing modulus in the constructive thread. The obstruction thread also constructs \(X^{1-o(1)}\) integers on that progression with a tail failure. That count can be a vanishing fraction of the progression. [Tail-failure construction](obstruction.md)

More precisely, for every fixed \(s>1\), \(L=\log X\), and \(H\ge2\), the number of pairs \((n,k)\) with \(M\mid n\), \(X<n\le2X\), and \(k>H\) failing is
\[
 \ll_s \frac{X}{M} L^{2^s-1} H^{1-s}(\log(2H))^{2^s-1}.
\tag{1}
\]
For \(k>X/2\) the divisor bound \(\tau(n-k)\le2\sqrt{2X}\) makes failure impossible for large \(X\). Fix \(k\le X/2\), put \(g=\gcd(k,M)\), \(Q=M/g\), and write \(n-k=gv\). Then \(v\equiv-k/g\bmod Q\) is in a coprime residue class, and \(\tau(gv)\le\tau(k)\tau(v)\). Its interval has length \(Y=X/g\) and upper endpoint between \(3Y/2\) and \(2Y\). Since \(Q\le Y^{1/4}\) and \(Y\ge X^{3/4}\), Shiu's bound for \(f(v)=\tau(v)^s\) gives
\[
 \sum_{\substack{X<n\le2X\\M\mid n}}\tau(n-k)^s
 \ll_s \tau(k)^s\frac{Y}{\phi(Q)L}
 \exp\!\left(\sum_{\substack{p\le2Y\\p\nmid Q}}\frac{2^s}{p}\right)
 \ll_s \frac XM\,\tau(k)^s L^{2^s-1}.
\]
Here all primes of \(Q\) are below \(2Y\). The factor \(Q/\phi(Q)\) times \(\exp(-2^s\sum_{p\mid Q}1/p)\) is bounded uniformly in \(Q\), by taking logarithms and summing \(O(p^{-2})\). The hypotheses on \(f\) follow from \((j+1)^s\le 2^{sj}\) and \(\tau(v)^s=v^{o(1)}\). [Shiu, Theorem 1](https://doi.org/10.1515/crll.1980.313.161) · [Statement with uniformity, Theorem A](https://www.pollack-math.net/brunmultiplicative4.pdf#page=1)

The positive divisor expansion for \(\tau^s\) gives \(\sum_{j\le u}\tau(j)^s\ll_s u(\log(2u))^{2^s-1}\). Sum the last display with weight \(k^{-s}\) over \(k>H\) by partial summation to obtain (1). Taking a minimizing \(s\) makes \(L^{2^s-1}H^{1-s}=L^{-\varepsilon(s-1)}\). [Divisor moment derivation](../density/typical-excess.tex)

At the constructive thread's specific cutoff \(H=L^{3.1}\), an elementary proof uses \(s=2\) and \(\tau(v)^2\le d_4(v)\). For each ordered factorization \(v=a b c d\) choose a largest factor. The product of the other three is \(u\le(2Y)^{3/4}\) and is coprime to \(Q\). The largest factor lies in a single residue class modulo \(Q\), giving at most \(2Y/(Qu)+1\) choices. The resulting fourfold divisor sum is
\[
 \ll \frac YQ(\log(2Y))^3+Y^{3/4}(\log(2Y))^2
 \ll \frac XM L^3,
\]
since \(M\le X^{1/4}\). Thus the fraction failing after \(L^{3.1}\) is \(O(L^{-0.1}(\log L)^3)\) by elementary counting alone.

## Simultaneous early and late shifts

Fix an integer \(J\ge1\) and a multiple \(M\) of \(\operatorname{lcm}(1,\ldots,J)\). Let \(\mathcal A\) contain the integers \(n=Mt\in(X,2X]\) for which all \(J\) forms \(F_j(t)=(M/j)t-1\), \(1\le j\le J\), are prime. Every such \(n\) passes shifts \(1\) through \(J\), since \(\tau(n-j)\le2\tau(j)\le j+2\). For every fixed \(\varepsilon>0\) and \(H=L^{\alpha+\varepsilon}\),
\[
 \#\{n\in\mathcal A:\text{some }k>H\text{ fails}\}
   =o_{J,M,\varepsilon}\big(X/L^J\big).
\tag{2}
\]
This upper bound is unconditional. When \(J=1\), the prime number theorem in a fixed arithmetic progression gives \(\#\mathcal A\asymp_M X/L\). Thus infinitely many \(n\) have \(n-1\) prime and pass **all** \(k>L^{\alpha+\varepsilon}\). For any fixed \(J\), the quantitative Hardy–Littlewood prime-tuples conjecture gives \(\#\mathcal A\asymp_{J,M}X/L^J\). The forms are distinct, nonproportional and admissible, since all are \(-1\) at \(t=0\). Under that conjecture a proportion \(1-o(1)\) of this family passes both the initial and the late shifts. The intermediate range \(J<k\le H\) is still required for a witness.

To prove (2), retain the notation \(g,v,Y\) and take \(H<k\le X/2\), with \(H>J\). For every prime
\[
 J<p\le \min\bigl((2X-k)/g,\,X/(3J)\bigr),\qquad
 p\nmid M\prod_{j=1}^{J}(k-j),
\]
the residue of \(v\) avoids the \(J\) classes \(-(k-j)g^{-1}\bmod p\). These are distinct and nonzero. Indeed \(g v+k-j = j F_j(t)\), and each prime value \(F_j(t)>X/(3J)\). Drop the congruence on \(v\bmod Q\) for an upper bound. Apply Pollack's sieve for nonnegative multiplicative functions to \(f(v)=\tau(v)^s\), excluding these \(J\) residues at each displayed prime and zero residues elsewhere. Its implied constant depends on the fixed \(J,s\). [Pollack, Theorem 1.1](https://www.pollack-math.net/brunmultiplicative4.pdf#page=2)

The missing primes from \(M\) and those above the displayed cutoff cost \(O_{J,M}(1)\) in the sum of reciprocals. Each prime from \(\prod_{j\le J}(k-j)\) is at most \(k\), so the loss from those primes is at most \(\log\log(2k)+O(1)\). Mertens' estimate in Pollack's bound therefore gives
\[
 \sum_{n\in\mathcal A}\tau(n-k)^s
 \ll_{J,M,s} X L^{2^s-1-J}\tau(k)^s (\log(2k))^J .
\]
After weighting by \(k^{-s}\) and summing, the fraction relative to \(X/L^J\) is
\[
 \ll_{J,M,s}
 L^{2^s-1}H^{1-s}(\log(2H))^{2^s-1+J}=o(1).
\]
This proves (2) and locates the unresolved simultaneous conditions in a single growing middle interval.
