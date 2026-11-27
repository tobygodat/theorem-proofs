# A growing-prime obstruction to divisor sieves for Erdős–Selfridge #647

For arbitrarily large \(n\), every shift violating \(\tau(n-k)\le k+2\) must have **at least two prime factors, counted with multiplicity, exceeding \((1-o(1))\log n\)** in \(n-k\). More precisely, for each large parameter \(y\), assign each prime \(17\le p\le y\) either residue 0 or residue \(-4\). There exist integers \(n\) with \(\log n=(1+o(1))y\) that realize all these assignments, have exactly the valuations of \(360360\) at the primes through 13, and satisfy

\[
 2\tau((n-k)_{\le y})\le k+2\qquad(1\le k<n).
\]

The construction can additionally ensure that shift \(k=1\) actually violates the full inequality. Here \(m_{\le y}\) denotes the part of \(m\) supported on primes at most \(y\). The scale is sharp up to the factor \(1+o(1)\) for a result allowing arbitrary prescriptions, since prescribing 0 at every high prime makes \(\prod_{17\le p\le y}p\) divide \(n\).

## Proof

Use the all-shift inequality (1) for \(b=82522440\) in [the structural note](obstruction.md). Give small primes \(p\le13\) the center \(a_p=-b\). The other centers are \(a_p\in\{0,-4\}\) as prescribed. Let \(K_0\) be a fixed large integer, chosen below. At all primes through \(b+K_0+4\) choose an exponent \(e_p\ge1\) with \(p^{e_p}>b+K_0+4\). Give larger primes exponent 1. Take \(y>b+K_0+4\), form \(M=\prod_{p\le y}p^{e_p}\), and let \(0\le a<M\) satisfy \(a\equiv a_p\pmod{p^{e_p}}\). If an explicit true violation is wanted, choose two distinct primes in \((y,2y)\), extend the CRT class by requiring \(a\equiv1\) modulo both, and include them in \(M\). Then \(n-1\) is divisible by both and has at least four divisors. The prime number theorem gives \(\log M=(1+o(1))y\), since the extra small-prime powers have fixed product and the two extra primes cost \(O(\log y)\) in \(\log M\).

Choose \(t\) uniformly among integers \(T\le t<2T\), where \(T=\lceil\exp(y/\sqrt{\log y})\rceil\), and put \(n=a+Mt\). Uniformly in \(t\) and all high-prime assignments, \(\log n=(1+o(1))y\). At \(k\le K_0\) the relevant valuations are fixed exactly, so (1) proves the required inequality. The elementary bound \(\tau(m)\le\exp(O(\log m/\log\log m))\) shows that there is an absolute \(C\) such that \(2\tau(m)\le K=\lceil\exp(Cy/\log y)\rceil\) for every positive \(m<n\). Thus all \(k\ge K\) pass automatically. For completeness this divisor bound follows by splitting at \(p=\sqrt{\log m}\). The small primes contribute \(O(\sqrt{\log m}\log\log m)\) to \(\log\tau(m)\), while on the large primes \(\log(e+1)\le e\log2\) and \(\sum e\le 2\log m/\log\log m\).

Fix an intermediate shift \(K_0<k<K\). Consider a comparison model that lifts the fixed residue of \(n\) independently and uniformly to arbitrary higher powers at each prime. If \(v_p(k-a_p)<e_p\), this exponent is already exact. Otherwise \(v_p(n-k)=e_p+G_p\), with independent variables satisfying \(\Pr(G_p\ge j)=p^{-j}\), \(j\ge0\). Set \(F(k)=k(k+4)(k+b)\). All potentially contributing primes divide \(F(k)\). The product \(\prod_{p\le y}p^{\min(e_p,v_p(k-a_p))}\) divides \(F(k)\) as well. Since \(e+G+1\le(e+1)(G+1)\) and \(E(G_p+1)^2\) is bounded by an absolute constant \(D\), in the model

\[
 E_m\tau((n-k)_{\le y})^2\le \tau(F(k))^2 D^{\omega(F(k))}\ll_b k^{1/2}.
\]

The last inequality follows from \(2^{\omega(F)}\le\tau(F)\), \(F(k)=O_b(k^3)\) and \(\tau(F)=F^{o(1)}\). Its constant is independent of \(K_0\), all chosen exponents, \(y\), and the prescribed prime residues. Markov's inequality now gives

\[
 \Pr_m\bigl(2\tau((n-k)_{\le y})>k+2\bigr)\ll_b k^{-3/2}.
\]

To transfer this estimate to actual integers, cap every exponent at \(E=\lceil3y/\log2\rceil\). This leaves actual exponents unchanged for large \(y\). Capping can only decrease the model probability of failure. Let \(s\) denote the number of primes with a free lift, so \(s\le\omega(F(k))\). There are at most \((E+1)^s\) capped exponent vectors. For any free prime, the event of an exact exponent is the difference of two nested divisibility conditions on \(t\), each giving one residue modulo a power of that prime. At the cap only one condition is needed. Expanding their product yields at most \(2^s\) signed CRT residues. Each one's actual probability differs from its independent-model probability by at most \(1/T\). Thus, for each \(k\), the actual failure probability exceeds the model bound by at most \((2E+2)^s/T\).

Since \(s!\le F(k)\le O_b(K^3)\), uniformly \(s=O(y/(\log y)^2)\). Consequently the errors summed over all intermediate \(k\) are at most

\[
 \frac{K}{T}\exp(O(y/\log y))=o(1).
\]

Choose \(K_0\) so the tail of the fixed convergent bound \(\sum_{k>K_0}O_b(k^{-3/2})\) is below \(1/4\). With positive probability all intermediate shifts pass. The small and large shifts pass deterministically, which proves the claim. If \(\tau(n-k)>k+2\) then multiplicativity now forces the cofactor supported on primes \(p>y\) to have more than two divisors.
