# Fixed exponents and orders for the base 3

Every member of \(360360\,2^a3^b\) with \(0\le a\le65\) fails, with \(b\) unbounded. The computation also excludes every \(0\le a\le100\) except for the two cases \(a=66,78\) still being analyzed here, every \(0\le b\le48\) with \(a\) unbounded, and every diagonal \(|(a+3)-(b+2)|\le24\). Each statement includes the finite prefix from the [million-exponent box](../../exponent-box.md). The ray certificates apply to the variable exponent from 900,000 on. Outside the finite box this condition holds in all the stated strips and diagonals.

Most leaves are congruences giving an explicit \(D\mid n-k\) with \(2\tau(D)>k+2\) and \(D^2<n-k\). Other leaves write \(n=kw^{d t}\), reserve the fixed divisor \(w^d-1\), and apply the [augmented cyclotomic inequality](results.md). For frozen \(a\), the base is 3 and the varying exponent is \(B=b+2\). For frozen \(b\) the base is 2 and the varying exponent is \(A=a+3\). On a diagonal the base is 6 and the exponent is \(\min(A,B)\). The independent checker proves that the disjoint residue classes have total density one at each fixed parameter. [Ray generator](rays.py) · [Independent ray checker](verify_rays.py) · [Verification log](verify-rays.log)

## Two primitive prime divisors

At any \(h\ge4096\) with \(h\equiv6\bmod12\), there are at least two distinct primes at which 3 has multiplicative order \(h\). The same conclusion holds for base 6 at \(h\ge4096\) with \(h\equiv12\bmod24\), and for base 2 at \(h\ge65536\) with \(h\equiv4\bmod8\).

Take \(m=2,3,6\), \(D=8,12,24\), respectively, and the splitting indices from [the norm factorization](results.md). Put \(N=2h\), \(\rho=m^{-1/2}\), and let \(\chi\) be the primitive real quadratic character of conductor \(D\) describing the action on \(\sqrt m\). For \(\beta=\sqrt m\,\zeta_N\), each of the two absolute norms \(\left|N_{\mathbb Q(\zeta_h)/\mathbb Q}(1\pm\beta)\right|\) is at least
\[
 m^{\varphi(h)/2}\exp\left(-\tfrac12\sqrt D\,\frac{\rho}{(1-\rho)^2}\right). \tag{3}
\]
Indeed, after extracting the magnitude of each conjugate \(\sqrt m\), expand the logarithm of the remaining factor in its absolutely convergent series. The normalized \(n\)-th power trace is, up to conjugation,
\[
 S_n=\frac12\sum_{v\in(\mathbb Z/N)^\times}\chi(v)^n e^{2\pi i n v/N}.
\]
For even \(n\), Möbius inversion gives \(2|S_n|\le\sum_{j\mid n}j\). For odd \(n\), insert \(\sum_{d\mid(v,N)}\mu(d)\). Terms with \((d,D)>1\) vanish. In a remaining term let \(j=N/(dD)\). Summing first modulo \(D\) gives zero unless \(j\mid n\), and otherwise gives a sum of magnitude at most \(j\sqrt D\). This uses the elementary Gauss sum for a primitive character. Its Fourier transform at \(v\) equals \(\overline\chi(v)\tau(\chi)\) and \(|\tau(\chi)|=\sqrt D\) by orthogonality. It follows that \(2|S_n|\le\sqrt D\sum_{j\mid n}j\le\sqrt D\,n^2\). The sum of \(\rho^n |S_n|/n\) proves (3).

The loss in the logarithm is less than \(12,6,3\) respectively. In particular the norm is larger than \(m^{\varphi(h)/2}/2^c\), with \(c=18,9,5\). Both norm factors are coprime, and the unique possible imprimitive prime occurs once and is at most \(h\). Since \(\varphi(h)\ge\sqrt{h/2}\), each norm exceeds \(h\) at the stated cutoffs. The ratio \(m^{\sqrt{h/8}}/h\) is increasing there. This gives a primitive prime in each norm. At every order above 6 the existence of at least one primitive prime for bases 2,3,6 follows directly by removing the imprimitive factor from the usual cyclotomic value, as in the [base-two order calculation](../../divisors/pointwise.md). For bases 3 and 6 the lower bound \((m-1)^{\varphi(h)}/(\varphi(h)+1)>1\) already suffices for every \(h>2\).

## The last six classes at \(a=18\)

Write \(m=5005\cdot2^{21}\). After 434 ordinary leaves and 14 cyclotomic leaves, six classes of \(B\) remain modulo \(4{,}410{,}806{,}400\). All six have
\[
 B-79=16830t,\qquad t\equiv1\pmod{12},\qquad t>16830.
\]
Set \(k=m3^{79}=517145933010297226926574511645313137459771473920\). At this shift \(n-k=k(3^{16830t}-1)\). Direct integer arithmetic gives
\[
 \tau\big(k(3^{16830}-1)\big)\ge54401661882658312861777920000.
\]
The checker splits \(3^{16830}-1\) by its 48 cyclotomic indices, removes all primes through 50,000 and verifies the remaining 34 integers are pairwise coprime. Four nonsquare remainders fail the base-two Fermat congruence, so each has at least four divisors. The others contribute at least two.

For every \(h\mid16830\), take a primitive prime at order \(ht\). These 48 orders exceed 16830. Their primes are distinct and coprime to \(k(3^{16830}-1)\), since the primes of \(k\) have orders at most 12 or divide the base. Exactly 16 of these orders are \(6\bmod12\) and each contributes a second prime by (3). Altogether
\[
 \tau(n-k)\ge1003533533933878041369107322269176267769118720000>k+2.
\]
The replay checks the six congruences and the coverage of every other exponent. [Independent checker](verify_18.py) · [Verification log](verify-18.log)
