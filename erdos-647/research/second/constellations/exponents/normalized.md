# Transferring the divisor budget to 900 exponent gcds

Let \(n=5005\,2^A3^B\) be a putative genuine endpoint, with \(A=a+3,B=b+2\). For every \(0\le r,s\le29\), put
\[
 k=5005\,2^r3^s,\quad e=\gcd(A-r,B-s),\quad u=(A-r)/e,\quad v=(B-s)/e,
 \quad m=2^{u\bmod2}3^{v\bmod2}.
\]
The [fixed-exponent exclusions](fixed-rays.md) ensure both differences are positive. Then, without any upper or lower cutoff on \(e\),
\[
 2^{\tau(e)+s_m(e)}\,16(r+1)(s+1)\le 5005\,2^r3^s+2. \tag{4}
\]
Here \(s_2(e),s_3(e),s_6(e)\) count divisors of \(e\) congruent respectively to \(4\bmod8,6\bmod12,12\bmod24\). The normalization \(\gcd(u,v)=1\) ensures \(m\ne1\). In particular \(\tau(\gcd(A,B))+s_m(\gcd(A,B))\le8\). Its prime factorization must be one of \(1,p^j\ (1\le j\le7),pq,p^2q,p^3q,pqr\), with distinct displayed primes. The splitting term can reduce this list for a specific normalized base.

In addition,
\[
 2^{A/\gcd(A,B)}3^{B/\gcd(A,B)}>400960576.
\]
Of the 156 primitive directions \((u,v)\) with \(u,v\ge1\) and \(2^u3^v\le400960576\), 155 miss all 1,852 surviving original cells. The remaining direction is \((8,1)\), and the only possible cell forces \(B\equiv43387\pmod{55440}\). Here \(n=5005\cdot768^B\equiv24\pmod{197}\), while \(24\mid n\). Thus \(24\cdot197\mid n-24\) and \(\tau(n-24)\ge32>26\) above the finite box.

## Uniformity at small normalized bases

Write \(w=2^u3^v=my^2\). For each \(h\mid e\), retain the primitive part of \(\Phi_h(w)\), splitting it into two parts at the indicated indices. The [norm argument](results.md) proves that all retained parts are pairwise coprime. At \(h=1,2\) take \(w-1,w+1\), respectively. At higher indices discard the possible single imprimitive prime. Since \(6\mid w\), all retained parts are coprime to 6. For an unsplit \(h>2\) the primitive part is larger than \((w-1)^2/3>1\). For a split index and \(w\ge12\) it is at least \((\sqrt w-1)^2/3>1\) in each part. When \(w=6\), the split indices are \(12\bmod24\); at \(h=12\) the two parts are 13 and 97. All other split indices have \(\varphi(h)\ge6\), and \((\sqrt6-1)^6/7>1\).

A retained part that does not divide 5005 doubles the divisor count when multiplied into \(k\) and the previously retained parts. This follows from the disjoint-divisor lemma and coprimality. A retained part dividing 5005 and containing two distinct primes also at least doubles the count, since its factor is at least \((3/2)^2\). Therefore the only exceptional primitive parts are the singletons \(5,7,11,13\). At \(h>2\), their orders force \(h\mid4,6,10,12\); including the first two indices gives precisely the list \(1,2,3,4,5,6,10,12\) to check.

For \(w>16000\), the smallest relevant lower bound \((\sqrt w-1)^2/3\) exceeds 5005, and \(w-1>5005\). For the remaining primitive directions the finite check gives the following complete exceptions.

| \(w\) | \((u,v)\) | pairs \((h,\text{primitive part})\) |
|---:|---|---|
| 6 | \((1,1)\) | \((1,5),(2,7),(12,13)\) |
| 12 | \((2,1)\) | \((1,11),(2,13),(6,7)\) |
| 18 | \((1,2)\) | \((4,13)\) |

The four split polynomials needed in the small check have one factor with the respective coefficient lists \((1,-2,2),(1,-2,2,-4,4),(1,-3,3),(1,-6,18,-36,36)\) at \((m,h)=(2,4),(2,12),(3,6),(6,12)\), in ascending degree in \(y\). Replacing \(y\) by \(-y\) gives the other. Direct multiplication verifies the identities and the checker removes the imprimitive factor. Hence for arbitrary \(r<A,s<B\), even outside the stated square of offsets, the right divisor lower bound is \(2^{\tau(e)+s_m(e)}\tau(k)\) multiplied by \((3/4)^t\), where \(t\) counts just the displayed exceptional parts whose indices divide \(e\).

To remove even this loss for \(0\le r,s\le29\), any exceptional direction would give the exact affine identity \(uB-vA=us-vr\). Intersect the 1,852 surviving congruence classes with those integer offsets. Three lines remain, with \((u,v,us-vr)=(1,2,-5),(2,1,8),(2,1,35)\). On a line, choose the unique nonnegative \((r_0,s_0)\) from which \((u,v)\) cannot be subtracted. Every endpoint there has the form \(5005\,2^{r_0}3^{s_0}(2^u3^v)^E\). Congruence and cyclotomic certificates for all three lines exclude every exponent beyond the original box. Their 424 leaves are independently checked for both arithmetic and full coverage. [Independent verifier](verify_normalized.py) · [Verification log](verify-normalized.log) · [Three line covers](normalized-29.leaves)
