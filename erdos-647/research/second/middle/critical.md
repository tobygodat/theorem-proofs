# A near-critical obstruction conditional on any fixed early prime pattern

Let \(\mathcal A\) denote the actual early-prime family with fixed \(J,M\) of [the main note](middle.md). Set \(L=\log X,\ U=\log L,\ s=2.108046\ldots,\ \rho=2^s,\ \alpha=2.988206\ldots,\ b_*=1/(2(s-1))\). For fixed
\[
                b>\alpha+b_*=3.439451051\ldots,\qquad
                K=\lceil L^\alpha/U^b\rceil,
\]
and every fixed \(A>0\), the following unconditional exceptional-set bound holds:
\[
 \#\{n\in\mathcal A:\text{ no }k\in[K,2K]\text{ has }
                  \tau(n-k)\ge4K+2\}
        \ll_{J,M,b,A} (X/L^J)\, U^{-A}.                              \tag{1}
\]
In particular a positive-proportion lower bound for passing this entire band is impossible whenever the actual early family has size \(\gg X/L^J\). The same conclusion holds after additionally imposing all far conditions \(k>L^\alpha/U^{b'}\) for \(b'<b_*\). This applies to arbitrarily many *fixed* early forms as an absolute upper bound, independently of any prime tuple conjecture. At \(J=1,2\) the main note proves a sharper lower localization using Goudout; the elementary argument here handles the sparser \(J\ge3\) case.

### Selecting labels with certified small-prime divisors

Let \(y=\exp(U/(\log U)^2)\), \(P=\prod_{p\le y}p\), and \(j_0=\lfloor\rho\log U\rfloor\). For every residue \(a\bmod P\), there are
\[
                       \ge K U^{-\alpha-o(1)}                       \tag{2}
\]
labels \(k\in[K,2K]\) for which at least \(j_0\) distinct primes \(p\le y\) divide \(a-k\). All estimates in (2) are uniform in \(a\).

To prove (2), draw one independent uniform residue at each \(p\le y\). The number \(W\) of matches to one prescribed residue per prime has mean \(\mu_0=\log U+o(\log U)\). Its generating function satisfies \(\log\mathbb E\lambda^W=(\lambda-1)\mu_0+O_\lambda(1)\) for fixed \(\lambda>1\). Under exponential tilting by \(\lambda^W\) its mean is \(\lambda\mu_0+O_\lambda(1)\) and its variance is \(O_\lambda(\mu_0)\). Taking first \(\lambda=\rho+\epsilon\) and then \(\epsilon\downarrow0\) gives \(\Pr(W\ge j_0)\ge U^{-Q(\rho)-o(1)}=U^{-\alpha-o(1)}\), where \(Q(t)=t\log t-t+1\).

To compare with the actual labels in the interval of length \(K+O(1)\), truncate the Boolean multilinear expansion of the event at degree \(T_0=\lceil C\log U\rceil\). For a bit vector with \(w>T_0\) ones the error is bounded by \((1+3^{T_0})\binom w{T_0}\). Each compatible monomial fixes one class for \(k\) modulo a product of distinct primes; its frequency uniformly differs from its model expectation by \(O(1/K)\). The two expectation errors together are bounded by
\[
   2(1+3^{T_0})\mu_0^{T_0}/T_0!+O((10y)^{T_0+1}/K).
\]
The first term is \(O(U^{-\alpha-2})\) for large fixed \(C\), and \(T_0\log y=o(\log K)\). This proves (2). Each chosen label has these divisors for *every* endpoint \(n\equiv a\bmod P\). This use of the small-prime residues allows the tested labels to vary with the endpoint progression.

### Sifting the genuine early primes while testing the band

Choose \(\eta>0\) small enough that \((s-1)b>(1+\eta)(\rho-1)+1/2\), and put \(z=\exp(L/U^{1+\eta})\). For primes \(2J<p\le z\) not dividing \(M\), every actual early endpoint avoids the \(J\) residues \(1,\ldots,J\). The prime cofactors exceed \(X^{c}\) for any fixed \(c<1\) eventually, so none equals a prime below \(z\). Retain only the allowed \(a\bmod P\) at the primes \(\le y\); their fraction is \(\asymp_{J,M}(\log y)^{-J}\).

Fix an allowed \(a\). In the residue model at the primes \(y<p\le z\), let \(B\) be the event that all \(J\) early residues are avoided. For large \(X\) all these primes exceed \(2J\) and are coprime to \(M\). We have
\[
              \Pr(B)\asymp_J(\log y/\log z)^J.
\]
Conditionally on \(B\) the primes still choose their residues independently, uniformly among the \(p-J\) allowed classes. For the primes \(2K<p\le z\), each selected label in \([K,2K]\) is distinct from the early labels and from all other selected labels modulo \(p\). For an individual such label its medium-prime count has success probabilities \(1/(p-J)\) and mean
\[
          \mu=U-(2+\eta)\log U+O(1).
\]
Set \(\ell=\lceil\log_2(4K+2)\rceil-j_0=\rho U-(b/\log2+\rho)\log U+O(1)\). The conditional probability \(q\) of at least \(\ell\) medium primes, common to all selected labels, satisfies
\[
             q\asymp L^{-\alpha}
                    U^{sb+\rho\log\rho-(2+\eta)(\rho-1)-1/2}.       \tag{3}
\]
Indeed the conditional probability of exactly \(\ell\) is asymptotic to \(e^{-\mu}\mu^\ell/\ell!\). In the elementary symmetric polynomial in the odds \(1/(p-J-1)\), drawing \(\ell\) factors independently with relative weights equal to the odds produces a repeated index with probability \(O(\ell^2/(\mu^2 K))=o(1)\). Also the sum of the odds is \(\mu+O(1/K)\), and the no-hit product is \(e^{-\mu+O(1/K)}\). The ratios of successive point masses after \(\ell\) are bounded above by \((\mu+O(1/K))/(\ell+1)<c<1\). Stirling and Taylor expansion of \(x\log(x/y)-x+y\) give (3).

By (2) and (3) the eligible labels have total expected hit count at least
\[
    U^{(s-1)b-(1+\eta)(\rho-1)-1/2-o(1)}.
\]
Here \(\rho\log\rho-\alpha=\rho-1\). This grows faster than \(\log U\). For any fixed \(C_1>0\) select \(m=\lceil C_1\log U/q\rceil\) eligible labels. Write \(V\) for the number that reach the medium-prime threshold and \(\lambda=mq\). Each hit supplies at least \(\ell+j_0\) distinct actual prime divisors on this progression and gives the required large divisor count.

### Transfer of the simultaneous test to integers

Conditionally on \(B\), the mutually exclusive label indicators at each medium prime are negatively associated, and independent unions across primes preserve this property. Consequently \(\Pr(V=0\mid B)\le e^{-\lambda}\) and \(\mathbb E[\binom Vr\mid B]\le\lambda^r/r!\). The event \(B\) itself must be retained when comparing with integers since it costs roughly a fixed power of \(\log X\).

Choose an even integer \(R\) minimal with \(R\ge10\lambda\), and \(T=\lceil C_2(R+J)U\rceil\) with \(C_2\) a sufficiently large constant depending on \(\alpha\). For each set of \(r\le R\) tested labels, compare the indicator of the intersection of their hit events **and \(B\)**. It is a Boolean function of at most \((J+r)z\) bits, the early-residue tests above \(y\) and the tested label residues above \(2K\). At each prime the bits name distinct residues. In the unconditioned model the total number \(S\) of occupied bits is a sum of independent Bernoulli variables with mean at most \(2(J+r)U\). Truncation of the multilinear expansion at degree \(T\), using \(\binom ST\) to bound the error as above, gives for the absolute difference of model and actual probabilities on the progression \(n\equiv a\bmod P\) the bound
\[
  2(1+3^T)[2(J+R)U]^T/T!
   +O\big((10(J+R)z)^{T+1}/(X/P)\big).
\]
The CRT rounding error now uses that the tested primes are coprime to \(P\). Incompatible monomials vanish. Since \(\log P\ll y=o(L)\) and \(T\log z=O(L\log U/U^\eta)=o(L)\), the second term is \(X^{-1+o(1)}\). There are at most \((2K+1)^{R+1}\) intersections. Choosing \(C_2\) large makes the total comparison error \(O(e^{-c(R+J)U}+X^{-1+o(1)})\), with \(c\) as large as needed. This accounts also for the order-zero term \(B\).

The upper even-order Bonferroni bound for \({\bf1}_B{\bf1}_{V=0}\) in the progression can therefore be replaced by the corresponding model sum. The adjacent odd-order sum bounds its excess over the model void probability by \(\Pr(B)\lambda^{R+1}/(R+1)!\). Thus the relative size within each allowed progression is at most
\[
  \Pr(B)\{e^{-\lambda}+(e/10)^{R+1}\}
      +O(e^{-c(R+J)U}+X^{-1+o(1)}).
\]
Finally sum over the allowed \(a\); the uniform size of each progression is \(X/P+O(1)\). The combination of their proportion with \(\Pr(B)\) is \(\asymp(\log z)^{-J}=L^{-J}U^{(1+\eta)J}\). Taking \(C_1\) larger than \(A+(1+\eta)J+2\) absorbs this extra factor. Since \(R\to\infty\), the comparison error also meets (1). This proves the claim without a lower bound for any prime tuple.

The short-interval source and the upper cutoff for the same families appear in [the main note](middle.md). The polynomial comparison above adapts the elementary CRT proof in [the earlier typical-excess note](../../density/typical-excess.tex).
