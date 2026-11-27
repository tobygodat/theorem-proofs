# Positive sieve bounds for genuine middle shifts

Write \(L=\log X\), \(U=\log L\), \(s=2.1080461243\ldots\) for the minimizer of \((2^s-1)/(s-1)\), and \(\alpha=2.9882062978\ldots\) for that minimum. Define
\[
 b_*=\frac{1}{2(s-1)}=0.45124\ldots,\qquad H_b=L^\alpha/U^b .
\]
All asymptotic statements below have sufficiently large \(X\); the constants may depend on the fixed number of forms, the fixed progression, and \(b\).

The strongest constructive bound in this folder gives at least \(X\exp(-L^{0.44})\) genuine endpoints with \(n-1\) prime, **all** \(\lfloor L^{1/5}\rfloor\) consecutive shifts starting at \(\lceil L\rceil\) passing, and **all** \(k>L^\alpha/U^b\) passing for any fixed \(b<b_*\). This reaches a prescribed middle block longer than the usual scale \(L^{0.0860713\ldots+o(1)}\) there. [Rare-block construction](rare.md) · [Tail estimate on the same endpoints](rare-tail.md)

## An unconditional block, an actual early prime, and every far shift

Fix \(r\ge1\), \(0<\gamma<\alpha\), and \(b<b_*\). There is a fixed multiple \(M\) of 360360 such that, writing \(K=M\lfloor L^\gamma/M\rfloor\), at least
\[
             c_{M,r,\gamma,b}\,X/(\log X)^{r+1}
\]
distinct \(n\in(X,2X]\) simultaneously satisfy

1. \(M\mid n\) and \(n-1\) is prime.
2. \(\tau(n-k)\le k+2\) at **every** \(k=K+1,\ldots,K+r\).
3. \(\tau(n-k)\le k+2\) at **every** \(H_b<k<n\).

The block may lie even at \(\gamma<\log 2\), below the normal order exponent for the divisor count at a single unconditioned shift. For each fixed \(r\) the lower bound is quantitative in \(X\). A diagonal choice gives some unbounded \(r=r(X)\) with genuine simultaneous block and tail survival, without a specified rate for \(r(X)\). A fixed \(M\) is asserted only at fixed \(r\).

### Lower sieve on the primes

Take \(M=360360((r+2)!)^2\). For \(1\le i\le r\), choose the auxiliary form \(G_i=(n-K-i)/i\). On the progression \(M\mid n\) it is integral, and it is \(-1\bmod p\) at all \(p\mid M\). Put \(\mathcal H=\{1,K+1,\ldots,K+r\}\) and \(\nu(p)=\#(\mathcal H\bmod p)\). Sieve the actual primes \(n-1\), \(n\equiv0\bmod M\), by requiring every \(G_i\) to have no prime factor \(p\le z=X^\delta\). Here \(\delta>0\) will be fixed and sufficiently small in terms of \(r\). Write \(\mathcal B\) for the resulting set of endpoints. For \(p\nmid M\), the fraction of forbidden invertible residues of \(n-1\bmod p\) is
\[
        g(p)=\frac{\nu(p)-1}{p-1}.
\]
Put \(g(p)=0\) for \(p\mid M\). This accounts for coincidences between an early-prime root and a middle root and between two middle roots. All \(p\le r+2\) divide \(M\), so \(g(p)<1\). Let \(V(z)=\prod_{p\le z}(1-g(p))\).

For squarefree \(d\) supported on the sieving primes \(p\nmid M\), the simultaneous forbidden conditions give exactly \(\prod_{p\mid d}(\nu(p)-1)\) invertible classes for \(n-1\bmod Md\), with the imposed residue modulo \(M\). Their expected count is \(P_X g(d)\), where \(P_X=(\operatorname{Li}(2X-1)-\operatorname{Li}(X-1))/\varphi(M)\). If \(E_d\) is the largest absolute prime counting error for one invertible class modulo \(Md\) on the same interval, the total remainder is at most \(r^{\omega(d)}E_d\).

At level \(D=X^{1/3}\), Bombieri–Vinogradov gives \(\sum_{d\le D,(d,M)=1}E_d\ll_{A,M}X/L^A\) for each fixed \(A\). The elementary bound \(E_d\ll_M X/d\) and \(\sum_{d\le D}r^{2\omega(d)}/d\ll_r (1+\log D)^{r^2}\) show by Cauchy–Schwarz that the same arbitrary log-power saving holds after multiplying the errors by \(r^{\omega(d)}\). Uniformly in \(K\), \(g(p)\le r/(p-1)\) away from \(M\). Mertens' theorem gives the upper sieve dimension bound \(\prod_{w\le p<z}(1-g(p))^{-1}\ll_{M,r}(\log z/\log w)^r\). The lower fundamental lemma with \(\log D/\log z=1/(3\delta)\) sufficiently large now gives
\[
              |\mathcal B|\gg_{M,r} (X/L)V(z),
              \qquad V(z)\gg_{M,r} L^{-r}.
\]
The uniformity here is over the translating \(K\) with fixed \(M,r\). [Fundamental lemma, Lemma 17 and Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) · [Bombieri–Vinogradov, Theorem 18.9](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=200)

Every prime factor of \(G_i\) exceeds \(X^\delta\) and \(G_i\le2X\). Thus \(\Omega(G_i)\le\lceil1/\delta\rceil\) for large \(X\), and
\(\tau(n-K-i)\le\tau(i)2^{\lceil1/\delta\rceil}\le K+i+2\). This proves the complete block on the actual sifted set. The same construction works at a fixed large multiple \(K\) of \(M\) as soon as \(K+3\ge\max_{i\le r}\tau(i)2^{\lceil1/\delta\rceil}\).

### A uniform sharp tail on this thinner set

For \(H_b<k\le X/2\) put \(m=n-k\) and drop \(M\mid n\) when taking an upper bound. For \(p\le z,\ p\nmid M\) every \(n\in\mathcal B\) avoids all \(\nu(p)\) roots in \(\mathcal H\bmod p\). Translate by \(-k\). Put the resulting nonzero roots into the sieve for \(m\), and, if a zero root occurs, require \(p\nmid m\) in the multiplicative weight. There is exactly one zero residue to remove at such a prime, even if several labels coincide there. Let \(P_0\) be the product of these zero-root primes, \(D_0=\sum_{p\mid P_0}1/p\), and \(A=\sum_{p\le z,p\nmid M}\nu(p)/p\). The sum of the *nonzero* forbidden multiplicities divided by \(p\) is exactly \(A-D_0\). Quadratic prime errors are summable, and for \(p\nmid M\)
\[
    1-g(p)=\frac{1-\nu(p)/p}{1-1/p}.
\]
Hence \(e^{-A}\asymp_{M,r,\delta}V(z)/L\). This is the same local factor that appears in the lower bound for \(\mathcal B\).

Let \(\rho=2^s\), \(R(m)=\tau(m)/2^{\omega(m)}\ge1\), choose fixed \(v>s\), and set
\[
      f(m)=\rho^{\omega(m)}R(m)^v{\bf1}_{(m,P_0)=1}.
\]
The growth constants in Fan's and Pollack's multiplicative-function hypotheses are uniform in \(P_0\), since \(f(m)\le \tau(m)^{s+v}=m^{o(1)}\) and \(\tau(m)\le 2^{\Omega(m)}\). For \(x=2X\), \(M_f=\sum_{p\le x} f(p)/p=\rho(U-D_0+O(1))\). In the present range \(k>\max\mathcal H\), so \(P_0\) divides the product of the nonzero integers \(k-h\) for \(h\in\mathcal H\). That product is at most \((2X)^{r+1}\); splitting its prime divisors at \(L^2\) gives \(D_0=O_r(\log U)\). In particular \(M_f\asymp_{s,r}U\).

For every integer \(j\ge1\),
\[
 \sum_{\substack{m\le2X\ {\rm in\ the\ nonzero\ sieve}\\ \omega(m)=j}}f(m)
  \ll_{M,r,s,v,\delta}
  \frac{X}{L}\frac{\exp(M_f-A+D_0)}{\sqrt U}
  \ll \frac{X}{L}V(z)\frac{L^{\rho-1}}{\sqrt U}.
 \tag{1}
\]
For \(j\le2M_f\), apply Fan's Theorem 1.1 with \(E\) the set of all primes, \(g=\omega\), and \(\beta=2\). The Poisson point bound \(\sup_{\ell\ge0}t^\ell/\ell!\ll e^t/\sqrt{t}\) for \(t\ge1\) yields the first estimate. For \(j>2M_f\), apply Pollack's Theorem 1.1 to \(f(m)2^{\omega(m)}\) and divide by \(2^j\). Relative to \((X/L)\exp(M_f-A+D_0)\) this costs at most \(\exp((1-2\log 2)M_f)\ll U^{-1/2}\). Finally \(\exp(M_f+D_0)\ll L^\rho e^{-(\rho-1)D_0}\). Thus a collision with the tested shift never creates a divergent loss. [Fan, Theorem 1.1](https://arxiv.org/pdf/2508.06005#page=3) · [Pollack, Theorem 1.1 and Remark (ii)](https://www.pollack-math.net/brunmultiplicative4.pdf#page=2)

Put \(h=\log(k)/\log 2\), \(\eta=(\log 2)\min(s,v-s)>0\). On integers coprime with \(P_0\),
\[
 {\bf1}_{\tau(m)>k}
 \le k^{-s} f(m)\exp\{-\eta|\omega(m)-h|\}.
\]
For \(\omega(m)\le h\) this follows from \(R(m)>2^{h-\omega(m)}\) at a failure; for \(\omega(m)>h\) use \(R(m)\ge1\). Sum (1) with this exponentially decaying factor in \(j\). The resulting count for one shift is \(\ll(X/L)V(z)L^{\rho-1}k^{-s}/\sqrt U\). There are no failures for \(k>X/2\) when \(X\) is large, by \(\tau(m)\le2\sqrt m\). Summing the bounds for \(k>H_b\) and using \(\rho-1=\alpha(s-1)\) shows
\[
 \frac{\#\{n\in\mathcal B:\ \text{some }k>H_b\text{ fails}\}}{(X/L)V(z)}
       \ll U^{b(s-1)-1/2}=o(1).
\]
This proves the three simultaneous claims without an independence assumption. At \(b=b_*\), increasing the cutoff to \(C H_{b_*}\) gives a positive surviving proportion for sufficiently large fixed \(C\).

## If several genuine early primes are prescribed

For the fixed \(J,M\) and actual set \(\mathcal A\) in the parent tail note, use \(\mathcal H=\{1,\ldots,J\}\), \(z=X^{1/3}\), and omit \(p\mid M\) and \(p\le J\). Genuine primality of the cofactors forces all these root exclusions. The preceding upper-bound proof applies verbatim with \(A=J\sum_{p\le z}1/p+O_{J,M}(1)\), and gives
\[
 \#\{n\in\mathcal A:\text{some }k>H_b\text{ fails}\}
       \ll_{J,M,b} (X/L^J)\, U^{b(s-1)-1/2}. \tag{2}
\]
Consequently any proved lower bound of order \(X/L^J\) for that actual early family would yield the same order passing both early and late, now beyond the refined cutoff. For \(J=1\) such a lower bound is unconditional. For \(J\ge2\) the argument does not supply the early prime tuples. Moreover the fixed-block theorem above leaves untested shifts between its block and the far tail, and between its block and the early prime.

## A sharp exponent for the length of a passing interval in the middle

Fix \(\log 2<\gamma<\alpha\), let \(K=\lceil L^\gamma\rceil\), and define
\[
 t=\frac{\gamma}{\log 2},\qquad d=t\log t-t+1.
\]
Then \(0<d<\gamma\). Let \(\mathcal F\) consist of endpoints in \((X,2X]\) with \(360360\mid n\), \(n-1\) prime and every \(k>H_b\) passing. For an endpoint define \(N_\gamma\) to be its number of genuine failures in \([K,2K]\), and \(G_\gamma\) to be the longest interval of consecutive passing shifts in that band. The following assertions hold unconditionally.

* Let \(S_X\subset[K,2K]\) be any prescribed set of \(o(L^d\sqrt U)\) distinct integers. A proportion \(1-o(1)\) of \(\mathcal F\) passes **every** member of \(S_X\), including the choice of a complete interval. In particular, \(\gg X/L\) integers satisfy the genuine early, middle-block and far conditions simultaneously.
* Relative to \(\mathcal F\), the following two ratios converge in probability to their displayed constants:
  \[
    \frac{\log(1+N_\gamma)}{\log L}\longrightarrow\gamma-d,\qquad
    \frac{\log(1+G_\gamma)}{\log L}\longrightarrow d.
  \]
  At \(\gamma=2\), a prescribed interval of length \(\lfloor L^{1.17214}\rfloor\) passes for a proportion tending to one, while a typical endpoint has \(L^{0.827857\ldots+o(1)}\) actual failures somewhere in the full band \([L^2,2L^2]\).

These assertions also apply to the fixed-block family \(\mathcal B\) intersected with the far condition and to the fixed-\(J\) early-prime family intersected with the far condition when \(|\mathcal A|\gg X/L^J\). In the first case the fixed number of already-forced block shifts may simply be omitted from the one-shift sums. A special case of the main unconditional family uses any fixed admissible progression for the single prime.

### Proof of the passing interval lower bound and the failure count upper bound

The proof of (1) and the inequality following it work with every fixed \(s'>0\), \(v>s'\), and \(k\in[K,2K]\) distinct from the sieve labels. The bound on the zero-root primes only uses that \(\prod_{h\in\mathcal H}|k-h|\) is nonzero and at most \((2X)^{|\mathcal H|}\). In \(\mathcal F\) the only sieve label is 1 and one can take \(z=X^{1/3}\). The initial normalization \(B_X\) is \(X/L\) for a single prime, \((X/L)V(z)\) for \(\mathcal B\), and \(X/L^J\) for \(\mathcal A\). The corresponding family after imposing the far condition has size \(\gg B_X\), by the previous results under the stated hypotheses. Choose \(s'=\log(t)/\log 2\) so \(2^{s'}=t\). Since \(s'\gamma=t\log t\), (1) and the geometric sum give
\[
  \#\{n:\ n\text{ belongs to the initial family and }k\text{ fails}\}
       \ll B_X L^{2^{s'}-1-s'\gamma}/\sqrt U
       = B_X L^{-d}/\sqrt U.                         \tag{3}
\]
Summing (3) over \(S_X\) proves its simultaneous survival bound. Summing it over the entire band proves
\(\sum_{n\in\mathcal F}N_\gamma(n)\ll |\mathcal F|L^{\gamma-d}/\sqrt U\). Markov's inequality gives the upper bound in probability on \(N_\gamma\). Taking \(S_X\) to be one prescribed interval of length \(\lfloor L^d\rfloor\) gives the lower bound on \(G_\gamma\) in probability.

### Why longer middle intervals generally fail even on the early and far family

For any fixed \(0<\varepsilon<\gamma-d\) there is \(c>0\) such that, apart from at most \(X\exp(-L^c)\) endpoints in \((X,2X]\), **every** subinterval of \([K,2K]\) of length \(\lceil L^{d+\varepsilon}\rceil\) contains a genuine failure. This absolute estimate is enough on each of the preceding families since each has size at least \(X\) divided by a fixed power of \(L\).

Here are the parameters for applying the elementary CRT comparison from [the typical-excess derivation, Theorem 2](../../density/typical-excess.tex). Take \(t'>t\), \(0<\theta<1\) sufficiently close to \(t,1\) respectively that
\[
 I_\theta(t')=t'\log(t'/\theta)-t'+\theta<d+\varepsilon/3.
\]
Use primes \(2K<p\le z'=\exp(L^\theta)\) and threshold \(\ell=\lceil t'U\rceil\). For each label \(k\) the threshold event is that at least \(\ell\) distinct primes in this set divide \(n-k\). This implies \(\tau(n-k)\ge2^\ell>2K+2\). In the independent residue model the event has the same probability \(q=L^{-I_\theta(t')+o(1)}\) at each label, by exponential tilting of the independent contributions of the primes to one column. Replacing \(H\) by \(2K\) in the lower prime cutoff changes its mean by \(o(U)\). Fix \(0<a<\min\{\varepsilon/3,1-\theta\}\). For each tested interval choose \(m=\lceil 2L^a/q\rceil\) of its labels. There are enough since \(m\le L^{d+\varepsilon}\) eventually.

For completeness, the model void probability on these labels is \(\le e^{-mq}\) by negative association of the mutually exclusive labels at each prime, and the order-\(j\) factorial moment of their hit count is at most \((mq)^j/j!\). Choose even \(R\ge10mq\) minimal and let \(T=\lceil100(2+\gamma)R\log L\rceil\). Truncating the Boolean multilinear expansion of each \(j\)-fold intersection, \(j\le R\), at degree \(T\) changes its comparison with the actual interval average by at most
\[
   2(1+3^T)(R\mu)^T/T!+(10Rz')^{T+1}/X,\qquad
   \mu=\sum_{2K<p\le z'}1/p\le2U.
\]
Indeed a compatible monomial picks one residue at each of its primes and differs from its model expectation by at most \(1/X\) by CRT. The truncation error on a vector with \(u>T\) occupied entries is at most \((1+3^T)\binom uT\). The labels in a tested interval are distinct modulo each sieving prime because \(p>2K\). These are the only restrictions on the labels in the comparison. There are at most \((2K+1)^{R+1}\) intersections to compare, and \(a+\theta<1\), so the total error is \(O(e^{-T/2}+X^{-1+o(1)})\). The upper even Bonferroni sum and its adjacent odd bound in the model leave an additional error \((e/10)^{R+1}\). The actual void probability for any such interval is therefore \(\le e^{-L^a}\) for large \(X\). A union bound over the at most \(2K=O(L^\gamma)\) starting labels proves the asserted exceptional bound with any \(0<c<a\).

Thus \(G_\gamma\le L^{d+\varepsilon}+O(1)\) outside the stated exceptional set. Disjoint intervals of this length in the band yield at least \(\gg L^{\gamma-d-\varepsilon}\) distinct failures. This proves the remaining two bounds in probability. The same argument for a single specified interval of length \(L^{d+\varepsilon}\) also shows that its simultaneous survival, even without conditioning on any other shift, has at most \(X\exp(-L^c)\) endpoints. It leaves room for isolated witnesses and gives the scale at which direct elimination of individual bad shifts ceases to certify a positive proportion.

### Consequences for a weighted lower sieve or a repair procedure

For these actual early-and-far endpoints the mean number of failures in the band is \(L^{\gamma-d+o(1)}\). The lower bound follows from the disjoint intervals above and the fact that the exceptional proportion is \(o(1)\). In particular a union bound over valid estimates for the one-shift probabilities on this family cannot produce a positive lower bound on full-band survival.

Let \(I\) be any specific interval of length \(\lceil L^{d+\varepsilon}\rceil\) in the band, and \(A_I\) its simultaneous passing event. The preceding proof shows \(|A_I|\le X\exp(-L^c)\). If a new nonnegative weight \(w\) on \(\mathcal F\) puts a fixed positive fraction \(\eta\) of its mass on \(A_I\), Cauchy–Schwarz gives the necessary inequality
\[
   \frac{\mathbb E_{\mathcal F}w^2}{(\mathbb E_{\mathcal F}w)^2}
       \ge \eta^2\,\frac{|\mathcal F|}{|\mathcal F\cap A_I|}
       \gg\eta^2\,\frac{\exp(L^c)}{L}.
\]
The fixed-block and conditional \(J\)-prime versions replace the denominator \(L\) by a fixed power of \(L\). This rules out positive-proportion repairs by any weights whose relative second moments are bounded by a fixed power of \(\log X\).

There is also a uniform obstruction to moving the endpoint. If a set of \(D\) allowed integer displacements is fixed before seeing \(n\), even a choice among those displacements depending arbitrarily on \(n\) repairs at most \(DX\exp(-L^c)\) inputs in \((X,2X]\). For each displacement \(h\), apply the same CRT bound in \((X+h,2X+h]\) with the same \(I,L,K\), then sum over \(h\). Take, for instance, \(|h|\le X/2\) to keep all shifted arguments positive. Requiring the repaired endpoint to recover the early primes can only decrease that bound. Thus a set of \(\exp(o(L^c))\) possible additive changes repairs a vanishing fraction of the early-and-far family. Neither restriction excludes a rare individual success.

Lau's Theorem 1.3 gives \(\Omega(n-k)\le C\log k\) for every \(1<k<n\) at infinitely many actual endpoints. Its parameter \(C\) is not small enough in the stated theorem to deduce the divisor budgets from \(\tau(m)\le2^{\Omega(m)}\). In the proof of Proposition 5.2 the untreated primes \(p>T_k=X^{1/(10A\log k)}\) alone are bounded by \(\log(2X)/\log T_k\sim10A\log k\). Merely substituting the target coefficient \(1/\log2\) into that proof is therefore unjustified. The second-moment obstruction above applies whenever one proposes a new weight with the indicated moment bound. It does not assert that Lau's weight has this bound. [Lau, Theorem 1.3 and the proof of Proposition 5.1](https://arxiv.org/html/2604.15042v3#S5)

One quantitative test for a particular product-sieve proposal is also available. Suppose its separate roughness levels \(X^{a_k}\), for \(H\le k<2H\), use a product budget \(\sum a_k\le\theta\) with fixed \(\theta\), \(H\to\infty\) and \(H\le \log X\). At least half the shifts have \(a_k\le2\theta/H\). Even in a model in which the surviving large-prime count is Poisson with mean \(\sum_{X^{a_k}<p\le X}1/p\), those shifts have mean at least \(\log H-O_\theta(1)\) by Mertens. Put \(q=1/\log2\). By Poisson monotonicity and Stirling at \(\lceil\log_2(2H+2)\rceil\), their expected count of failures is at least
\[
          H^{1-Q(q)-o(1)}=H^{0.91392866\ldots-o(1)} .
\]
This prediction already ignores every small-prime contribution to \(\tau\). It rules out a first-moment union bound in this particular product-budget model. It does not rule out conditioning the weights on which shifts have already accumulated prime factors. Khan's Poisson spacing theorem concerns a window around the normal order \(\omega=\log\log X\); the large-deviation parameters \(t>1\) here fall outside that theorem. [Khan's spacing theorem](https://arxiv.org/abs/0803.1868)

## The tail scale is sharp on the actual one-prime family

Define \(T_X=L^\alpha/U^{b_*}\), \(R(n)=\max(\{k<n:\tau(n-k)>k+2\}\cup\{0\})\), and \(E(n)=\max_{1\le k<n}(\tau(n-k)-k)\). Use positive shifts in the definition of \(R\). For every function \(\Psi(X)\to\infty\), apart from \(o(X/L)\) of the integers \(n\in(X,2X]\) with \(360360\mid n\) and \(n-1\) prime, **both** \(R(n)\) and \(E(n)\) belong to
\[
                         [T_X/\Psi(X),\,T_X\Psi(X)] .                 \tag{4}
\]
The same statement holds outside \(o(X/L^2)\) members of the actual two-prime family \(\mathcal A\). The error count for two primes is unconditional. Interpreting it as a vanishing *proportion* requires the unresolved lower bound \(|\mathcal A|\gg X/L^2\). In the one-prime case the prime number theorem gives that lower bound with \(J=1\). Formula (4) continues to hold in relative probability if the far condition \(k>H_b,\ b<b_*\), is imposed on either sufficiently numerous family.

For the upper bound on \(E(n)\), the proof of (1) with threshold \(k+Y\) in place of \(k\) bounds the number of \(n\in\mathcal A\) failing \(\tau(n-k)\le k+Y\) by \(\ll (X/L^J)L^{2^s-1}(k+Y)^{-s}/\sqrt U\), uniformly in \(k\notin\{1,\ldots,J\}\) up to \(X/2\). At the prescribed \(J\) shifts, \(\tau(n-j)\le2\tau(j)\). Summing over \(k\) with \(Y=T_X\Psi\) gives \(\ll (X/L^J)\Psi^{1-s}\) by the identities defining \(\alpha,b_*\). The same calculation with \(k\) for the threshold and \(k>Y\) yields the upper bound for \(R(n)\).

### Moving the endpoints in the short-interval theorem

Replacing \(\Psi\) by \(\min(\Psi,U)\) only strengthens (4). Put \(H=\lceil T_X/\Psi\rceil\), \(h=\lfloor H/4\rfloor\), and \(\ell=\lceil\log_2(4H+2)\rceil\). Write \(\rho=2^s=\alpha/\log2\) and \(Q(v)=v\log v-v+1\), so \(Q(\rho)=\alpha\). The global density \(\delta_\ell(X)\) of integers with exactly \(\ell\) distinct prime factors satisfies
\[
 \delta_\ell(X)\asymp U^{-1/2}\exp\{-UQ((\ell-1)/U)\}
   \asymp L^{-\alpha}U^{-1/2}(U^{b_*}\Psi)^s .
\]
Indeed \(\ell=\rho U-(b_*\log U+\log\Psi)/\log2+O(1)\), \(Q'(\rho)=\log\rho\), and the quadratic Taylor error is \(O((\log U)^2/U)\). Therefore \(h\delta_\ell(X)\asymp\Psi^{s-1}\to\infty\) and \(\ell/U\to\rho>0\). Goudout's Theorem 1 gives at most \(o(X)\) integer \(u\) near \([X,2X]\) for which \((u-7h,u-6h]\) contains no such integer. For integer \(h\), the corresponding real-interval count is constant on unit half-open intervals, and \(O(h)\) endpoints handle dyadic boundary shifts. [Goudout, Theorem 1 and the density estimate on the same page](https://arxiv.org/pdf/1607.08666#page=2)

If \(m\in[n-2H,n-H]\) has \(\omega(m)=\ell\), then \(k=n-m\in[H,2H]\), \(\tau(m)\ge2^\ell\ge4H+2\), and both \(R(n)\ge H\) and \(E(n)\ge2H+2\). If there is no such \(m\), each integer \(u\in[n,n+h)\) belongs to Goudout's exceptional set: \(u-7h\ge n-2H\) and \(u-6h\le n-H\) for large \(H\). A second moment bound for local counts transfers the exceptional estimate to the early prime endpoints. To verify it, let \(C_h(u)=\#\{n\in\mathcal A:u-h<n\le u\}\). Then
\[
            \sum_{X-O(H)<u\le2X+O(H)} C_h(u)^2
                   \ll_{J,M} X\{h/L^J+h^2/L^{2J}\}.               \tag{5}
\]
The diagonal and the finitely many pair spacings \(1\le d\le J\) cost \(O_{J,M}(Xh/L^J)\) by Brun's upper sieve on the original \(J\) labels. For \(J<d\le h\), apply the same sieve to \(\{1,\ldots,J\}\cup\{1+d,\ldots,J+d\}\) at primes \(2J<p\le X^{1/3}\) not dividing \(M\). All \(2J\) roots are distinct modulo \(p\) unless \(p\mid\prod_{a=1-J}^{J-1}(d+a)\). Actual early prime values exceed \(X^{1/3}\). The pair count is consequently bounded by
\[
  \ll_{J,M} \frac{X}{L^{2J}}
       \prod_{a=1-J}^{J-1} F(d+a),\qquad
       F(v)=\prod_{p\mid v}(1+C_J/p).
\]
Choose \(C_J\) large and absorb all omitted primes into a fixed constant. For each fixed integer \(q\ge1\), \(\sum_{v\le 2h} F(v)^q\ll_{J,q}h\), by expanding into squarefree divisors and using the convergent product \(\prod_p(1+O_{J,q}(p^{-2}))\). Hölder with \(q=2J-1\) bounds the spacing sum by \(O_{J,M}(h)\). Each pair contributes to at most \(h\) windows. This establishes (5). [Pollack, Theorem 1.1, Remark (iii)](https://www.pollack-math.net/brunmultiplicative4.pdf#page=2)

For \(J=1,2\), \(h\gg L^J\) since \(\alpha>2\) and \(\Psi\le U\). If \(\mathcal E\) is the exceptional set of integer \(u\), the number of early endpoints lacking the required \(m\) is at most
\[
    \frac{1}{h}\sum_{u\in\mathcal E}C_h(u)
       \le\frac{1}{h}\sqrt{o(X)\sum_u C_h(u)^2}=o(X/L^J).
\]
This proves the lower half of (4). It uses the room inside \([n-2H,n-H]\); an arbitrary exceptional set of density zero need not contain few primes. Without early constraints the same proof works directly from Goudout, giving (4) for both statistics outside \(o(X)\) unrestricted endpoints. For \(J\ge3\), \(h/L^J\to0\), and the diagonal in (5) prevents this argument from transferring the critical-scale statement to the sparse early family.

A different calculation works at every fixed \(J\). For \(b>\alpha+b_*=3.439451051\ldots\), all but \(O_{A,J,M,b}((X/L^J)U^{-A})\) actual early endpoints have a shift \(L^\alpha/U^b\le k\le2\lceil L^\alpha/U^b\rceil\) where \(\tau(n-k)\ge4\lceil L^\alpha/U^b\rceil+2\), for any fixed \(A>0\). The proof selects middle shifts using their actual small-prime factors on each progression, and keeps the sieve for early primes inside the joint Bonferroni calculation. [Detailed derivation](critical.md)

The same argument identifies the scale of a *prescribed* interval inside a subcritical middle band. For \(K=\lceil L^\gamma\rceil,\ \log 2<\gamma<\alpha\), put \(W_X=L^d\sqrt U\), with \(d\) as above. If \(d\ge J\), every prescribed consecutive interval of length \(W_X\Psi(X)\) contained in \([K,2K]\) has at least one genuine failure outside \(o(X/L^J)\) members of the actual early family. Here the exceptional count is for each prescribed interval, uniformly in its starting label. To see this, use its middle half and allow the endpoint to move through a quarter of its length as above. Now \(\ell=\lceil\log_2(2K+3)\rceil\) has \(\delta_\ell(X)\asymp L^{-d}/\sqrt U\), so Goudout applies on the inner quarter, and (5) applies since the length \(\gg L^J\). Conversely (3) gives \(\gg X/L^J\) endpoints passing the entire prescribed interval for length \(o(W_X)\), under the stated mass hypothesis on the early family, with all far shifts passing as well. In particular both directions are unconditional at \(J=1,\gamma=2\). This distinguishes control of one growing interval from a claim about every interval at this near-transition length.

## An exact finite test past \(10^{22}\)

In the prior archive of 94 fully classified endpoints, each fails at least one of the three shifts \(18,24,120\). The counts for the exact singleton failure subsets are \(5,3,4\), respectively, so none of these three tests can be omitted from this cover. The counts failing exactly the pairs \((18,24),(18,120),(24,120)\) are \(13,8,6\); the other 55 fail all three. These counts are specific to that archive. The [targeted checker](audit.py) rechecks the small prime contributions, the stored Lucas primality certificates, and the surviving cofactor at each of the three shifts.

To test the three shifts together with the real early prime constraints, I used \(n=Mt\) with
\[
 M=2^8 3^5 5^2 7^2\,(11\cdot13\cdot17\cdot19\cdot23\cdot29\cdot31)
   =72\,779\,390\,658\,374\,400.
\]
The run includes every integer \(137402\le t<160137402\). For \(k=1,2,3,4,5,6,18,24\), the cofactor \(c=n/k-1\) is coprime to \(k\); by the size of \(n\) it exceeds 1. Since \(4\tau(k)>k+2\), the true inequality forces \(c\) to be prime or a prime square. Here \(n/k\) is divisible by 4 for each of these shifts, so \(c\equiv3\bmod4\) excludes the latter. Conversely each prime cofactor passes, since \(2\tau(k)\le k+2\). At \(k=120\) the cofactor \(n/120-1\) is coprime to 120, so the exact additional condition is \(\tau(n/120-1)\le7\).

The sieve removed a multiplier whenever an eight-form cofactor had a prime factor at most 5000. Miller–Rabin witnesses eliminated composite survivors, and every positive primality claim was subsequently certified by Lucas's criterion. Exactly five multipliers passed the eight shifts, and four also passed shift 120. Full-shift replay gives the following results:

| \(n\) | First failure | Last failure | Number of failures |
|---:|---:|---:|---:|
| 3554680299965895663763200 | 7 | 1064 | 41 |
| 5978616901264016891481600 | 8 | 672 | 34 |
| 7275568786642478062540800 | 8 | 1755 | 42 |
| 9872959490785233780537600 | 7 | 1800 | 47 |

For example the second endpoint passes \(1\le k\le7\), \(17\le k\le24\), \(k=120\), and every \(673\le k<n\). Its first failure is \(\tau(n-8)=64>10\). This finite search tests true early and middle correlations and eliminates the complete stated progression segment as a source of witnesses. It gives no exclusion for other progressions. Reproduce its exhaustive sieve, primality checks and final all-shift classifications with the following commands from the workspace root. [Search and replay](finite.py) · [Certificates](finite.json) · [Exact output](finite-results.json)

~~~sh
python3 -B research/second/middle/finite.py research/second/middle/finite.json --rescan \
  | cmp - research/second/middle/finite-results.json
python3 -B research/second/middle/audit.py
~~~

The four endpoints all failed shift 8. A second pass therefore required the two extra prime cofactors at 8 and 9 from the start. It exhausted the adjacent segment \(160137402\le t<2160137402\), another two billion multipliers. None passed all ten prime conditions. The same coprimality, divisor-budget and nonsquare arguments apply at 8 and 9. Together the two runs exclude all 2,160,000,000 multipliers in their contiguous range on this one progression. [Second certificate](second-finite.json) · [Second output](second-results.json)

~~~sh
python3 -B research/second/middle/finite.py research/second/middle/second-finite.json --rescan \
  | cmp - research/second/middle/second-results.json
~~~
