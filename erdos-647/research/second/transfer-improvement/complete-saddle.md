# Expensive complete-divisor failures on genuine progressions

Let \(L=\log D\), \(\ell=\log L\), \(b=e\log2\), and \(K=\lfloor L^b\rfloor\). Write \(B_t(m)=\sum_{d\le t,\ d\mid m}1\). The saddle at \(k\asymp K\) persists on actual integers with the divisor-size constraint imposed on the whole set of witnesses. The large cofactor can simultaneously be forced rough, which makes a large prime necessary for every positive divisibility certificate at the selected row.

## An arithmetic statement including square-root height

Take \(y=L^{1/20}\) and
\[
 M=\prod_{p\le y}p^{1+\lfloor\log(4K)/\log p\rfloor}.
\]
Choose \(n=Mt\) uniformly in \((X/2,X]\), where \(\log X\ge L\). For \(k\le 2K\) its small-prime part is exactly \(g_k=k_{\le y}\). The first statement also allows a fixed number of protected early shifts \(S\), including all fourteen \(\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}\) on this zero-centered branch.

Take \(Z=D^\eta,\ Y=Z^2\). Suppose \(\ell^{-A}\le\eta\le1/4\) for fixed \(A\), and \(\log X/(\eta L)\to\infty\). Condition on the actual event \(E_S\) that \((n-h)/h\) has no prime factor at most \(Y\) for every \(h\in S\). Then with conditional probability \(1-o(1)\) there are at least
\[
     c_A\,\eta^{e-1}\frac{L^{b-1}}{\sqrt\ell}                         \tag{1}
\]
different \(K<k\le2K\) for which
\[
  2B_Z(n-k)=2\tau((n-k)_{\le Z})\le k+2<2B_{Z^3}(n-k)\le2B_D(n-k).  \tag{2}
\]
On each such row the proof gives a prime \(Z<p\le Z^2\) that suffices, together with the small part, to exhibit the failure. Every set of more than \((k+2)/2\) divisors of \(n-k\) of size at most \(D\) must include a divisor having a prime factor larger than \(Z\). Every selected row also satisfies the genuine inequality \(\tau(n-k)>k+2\). All such primes at different selected rows are distinct because \(Z>2K\). Thus any joint certificate made by specifying these divisibilities has modulus with logarithm at least
\[
       c_A\,\eta^e L^{b}/\sqrt\ell.                                  \tag{3}
\]
A certificate by positive divisibilities means any selection of enough actual divisors at each row, with the combined modulus the least common multiple of the selected divisors. Equation (3) applies to every such selection.

At the witness height \(X=D^2\), taking \(\eta=1/\log\ell\) gives the lower bound \(c L^b/[\sqrt\ell(\log\ell)^e]\) for this log modulus on almost all endpoints in the conditioned progression. Alternatively there is a fixed small \(\eta>0\) at this same height for which a positive proportion has (1)–(3), giving \(\gg L^b/\sqrt\ell\) in (3). The early cutoff in the latter version is a fixed power of \(D\). When \(\log X/L\to\infty\) one may take any fixed \(\eta\le 1/4\) in the concentration statement. The claims concern the population of failures and the cost of recording them jointly. An exceptional endpoint remains possible.

## A product-size switch

Fix \(W=L^4>2K\) and put \(\mathcal P=\{W<p\le Z\}\),
\[
   \Lambda=\sum_{p\in\mathcal P}1/p
           =\ell-\log\ell+\log(\eta/4)+o(1),\qquad
   j_k=\left\lfloor\log_2\frac{k+2}{2\tau(g_k)}\right\rfloor .
\]
Call a row selected if it has the uniquely specified shape
\[
       n-k=g_k a p v,\qquad
       a\text{ squarefree},\quad \omega(a)=j_k,\quad
       p'\mid a\Rightarrow p'\in\mathcal P,\quad
       g_k a\le Z,\quad Z<p\le Y,\quad P^-(v)>Y .                  \tag{4}
\]
Take \(P^-(1)=\infty\). The integer \(a\) contains *all* prime factors of the cofactor up to \(Z\), and \(p\) is its unique prime from \((Z,Y]\), of exponent one. Every divisor of \(g_kap\) is at most \(Z^3\le D\), and the number of these distinct divisors is \(2\tau(g_k)2^{j_k}\). All divisors supported on primes at most \(Z\) already occur in \(g_ka\) and are themselves at most \(Z\). This proves (2), including the necessity of a new prime. Also \(g_kap\le Z^3\le D^{3/4}\) while \(n-k\ge X/3\), so \(v>1\). Since it is coprime to \(g_kap\), one obtains \(\tau(n-k)\ge4\tau(g_k)2^{j_k}>k+2\). The square correction in the complete test never applies: the distinguished prime divides \(n-k\) exactly once and \(p^2\le Y^2=Z^4\le D\), whereas a square cannot have valuation one modulo \(p^2\).

Here is the effect of keeping \(g_ka\le Z\) inside the saddle. For \(K<k\le2K\), uniformly,
\[
 \sum_{a\text{ as in (4)}}\frac1a
       =(G_e(1)+o(1))\frac{\Lambda^{j_k}}{j_k!},\qquad G_e(1)>0.   \tag{5}
\]
The constant is the probability that the sum of the points of a Poisson process of intensity \(e\,du/u\) on \((0,1]\) is at most one. To see this, sample \(j_k\) primes independently with probabilities \(1/(p\Lambda)\). Repetitions have probability \(O(j_k^2/(W\Lambda^2))=o(1)\). Uniformly \(j_k/\Lambda\to e\), by \(\tau(k)=k^{o(1)}\). For fixed \(t\ge0\), the Laplace transform of the normalized total log size is
\[
  \left(1+\Lambda^{-1}\sum_{p\in\mathcal P}
           \frac{e^{-t\log p/\log Z}-1}{p}\right)^{j_k}
  \longrightarrow \exp\!\left(-e\int_0^1(1-e^{-tu})\frac{du}{u}\right).
\]
Partial summation with the prime number theorem gives the integral. It is also the Laplace transform of the stated point-process sum, by first restricting to \((d,1]\) and then letting \(d\downarrow0\). This distribution has no atoms. With probability tending to one there is at least one point in \((d,1]\) as \(d\downarrow0\), and conditional on their positive number these points have a continuous density and are independent of the remainder. Positivity at one follows by excluding points above \(d\) and using Markov on the independent smaller sum with mean \(ed<1/2\). Since \(\log g_k/\log Z=o(1)\), the size cutoff in (4) converges to the same continuity point. Removing repeated draws proves (5). The limiting fraction can be evaluated explicitly. Writing \(S_e\) for the Poisson sum, for \(0<x\le1\) the absence of points in \((x,1]\) has probability \(x^e\). After scaling by \(1/x\), the independent sum of points in \((0,x]\) has the law of \(S_e\). Hence \(G_e(x)=x^eG_e(1)\). Integrating this expression against \(t e^{-tx}\) gives \(\lim_{t\to\infty}t^e\mathbb E e^{-tS_e}=\Gamma(1+e)G_e(1)\). The preceding Laplace formula and \(\int_0^t(1-e^{-u})\,du/u=\log t+\gamma_{\rm EM}+o(1)\) give
\[
    G_e(1)=\frac{e^{-\gamma_{\rm EM}e}}{\Gamma(1+e)}=0.04887464\ldots.
\]
This is the fraction retained by the exact product-size restriction in (5).

## One and two rows in the arithmetic progression

Set \(v_0=\prod_{y<q\le Y}(1-|S|/q)\), \(v_1=\prod_{y<q\le Y}(1-1/q)\), with prime indices in these products. For one or two distinct labels \(k_i\) specify choices \(a_i,p_i\) from (4). The products \(a_ip_i\) must be pairwise coprime: a common prime would exceed \(W\) and divide \(k_1-k_2\). Otherwise these choices prescribe a single residue of \(t\) modulo \(Q=\prod_i a_ip_i\), all its primes coprime to \(M\). On that class sieve the complementary cofactors \((n-k_i)/(g_{k_i}a_i p_i)\) and the early forms \((n-h)/h\) by every prime up to \(Y\).

The conditional product over the remaining digits is \((1+o(1))v_0v_1^r\) uniformly for \(r=0,1,2\). At \(q\le y\) the base makes each cofactor a unit. At \(y<q\le Y\), \(q\nmid Q\), the roots are the different residues of the target and early shifts. Duplicates require \(q\) to divide a nonzero difference of size \(O(K)\). The sum of inverse exceptional primes is \(O_S(\log K/(y\log y))=o(1)\). At \(q\mid Q\), only the cofactor of its prescribed label can vanish, on one next digit. All these primes exceed \(W\) and their reciprocal sum is \(O(\ell/W)\). Away from these exceptions the product ratio is \(1+O_S(1/q^2)\) locally.

For completeness the product evaluation transfers to the actual interval with relative error \(o(1)\). Separate \(y<q\le Y\) into blocks \(\max(y,Y^{2^{-i-1}})<q\le Y^{2^{-i}}\). Each block has hit mean \(O_S(1)\) and avoidance probability bounded below by a positive constant depending only on \(S\). Use consecutive upper and lower Bonferroni ranks \(R+2i,R+2i+1\) with \(R\) even and tending sufficiently slowly to infinity. The sum of the relative gaps is \(O_S((C_S/R)^R)\), by the factorial-moment bound in each block. The pointwise product lower bound is the product of upper polynomials less the sum of one block's gap times all other upper polynomials. The resulting modulus in the remaining variable is at most \(Y^{2R+6}\). Each squarefree modulus gives at most \((|S|+2)^{\omega(d)}\) classes and a logarithmic multiplicity from the distinguished block. The total CRT rounding error, relative to the \(X/M\) base points, is \(X^{-1+o(1)}\), since \(\log M=o(L)\) and we can take \(R\eta L=o(\log X)\). Also \(Q\le Z^{3r}=X^{o(1)}\). Thus each joint specified event has probability
\[
                (1+o(1))v_0v_1^r/Q .                                 \tag{6}
\]
For the alternative with \(X=D^2\) and fixed small \(\eta\), choose a large fixed \(R\) and then \(\eta\) sufficiently small that \(Y^{2R+6}Q<X^{1/2}\). Formula (6) then holds up to an arbitrarily small prescribed fixed relative error and \(o(1)\). This argument uses only progression counts and sifting inequalities in one or two affine cofactors.

The coprimality restriction on a pair of choices costs \(o(1)\) of their reciprocal sum. In the independent prime draw for \(a_i\), inclusion probability at a specified prime \(q\) is at most \(O(j_i/(q\Lambda))\), also after conditioning on distinct draws and the product restriction whose probability is bounded below by (5). Sum the product of these bounds at \(q>W\). For the distinguished primes the collision costs \(O(1/Z)\), as their reciprocal sum tends to \(\log2\). Consequently, writing
\[
  m_k=v_1(G_e(1)\log2)\Lambda^{j_k}/j_k!,\qquad \mu=\sum_{K<k\le2K}m_k,
\]
the conditional single-label probability given \(E_S\) is \((1+o(1))m_k\) and each distinct pair has conditional probability \((1+o(1))m_km_l\), uniformly. The variance of the number selected is \(o(\mu^2)+O(\mu)\). In the fixed-accuracy version the first and second moments suffice for a positive conditional proportion by Paley–Zygmund.

## Size of the arithmetic mean

One has \(v_1\asymp \ell/(\eta L)\). Put \(J=\lfloor e\ell\rfloor\) and \(s=1/\log2\). Stirling gives, uniformly in the displayed range of \(\eta\),
\[
       \Lambda^J/J!\asymp_A\eta^e\ell^{-e-1/2}.                     \tag{7}
\]
Here \(J=e\ell+O(1)\), and the quadratic error when expanding \(J\log(\Lambda/\ell)\) is \(O_A((\log\ell)^2/\ell)\).

On this dyadic band \(J-j_k=\log_2\tau(g_k)+O(1)\). Thus
\[
 \sum_{K<k\le2K}\frac{\Lambda^{j_k}}{j_k!}
      \asymp_A K\ell^{e-1}\,\frac{\Lambda^J}{J!}.                    \tag{8}
\]
To prove this, the quotient of the factorial weights is bounded by \(O(\tau(g_k)^{s+O_A(\log\ell/\ell)})\) from the product of \((J-i)/\Lambda\). It is bounded above and below by fixed positive multiples of \(\tau(g_k)^s\) when \(\log\tau(g_k)\le C\log\ell\). The mean of \(\tau(g_k)^s\) on the band is \(\asymp \ell^{2^s-1}=\ell^{e-1}\). Indeed \(h_s=\tau^s*\mu_{\rm Mob}\) is positive. The Euler product of \(h_s(d)/d\) on primes \(\le y\) has size \(\asymp (\log y)^{2^s-1}\), also uniformly for moments in a fixed compact positive range. Summing multiples of \(d\) gives the upper bound. For the lower bound keep \(d\le\sqrt K\). Under this normalized Euler product the mean of \(\log d\) is \((2^s-1+o(1))\log y<\tfrac14\log K\), so Markov retains a fixed fraction. There are \(\gg K/d\) multiples in the band at every retained \(d\). Finally the upper moment with exponent \(s+1\) shows that deleting \(\log\tau(g_k)>C\log\ell\), for sufficiently large fixed \(C\), costs \(o(K\ell^{e-1})\) in the lower bound. The nearby exponent in the upper bound changes its Euler product by a bounded factor. This proves (8).

Equations (7) and (8) give \(\mu\asymp_A\eta^{e-1}L^{b-1}/\sqrt\ell\), tending to infinity. The second moment now proves (1). Multiplication by \(\log Z=\eta L\) gives (3). At heights \(\log X=L^\beta\) with \(1<\beta<b\), the lower bound for the logarithm of the necessary divisibility modulus exceeds \(\log X\) by a fixed power of \(L\). These simultaneous classes actually have representatives below \(X\).

## An exact finite example with fourteen prime cofactors

The earlier branch-16 certificate supplies the integer
\[
 n=5\,640\,244\,677\,431\,224\,654\,591\,717\,920,
 \qquad D=\lfloor\sqrt n\rfloor=75\,101\,562\,416\,711,\quad K=683.
\]
All fourteen compulsory cofactors are prime here. In the entire critical band \(683<k\le1366\) there are exactly five genuine failures. For each row below, \(p_*\) is the smallest allowed prime cutoff in the divisors of \(n-k\) that makes \(2B_D>k+2\). The two counts use only divisors at most \(D\), restricting their prime factors first to \(<p_*\) and then to \(\le p_*\).

| \(k\) | \(p_*\) | before | at \(p_*\) | \(\tau(n-k)\) |
| ---: | ---: | ---: | ---: | ---: |
| 693 | 21,927,443 | 304 | 384 | 768 |
| 828 | 89,119 | 406 | 576 | 1,152 |
| 864 | 703,367,693,683 | 426 | 448 | 896 |
| 1,056 | 45,863,879 | 493 | 640 | 1,280 |
| 1,064 | 15,426,989 | 451 | 576 | 1,152 |

Any joint positive divisibility certificate therefore uses a prime at least as large as the indicated bound in every row. All five required primes are distinct because the difference of any two labels is smaller than each bound. The product of the five lower bounds is \(972506841314529335587516694607933651341>n\). For \(1\le k\le1440\), fifty failing rows each require a prime above 1440, and the product of their individual lower bounds exceeds \(n^{11}\). The calculations replay the Lucas witnesses for the rough primes and use exact integer divisor enumeration with the actual square-root cutoff. [Checker](check-complete-saddle.py) · [Recorded output](complete-saddle-checks.json) · [Input certificate](../construct/runs/larger41/fourteen-5640244677431224654591717920.json)
