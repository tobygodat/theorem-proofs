# How late the next divisor record can arrive

A new example in Erdős–Selfridge #647 would be an integer \(n>24\) with \(E(n)\le2\), where \(E(n)=\max_{1\le m<n}(m+\tau(m))-n\). For all large consecutive strict records \(w<s\) of \(m+\tau(m)\), put \(D=\tau(w)\). The problem asks whether the reserve \(w+D-s\) can ever equal 2. A six-shift argument proves that every sufficiently large primorial record passes this handoff, with reserve at least 4. Theorem 1 constructs arbitrarily large jumps with reserve between 3 and \(O_M((\log D\log\log D)^3)\), even when \(w+D-2\) is a multiple of any prescribed modulus \(M\). A related deterministic calculation shows that every sufficiently large primorial starts a record interval of length \((1-o(1))\tau(w)\). Whether reserve 2 occurs again remains open. [Original problem, §4](https://users.renyi.hu/~p_erdos/1979-22.pdf) · [Erdős Problems #647](https://www.erdosproblems.com/647)

The companion path calculation classifies the three-vertex separators, including a nonconsecutive one at 36, and proves that only strict record sources need jumps longer than four. [Disjoint paths and cuts](routes.md)

## The exact induction step

Write \(G(m)=m+\tau(m)\), \(F(n)=\max_{1\le m<n}G(m)\), and call \(w\) a strict record if \(G(w)>G(m)\) for every \(m<w\). Let \(R=G(w)\) and let \(s\) be the first index after \(w\) with \(G(s)>R\). For \(w\ge3\) the index \(R-1\) is available, since \(\tau(R-1)\ge2\). Directly from the definitions,
\[
 E(n+1)=\max\{E(n)-1,\tau(n)-1\},\qquad E(n)=R-n\quad(w<n\le s).
\]
Thus \(E(s)=R-s\) is the minimum on the entire interval. For odd \(n\ge7\), its even predecessor has at least four divisors. For even \(n\ge8\), \(n-2\) has at least four divisors. Hence \(E(n)\ge2\) for \(n\ge7\), with equality possible only at an even integer. At any such even integer \(n\ge8\), \(\tau(n)\ge4>E(n)\), so \(n\) is itself a strict record. It follows that \(E(n)=2\) for \(n>24\) if and only if \(n=s>24\) is the successor of a strict record with reserve 2. Erdős's stronger question \(E(n)\to\infty\) is equivalent to the reserves tending to infinity along consecutive strict records.

Suppose \(N>10^5\) is a candidate. The known arithmetic conditions give \(360360\mid N\), and \(N-i\) is respectively \(2p,4p',6p''\) at \(i=2,4,6\), with each cofactor prime and greater than 6. In particular
\[
 G(N-6)=G(N-4)=G(N-2)=N+2.
\]
The earliest source attaining this value is the previous strict record, possibly earlier than \(N-6\). We have \(E(N-j)=j+2\) for \(0\le j\le5\) and \(E(N+1)=\tau(N)-1\ge191\). An argument for perpetual coverage has to exclude these ties followed by a strict record at \(N\) itself. A finite chain propagated from 24 leaves open whether every later reserve is at least 3. Mian and Siddique distinguish their finite certificate from the missing propagation step in Agbanwa’s withdrawn claim. [Local factorization proof](../../obstruction/obstruction.md) · [Mian and Siddique, §§2–3](https://arxiv.org/html/2608.17880v1)

## A covering step for a class of strict records

**Six even shifts.** If \(N>120\) is even and \(\tau(N-k)\le k+2\) at each \(k\in S=\{2,4,6,8,10,12\}\), then \(2520\mid N\). The cutoff is sharp for this test, since 120 passes all six. The previously known necessity of \(2520\mid N\) for full candidates can also be obtained using other shifts. [Prior modular results](https://arxiv.org/html/2608.17880v1#S2)

Suppose \(d\mid N-k\) and \(2\tau(d)>k+2\). If the shift passes, every prime factor of \(N-k\) must divide \(d\). The table lists the largest such multiple with \(\tau(N-k)\le k+2\), in the same order as the \((k,d)\) pairs. Each entry is obtained by taking exponent vectors \(e_p\ge v_p(d)\) with \(\prod_{p\mid d}(1+e_p)\le k+2\).

| Divisibility obtained | Pairs \((k,d)\) for excluded residues | Largest possible \(N-k\) |
|---|---|---|
| \(4\mid N\), then \(8\mid N\) | \((2,4),(4,8)\) | \(8,32\) |
| \(3\mid N\) | \((4,12),(2,6)\) | \(12,6\) |
| \(9\mid N\) | \((12,36),(6,18)\) | \(108,54\) |
| \(5\mid N\) | \((2,10),(4,20),(6,30),(8,40)\) | \(10,20,30,80\) |
| \(7\mid N\) | \((2,14),(4,28),(6,42),(8,56),(10,70),(12,84)\) | \(14,28,42,112,490,84\) |

For example, once \(3\mid N\) and \(8\mid N\), the residues 3 and 6 modulo 9 give \(36\mid N-12\) and \(18\mid N-6\), respectively. At the last two rows the listed \(k\)'s divide \(N\) by the preceding rows and run through all nonzero residues modulo 5 and 7, respectively. Thus consecutive rows prove the claim for \(N>500\). Direct divisor enumeration for even \(14\le N\le500\) leaves exactly \(16,24,36,48,120\). [Finite checks](checks.txt)

**Handoff.** Let \(w\) be an even strict record with \(D=\tau(w)=2^r\), \(R=w+D\), and \(N=R-2>120\). Either of these hypotheses guarantees an even source \(m\in[R-14,R-4]\) with \(G(m)>R\):

1. \(r\equiv1\pmod6\) and \(9\nmid w\).
2. \(3\parallel w\) and \(7\mid w\).

In the first case \(D\equiv2\pmod9\), so \(9\nmid N\). In the second, if \(63\mid N\), then \(2^{r-1}\equiv1\) modulo both 3 and 7. The orders of 2 are 2 and 3, so \(6\mid r-1\), whence \(2^{r-1}\equiv1\pmod9\). Now \(N\equiv w\not\equiv0\pmod9\), a contradiction. In either case \(2520\nmid N\). One of the six shifts fails, and \(m=N-k\) proves the claim. Strictness forces \(m>w\). Thus the next strict record has \(R-s\ge4\). Every primorial containing 7 satisfies the second arithmetic hypothesis, and Theorem 2 proves that every sufficiently large primorial really is a strict record.

The full necessary congruence \(360360\mid N\) has another consequence for squarefree record sources. If \(13\mid w\) and \(D=2^r\), then \(13\mid N\) forces \(12\mid r-1\), since 2 has order 12 modulo 13. A candidate would therefore have \(9\mid w\), and in fact \(27\mid w\) since every prime exponent of \(w\) has the form \(2^a-1\). In particular a squarefree record divisible by 13 cannot precede a new solution. The squarefree records in Theorems 1 and 3 can avoid all these hypotheses. The verified handoff class also fails to propagate by itself. At the strict record 210 the only sources available before expiry that overtake 226 are 216, 220 and 222, with divisor counts 16, 12 and 8. None satisfies either handoff hypothesis.

## Theorem 1. Small reserves at prescribed multiples

For every fixed integer \(M\ge1\) there are infinitely many consecutive strict record pairs \(w<s\) such that, with \(D=\tau(w)\to\infty\),
\[
 M\mid w+D-2,\qquad 3\le w+D-s\ll_M(\log D\log\log D)^3.
 \tag{1}
\]
Moreover \(N=w+D-2\) fails at shift 1, and every one of its failing shifts satisfies \(k\ll_M(\log D\log\log D)^3\). The jumps in this construction satisfy \(\log D\asymp \log w/\log\log w\).

**A family with an exact jump.** Fix an odd prime \(p_*\ge5\) not dividing \(M\). Let \(r\to\infty\) with \(r\equiv1\pmod{\varphi(B)}\), where \(B\) is the odd part of \(Mp_*^3\). Take a product \(C\) of \(r-1\) distinct primes in \((r^3,2r^3]\). These primes are coprime to \(Mp_*\) once \(r\) is large. Set
\[
 A=2C,\quad T=C^5,\quad X=AT,\quad D=2^{r+1},\quad L_r=r\log(2r).
\]
We will take \(w=Aq\), where \(T<q\le2T\) is prime. Thus \(\tau(w)=D\) exactly, and \(\log T\asymp\log X\asymp L_r\) with absolute comparison constants. Impose the two congruences
\[
 Cq\equiv 1-2^r\pmod M,\qquad 2Cq\equiv3-D\pmod {p_*^3}.
\]
The first right side is odd and is \(-1\) modulo each odd prime dividing \(M\). The second is \(-1\bmod p_*\). They therefore specify a reduced residue class for \(q\bmod Mp_*^3\). The prime number theorem in fixed arithmetic progressions gives at least \(c_M T/L_r\) eligible primes for every \(C\) and all sufficiently large \(r\). The uniformity only involves the finitely many classes of this fixed modulus. These choices give \(M\mid N\) and \(p_*^3\mid N-1\), so \(G(N-1)\ge N+3>R\) with \(R=w+D\).

**A shifted divisor estimate on prime multipliers.** For every integer \(h\ne0\), put \(g=(A,|h|)\). Uniformly in \(h,C,r\),
\[
 \sum_{\substack{T<q\le2T,\ q\ \mathrm{prime}\\1\le Aq+h\le3X}}\tau(Aq+h)^2
 \ll \frac{T}{L_r} L_r^3\,\tau(g)^2.                  \tag{2}
\]
Write \(Aq+h=gv\), so \(v=(A/g)q+h/g\) is coprime to \(A/g\). Use \(\tau(gv)^2\le\tau(g)^2d_4(v)\), where \(d_j\) counts ordered factorizations into \(j\) positive factors. The prime-power inequality \((a+1)^2\le {a+3\choose3}\) follows from \(a(a-1)\ge0\). In a factorization counted by \(d_4\), designate a largest factor. The product \(d\) of the remaining three is at most \((3X)^{3/4}\) and is coprime to \(A/g\). For each \(d\), the requirement \(d\mid v\) places \(q\) in one residue class modulo \(d\). We have \(d\le(6C^6)^{3/4}\ll C^{9/2}<T\). A nonreduced class therefore contains none of these primes. For a reduced class the Brun–Titchmarsh inequality supplies \(O(T/(\varphi(d)L_r))\) primes since \(\log(T/d)\gg L_r\). Allow four choices of largest factor. Finally,
\[
 \sum_{d\le(3X)^{3/4}}\frac{d_3(d)}{\varphi(d)}\ll L_r^3.
\]
Indeed, the sum is bounded by the positive Euler product over primes up to \((3X)^{3/4}\), with local factor \(1+3/p+O(p^{-2})\). This proves (2). [Montgomery and Vaughan, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

**Choosing the factors of the record.** Choose the \(r-1\) primes of \(C\) uniformly without replacement from the indicated interval, whose prime count \(J\asymp r^3/\log r\) follows from the prime number theorem. Write \(U=10(2r^3)^{6r}\). For every fixed \(0<|h|\le U\), at most \(m\ll r\) primes in the pool divide \(h\), by comparing their product to \(U\). If \(Z\) counts the selected prime divisors of \(h\), then
\[
 \mathbb E_C\tau((A,|h|))^2\le4\mathbb E_C 4^Z
 \le4\sum_{i\ge0}{m\choose i}3^i\left(\frac{r-1}{J}\right)^i
 \le4\exp\left(\frac{3m(r-1)}J\right)\ll1.           \tag{3}
\]
To get the middle inequality, expand \(4^Z=(1+3)^Z\). The probability of including a specified \(i\)-set is \((r-1)_i/(J)_i\le((r-1)/J)^i\), with falling factorials. The only additional prime in \(A\) is 2. The bound is uniform in \(h\), with no independence assumption about different shifts.

**Earlier and later sources.** Let \(K=\lceil c L_r^3\rceil\) with \(c\) a sufficiently large constant depending only on \(M\). A prime \(q\) is discarded if either

1. some \(j\ge1\) with \(w-j\ge1\) satisfies \(\tau(w-j)\ge D+j\), or
2. some \(K\le j<D\) satisfies \(\tau(w+D-j)>j\).

The first condition removes every possible previous tie or larger value. The second removes every strict overtake at \(w<h'\le w+D-K\). Let \(B(C)\) count discarded primes in the eligible class. Bound it above using (2) over all prime multipliers. Normalize first by \(T/L_r\), since \(T\) depends on \(C\). The shifts of the first type have \(j\le U\), and of the second type have \(0<D-j<U\). Markov's inequality and (3) give
\[
 \mathbb E_C\frac{B(C)}{T/L_r}
 \ll L_r^3\left(\sum_{j=1}^{\lfloor U\rfloor}\frac1{(D+j)^2}
                 +\sum_{K\le j<D}\frac1{j^2}\right)
 \ll L_r^3(D^{-1}+K^{-1}).                            \tag{4}
\]
In (2), \(0<w-j\le2X\) whenever the earlier shift exists, and \(w+D-j\le3X\) for the later shifts. For large \(c\) and then large \(r\), (4) is smaller than \(c_M/2\), whereas the number of eligible primes divided by \(T/L_r\) is at least \(c_M\) for every \(C\). Hence some \(C\) admits a surviving prime. Its \(w\) is strict and its successor satisfies \(w+D-K<s\le N-1=w+D-3\). This gives (1). For any \(k\ge K-2\), a positive source \(N-k\) lies at or before \(w+D-K\), where \(G\le R=N+2\). Thus every such shift passes. The logarithmic comparisons follow from \(D=2^{r+1}\) and \(\log w\asymp r\log r\).

## Theorem 2. The length of a record interval

Let \(P=\prod_{p\le y}p\), \(D=\tau(P)=2^{\pi(y)}\), and \(\ell=\log y\). For any fixed \(A_0>0\), uniformly for integers \(0<|h|\le D^{A_0}\),
\[
 \log\tau(P+h)\le\log D-(\log2+o(1))\frac{y}{\ell^2}.
 \tag{5}
\]
For all sufficiently large \(y\), \(P\) is a strict record. Its successor \(s\) satisfies, for any fixed \(0<c<\log2\),
\[
 D-D\exp(-cy/\ell^2)<s-P\le D-1.
 \tag{6}
\]

Set \(\sigma=(\log2)/\ell\) and \(a_p=\max_{e\ge0}(e+1)p^{-\sigma e}\). For \(p>y\), \(a_p=1\). For every prime, \(a_p\le(1-2^{-\sigma})^{-2}\ll\ell^2\). Hence all \(p\le y/\ell^2\) together contribute \(O(y\log\ell/\ell^3)\) to \(\sum \log a_p\), by the prime number theorem. If \(y/\ell^2<p\le y\), then \(p^\sigma>3/2\) for large \(y\). The maximum on nonnegative exponents is \(a_p=2p^{-\sigma}\), because the successive ratios from exponent 1 onward are at most \((3/2)p^{-\sigma}<1\). Thus \(\log a_p\le 2(\log 2)\log\ell/\ell\). Each such \(p\mid P+h\) divides \(h\). There are at most \(\log|h|/\log(y/\ell^2)\ll_{A_0}y/\ell^2\) of them. Since \(D^{A_0}=\exp(O_{A_0}(y/\ell))=o(P)\), it follows that
\[
 \log\tau(P+h)\le\sigma\log(P+h)+\sum_{p\mid P+h}\log a_p
 \le (\log2)\frac{\vartheta(y)}{\ell}+O_{A_0}\!\left(\frac{y\log\ell}{\ell^3}\right)+o(1).
\]
Partial summation gives \(\pi(y)-\vartheta(y)/\ell=\int_2^y\vartheta(t)/(t\log^2t)\,dt\sim y/\ell^2\) by the prime number theorem. This proves (5).

For the earlier integers \(u<P-D^2\), use the classical upper bound \(\max_{u\le x}\log\tau(u)\le(\log2+o(1))\log x/\log\log x\). For completeness, take \(z=(\log x)^{1-\eta}\) at any fixed \(0<\eta<1\), and use the same \(a_p\) with \(\sigma=\log2/\log z\). The primes exceeding \(z\) contribute zero, and the primes up to \(z\) contribute \(O(z\log\log z)=o(\log x/\log\log x)\). Now let \(\eta\downarrow0\). At \(x=2P\), this gives \(\tau(u)\le D^{3/2}\) for large \(y\), so \(G(u)<P\) at these earlier indices. At \(P-D^2\le u<P\), (5) gives \(\tau(u)<D\), hence \(G(u)<P+D\) there too. This proves strictness. Since \(s\le P+D-1\), apply (5) to \(h=s-P\). The inequality \(s+\tau(s)>P+D\) gives (6).

In particular, if \(B(x)\) denotes the largest number of consecutive indices in \([2,x]\) on which \(F\) is constant, then
\[
 \log B(x)\sim (\log2)\frac{\log x}{\log\log x}.
\]
A strict record interval has length at most its initial divisor jump, giving the upper bound above. For the lower bound take the largest primorial \(P\le x/2\). By the prime number theorem successive primorials have asymptotically equal logarithms, so \(\log P\sim\log x\). Its entire next record interval ends before \(P+D\le x\), and (6) gives length \((1-o(1))D\).

## Theorem 3. Large primes can be necessary at a strict record endpoint

There are infinitely many strict records \(w\), with \(R=w+\tau(w)\), \(N=R-2\), and cutoffs
\[
 z\sim\frac{\log N}{100\log\log N},
\]
for which
\[
 2\tau((N-k)_{\le z})\le k+2\qquad(1\le k<N).        \tag{7}
\]
Here \(m_{\le z}\) comprises the full prime powers of \(m\) at primes through \(z\). The endpoint fails at \(k=1\). Consequently *every* valid witness that the record hands off in time has at least two prime factors above \(z\) in \(N-k\), counted with multiplicity. The jump has maximal logarithmic order, and the next record follows after \((1-o(1))\tau(w)\) steps. The location at the expiry of a genuine strict record is an additional restriction on the previously constructed examples of small-prime obstruction. [Earlier all-shift obstruction](../../obstruction/dynamic.md)

**A divisibility observation.** Suppose \(\log N\le2y\), let \(e_p\) be the least integer with \(p^{e_p}>10y\), and require \(A=\prod_{p\le z}p^{e_p}\) to divide \(N\). If \(p^{e_p}\nmid k\) for every \(p\le z\), then \((N-k)_{\le z}=k_{\le z}\), so (7) follows from \(2\tau(k)\le k+2\). The latter follows because every proper divisor of \(k\) is at most \(k/2\). If \(p^{e_p}\mid k\) at some \(p\le z\), then
\[
 1+v_p(N-k)\le1+2y/\log2 <p^{e_p}/2\le p^{v_p(k)}/2
\]
for large \(y\). At all other primes \(l\le z\), either the same estimate holds, or \(1+v_l(N-k)=1+v_l(k)\le l^{v_l(k)}\). Multiplication gives \(2\tau((N-k)_{\le z})\le k\). This treats all shifts, even those beyond the modulus.

**Constructing the record.** Let \(r\to\infty\) through primes, put \(z=\lfloor r/100\rfloor\), and let \(y\) be the \((r-1)\)-st prime greater than \(z\). Set \(C=\prod_{z<p\le y}p\), \(D=2^{r+1}\), \(\ell=\log y\), and take \(A\) as in the divisibility observation. By the prime number theorem \(y\sim r\log r\), \(z\sim y/(100\ell)\), and
\[
 \pi(z)=(0.01+o(1))y/\ell^2,\qquad
 \log A\le\pi(z)\log(10y)+\vartheta(z)\le(0.02+o(1))y/\ell.
\]
Choose a prime \(p_*\in(y,2y]\) not dividing \(3-D\). The interval has \(\asymp y/\ell\) primes, whereas \(3-D\) can have only \(O(r/\ell)\) prime factors this large. Choose a prime \(b\in(2y,4y]\). Prescribe
\[
 Cq\equiv1-2^r\pmod A,\qquad 2Cq\equiv3-D\pmod{p_*^3},\qquad q\equiv1\pmod b.
\]
These classes are reduced. Indeed, if an odd \(p\le z\) divided \(2^r-1\), the order of 2 modulo \(p\) would divide the prime \(r\), lie between 2 and \(p-1\), and hence be strictly smaller than \(r\), an impossibility. The right side is odd at 2. Xylouris's form of Linnik's theorem supplies a prime satisfying all three congruences and
\[
 \log q\le5.18\log(Ap_*^3b)+O(1)\le(0.1036+o(1))y/\ell.
\]
The last congruence gives \(q>b>y\). Thus for \(w=2Cq\) the prescribed value \(D=\tau(w)\) is exact. We have \(A\mid N\), \(p_*^3\mid N-1\), and \(\log N\sim\log w\sim y\), establishing (7) and its genuine failure at shift 1. Each fixed modulus eventually divides \(N\). [Xylouris, Theorem 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=2)

To check strictness, repeat the prime-factor calculation of (5) for \(0<|h|\le D^2\). For \(y/\ell^2<p\le z\), allow all \(\pi(z)\) possible contributions \(\log a_p\), for the local maximum \(a_p\) in (5). Their total is \(O(\pi(z)\log\ell/\ell)=o(y/\ell^2)\). Every prime \(z<p\le y\) divides \(w\), and if it divides \(w+h\) it divides \(h\), as in (5). The primes up to \(y/\ell^2\) already cost \(o(y/\ell^2)\). Therefore
\[
 \log\tau(w+h)\le\frac{\log2}{\ell}\big(\vartheta(y)+\log q\big)+o(y/\ell^2).
\]
Here \(\log w=\vartheta(y)-\vartheta(z)+\log(2q)\), and the dropped negative term strengthens the bound. Using \(\log D=(\pi(y)-\pi(z)+2)\log2\) and the partial summation identity in Theorem 2 gives, for large \(r\),
\[
 \log\tau(w+h)\le\log D-0.8(\log2)y/\ell^2.
\]
Indeed the coefficient of the saving, divided by \(\log2\), is at least \(1-0.01-0.1036+o(1)\). Earlier indices \(u<w-D^2\) satisfy \(\tau(u)\le D^{3/2}\) by the maximal-order upper bound in Theorem 2. Thus \(w\) is strict and its successor is at distance \((1-o(1))D\). At shift 1, \(G(N-1)>N+2\) supplies the required handoff in this family. This leaves the exact reserve-2 case open.

## Exact counterexamples to proposed induction steps

The first strict record with \(w+\tau(w)-2=360360t\) in the tested range occurs at \(t=40\). Here \(w=14{,}414{,}370\), \(D=32\), and the next record is \(s=14{,}414{,}376\), with reserve 26. At the primorial \(w=7{,}420{,}738{,}134{,}810\), \(D=4096\), the successor occurs 3822 steps later, with reserve 274. The proposed doubling monotonicity also fails above the starting point, since \(E(27)=5\) and \(E(54)=4\). Theorem 1 rules out every lower bound \(R-s\ge D^\varepsilon\) for fixed \(\varepsilon>0\), even with any prescribed fixed divisibility at \(R-2\).

**Descent by a factor of two.** Write \(E_{\rm odd}(u)=\max_{m<u,\ m\ {\rm odd}}(\tau(m)+m-u)\). For odd \(m\), one has \(\tau(2m)=2\tau(m)\), so \(E(2u)\ge2E_{\rm odd}(u)\). A large candidate \(2u\) therefore requires \(E_{\rm odd}(u)\le1\), and the forced prime \(u-1\) gives equality. This is a necessary condition on a smaller integer. The choice \(u=744{,}864{,}120=2067\cdot360360\) shows why induction on the ordinary excess leaves it unresolved. At this \(u\), \(E(u)=104\) at the even source \(744{,}863{,}840\), while \(E_{\rm odd}(u)=1\) at \(u-1\). Its unique maximizing source has \(\tau(m)=384\) at distance 280. Doubling it gives \(\tau(2m)=448\) and excess \(-112\). At \(n=120\), even the maximum over *all* doubled sources \(2m<n\) is 2 while the odd source 119 gives excess 3. [Exact parity maxima](checks.txt)

The three compulsory ties can also occur at the endpoint of a genuine earlier strict record. At \(N=177{,}521{,}263{,}920=492622\cdot360360\), the strict source \(w=N-126\) has \(D=128\). The six divisor counts in order of increasing shift are \(2,4,4,6,4,8\). Even so, the next strict record is \(N-105\), the first failing shift is 7, and there are thirteen failures altogether. Here \(27\mid w\), exactly the case that prevents the preceding modular argument from using \(3\parallel w\). Independent divisor-pair enumeration and segmented factorization agree on the full interval that could affect this endpoint. [Exact checks](checks.txt)

The included Python program computes full divisor counts in the required intervals and compares its small values to direct divisor enumeration. It excludes all earlier sources using \(\tau(u)^3<64u\). Indeed the largest local ratios \((a+1)^3/p^a\) at \(p=2,3,5,7\) are \(8,3,8/5,8/7\), and the maximum is 1 for all larger primes. These claims follow by taking successive ratios. Their product is below 64. Run `python3 research/second/records/records.py` at the workspace root. [Exact checks](checks.txt) · [Reproduction code](records.py)

A separate exhaustive parity check found an even source proving failure for every \(N=360360t\) with \(1\le t\le10^9\). It excludes multipliers by testing small prime divisors at nine even shifts. If \(p\nmid 360360\) divides \(N-k\), then \(kp\mid N-k\) and \(2\tau(kp)>k+2\) at those nine shifts. Enumeration of the largest possible passing multiple of \(kp\) makes this exclusion exact from \(t=267\) onward. The program then inspects all 81,018 surviving multipliers. At \(k=2,4,6,12\), a Fermat compositeness witness for \(N/k-1\) certifies an even failure, since this cofactor is coprime to \(k\). Every other shortcut uses a lower bound for the divisor count. The full check uses the cubic lookback above. Run `PYTHONDONTWRITEBYTECODE=1 python3 research/second/records/even_sources.py 1000000000`. The even-source assertion for all larger admissible integers remains open. [Parity search](even_sources.py) · [Output](even-source-check.txt)
