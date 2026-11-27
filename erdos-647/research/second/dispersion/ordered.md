# Signed averages of ordered CRT intersections above the search height

Let \(L=\log D,\ u=L^{1-\delta},\ X=\exp(uL)\), with \(0<\delta<1\) fixed. Let \(Q\) be a positive integer coprime to the primes in \((D^{0.9},D]\), with \(\log Q=o(\log X)\). Write \(N\) for the number of multiples of \(Q\) in \((X,2X]\). In particular \(Q=1\) is allowed. The following two choices exhibit cancellation.

| Case | Number \(r\) of shifts | Number \(t\) of prime factors |
| --- | --- | --- |
| A | \(\lfloor L^4\rfloor\) | \(\lceil6u/5\rceil\) |
| B | \(\lceil\exp(100L^\delta\log L)\rceil\) | \(\lceil L\rceil\) |

Take any interval of \(r\) consecutive positive shifts with maximum \(<X\). Split it into \(t\) successive blocks \(J_i\) of sizes \(r_i=r/t+O(1)\). In the same order split the primes into blocks
\[
 {\cal B}_i=\{p:D^{0.9+(i-1)/(10t)}<p\le D^{0.9+i/(10t)}\},
 \qquad \lambda_i=\sum_{p\in{\cal B}_i}1/p,\qquad
 \mu_i=r_i\lambda_i.
\]
The prime number theorem gives \(\lambda_i\asymp1/t\) uniformly. Indeed the blocks have logarithmic widths \(L/(10t)\) bounded below by a positive constant. Subdivide them, when necessary, into intervals of logarithmic width bounded above and below by positive constants. Each such subinterval has prime reciprocal mass \(\asymp1/L\). In both cases \(r<D^{0.9}\) for large \(D\), so one prime can select at most one of the shifts.

For a modulus \(q=p_1\cdots p_t\) with \(p_i\in{\cal B}_i\), let \(N_q\) count multiples of \(Q\) in \((X,2X]\) such that \(p_i\mid n-j_i\) for some \(j_i\in J_i\), for every \(i\). Define \(\pi_q=\prod_i(r_i/p_i)\). There are exactly \(\prod_i r_i\) possible residues modulo \(q\), and every contributing tuple has both its primes and its shifts in strictly increasing order.

**Theorem.** In both cases, uniformly over the shift interval for a given admissible \(Q\),
\[
 \sum_q N_q/N=(1+o(1))\sum_q\pi_q
              =(1+o(1))\prod_i\mu_i.                                    \tag{1}
\]
In A every modulus exceeds \(X^{1.08-o(1)}\). In B every modulus exceeds \(\exp(0.9L^2)\) for large \(D\), which exceeds every fixed power of \(X\). Nevertheless the fraction of the model weight \(\pi_q\) lying on moduli with any positive admissible location through \(2X\) is at most \(\exp(-(.08-o(1))uL)\) in A and \(\exp(-(.9-o(1))L^2)\) in B. Here a location must exceed all the shifts. It can be allowed to run over every integer in this larger range.

### The first moment

Let \(\mathbb E_a\) average over the \(N\) multiples. For each prime \(p\in{\cal B}_i\) let \(H_p\) indicate that it selects a shift in \(J_i\), write \(M_i=\sum_{p\in{\cal B}_i}H_p\), and define
\[
 b_p=\frac1{t\mu_i},\qquad Y=\sum_{p}b_pH_p
       =\frac1t\sum_i\frac{M_i}{\mu_i},\qquad Z=Y-1 .
\]
Then \(b_p\ll t/r\), and the ratio in (1) is \(\mathbb E_a\prod_i(M_i/\mu_i)\). In the independent model, \(H_p\) are independent Bernoulli variables of means \(r_i/p\). Thus \(\mathbb E_*Y=1\) and \(\operatorname{Var}_*Y\ll t/r\). For any integer \(m\ge2\),
\[
  (\mathbb E_*|Z|^m)^{1/m}\ll\sqrt{mt/r}+mt/r .
\]
For example, for \(|z|\max b_p\le1\), the centered Bernoulli exponential moment and \(e^v-1-v=O(v^2)\) give \(\log\mathbb E_*e^{zZ}\ll z^2t/r\). Optimizing the two exponential tail bounds gives \(\Pr_*(|Z|>x)\le2\exp[-c\min(x^2r/t,xr/t)]\). Integration gives the stated moment estimate.

Let \(m\) be the largest even integer \(\le0.9u\). For a monomial in \(H_p\), retain its distinct primes. Its arithmetic expectation differs from its model expectation by at most the product of their \(r_{i(p)}\), divided by \(N\). Indeed \(n/Q\) runs over consecutive integers, and each permitted CRT class costs at most one rounding unit. Absolute expansion of \((Y-1)^m\), allowing repeated primes in the majorant, gives total discrepancy at most
\[
       \frac{(1+\sum_p b_p r_{i(p)})^m}{N}
       \le\frac{(CD)^m}{N}
       \le\exp(-(.1-o(1))uL) .
\]
Here \(b_pr_{i(p)}=1/(t\lambda_i)=O(1)\). In both cases \(mt/r=o(1)\), so evenness gives
\[
        \mathbb E_a |Z|^m
        \le (Cmt/r)^{m/2}+\exp(-(.1-o(1))uL).                           \tag{2}
\]

Every positive \(n-j\le 2X\) has at most \(Cu\) prime factors from the union of the blocks. Hence \(0\le Y\ll tu\) deterministically. Expand \((1+Z)^t\). The sum in absolute value of the expectations of its terms of degrees \(1\) through \(m-1\) is at most
\[
 (1+(\mathbb E_a|Z|^m)^{1/m})^t-1=o(1).
\]
Indeed \(t\sqrt{mt/r}=o(1)\), including the bound \(O(L^{-2\delta})\) in A. The rounding term in (2) has \(m\)-th root \(O(e^{-cL})\). The remaining terms have total absolute expectation at most
\[
     2^t(Ctu)^{t-m}
             \big((Cmt/r)^{m/2}+\exp(-(.1-o(1))uL)\big)=o(1).           \tag{3}
\]
In A the logarithm of the first factor \(2^t(Ctu)^{t-m}\) is at most \((.6(1-\delta)+o(1))u\log L\), while \((m/2)\log(r/(Cmt))=(.9(1+\delta)+o(1))u\log L\). In B these bounds are \((2+o(1))L\log L\) above and \((45+o(1))L\log L\) below, respectively. In each case \(uL\gg t\log L\). Thus \(\mathbb E_aY^t=1+o(1)\). The arithmetic-geometric mean inequality gives the corresponding upper bound for the mixed product in (1).

For the lower bound put \(\epsilon_i=M_i/\mu_i-1\). Model independence and \(\operatorname{Var}_*M_i\le\mu_i\) give \(\mathbb E_*\sum_i\epsilon_i^2\ll t^3/r\) and \(\mathbb E_*(\sum_i\epsilon_i)^2\ll t^3/r\). The same estimates hold arithmetically with an additive \(o(1)\). For each square the same degree-two CRT expansion costs at most \(N^{-1}(1+CD)^2\) times a power of \(t\), also after summing \(i\). For the second expression use \(\sum_i\epsilon_i=tZ\). Thus both \(\sum_i\epsilon_i\) and \(\sum_i\epsilon_i^2\) tend to zero in probability. With probability tending to one every \(|\epsilon_i|\le1/2\), and
\[
 \log\prod_i(1+\epsilon_i)=\sum_i\epsilon_i+O(\sum_i\epsilon_i^2)=o_{\mathbb P}(1).
\]
Nonnegativity implies the lower bound in (1). This also proves that the product has its predicted size at a proportion tending to one of the trial locations.

### The occupied CRT moduli

Give each \(q\) the probability \(w_q=\pi_q/\prod_i\mu_i=\prod_i(p_i\lambda_i)^{-1}\). Let \(\omega\) be the weight of moduli with a representative \(\max J_i<n\le2X\), allowing every \(n\) whether or not \(Q\mid n\). There are at most \(Cru\) relevant primes in the numbers \(n-j\) for a single \(n\), hence at most \((Cru)^t\) possible moduli, even if ordering is dropped. Each modulus has weight at most \((Ct)^t e^{-.9tL}\). Therefore
\[
              \omega\le 2X(Crut)^t e^{-.9tL}.                            \tag{4}
\]
In A, \(t\log(Crut)=o(uL)\). In B, \(t\log(Crut)=O(L^{1+\delta}\log L)=o(L^2)\). Substitution gives the two bounds in the theorem. If \(V_q=(N_q/N)/\pi_q\), (1) and (4) also give
\[
 \mathbb E_w V_q=1+o(1),\qquad
 \mathbb E_w|V_q-1|=2+o(1),\qquad
 \mathbb E_w V_q^2\ge(1-o(1))/\omega .
\]
For the middle identity use \(|V-1|=V+1-2\min(V,1)\) and \(\mathbb E_w\min(V,1)\le\omega\). The last inequality is Cauchy–Schwarz. Thus the aggregate signed CRT count can be correct even when almost all of the weighted moduli have no admissible representative anywhere at the permitted height. The calculation quantifies the loss in taking absolute values before averaging.

The averaging in (1) uses one prime per shift block, permits every shift in that block, and gives a product of many concentrated linear counts. The full divisor criterion fixes an individual threshold at each shift and requires all shifts to pass. Equation (1) supplies no lower bound for that event. [The obstructions for individual shifts](README.md)

## Cancellation in the original square interval

There is also an unconditional signed asymptotic **inside the actual witness interval**. Take integer \(D\to\infty\), \(L=\log D\), all \(N=2D+1\) integers in \([D^2,(D+1)^2)\), and the first \(r=\lfloor D^{1/8}\rfloor\) shifts. Set
\[
        t=\left\lfloor\frac{L}{20\log L}\right\rfloor,\qquad
        {\cal B}_i=\{D^{1/4+(i-1)/(8t)}<p\le D^{1/4+i/(8t)}\}.
\]
Use the ordered shift blocks and the definitions \(N_q,\pi_q,\mu_i\) above. Then
\[
     \sum_q \frac{N_q}{2D+1}=(1+o(1))\prod_i\mu_i,\qquad
     \log q\ge (1/80-o(1))\,\frac{L^2}{\log L}\quad\hbox{for every }q.    \tag{5}
\]
Moreover, the product \(\prod_i(M_i/\mu_i)\) tends to one in probability on these very integers. The fraction of the model weight supported on moduli admitting any representative in the larger range \(r<n<(D+1)^2\) is at most \(\exp(-(1/160-o(1))L^2/\log L)\).

Here is a degree-two proof. Again \(\lambda_i\asymp1/t\), and the model gives \(\mathbb E_*Z=0,\ \mathbb E_*Z^2\ll t/r\). All prime factors are at most \(D^{3/8}\). The linear and quadratic CRT discrepancies are respectively \(O(D^{3/8}/N)\) and \(O(D^{3/4}/N)\), by the coefficient count used in (2). Hence
\[
        |\mathbb E_a Z|\ll D^{-5/8},\qquad
        \mathbb E_a Z^2\ll tD^{-1/8}+D^{-1/4}.
\]
Since \(1\le n-j<(D+1)^2\), each integer \(n-j\) has at most nine prime factors exceeding \(D^{1/4}\), counted with multiplicity, for large \(D\). Thus \(|Z|\le Ct\). The terms of degree at least two in the expansion of \(Y^t=(1+Z)^t\) have total absolute expectation at most \(2^t(Ct)^{t-2}\mathbb E_a Z^2=o(1)\). Indeed \(t\log(Ct)=(1/20+o(1))L\), while \(tD^{-1/8}+D^{-1/4}=\exp(-(1/8-o(1))L)\). The first-degree contribution is \(o(1)\) as well. This proves the upper bound in (5) by arithmetic-geometric mean.

The same quadratic expansion used for the lower bound in (1) gives
\[
 \mathbb E_a\sum_i\epsilon_i^2+\mathbb E_a\left(\sum_i\epsilon_i\right)^2
 \ll t^3/r+t^{O(1)}D^{-1/4}=o(1).
\]
This proves convergence of the normalized product in probability and the lower bound in (5). For the support assertion, each allowed \(n\) has at most \(9r\) relevant prime factors across its \(r\) positive sources, and each individual modulus weighs at most \((Ct)^tD^{-t/4}\). Summing even over all \(n<(D+1)^2\) gives \((D+1)^2(Crt)^tD^{-t/4}\). Its logarithm is at most \(-(1/8-o(1))tL\), as claimed. As before the relative mean absolute modulus-by-modulus discrepancy tends to two.

A version with fewer shifts gives positive locations at still larger rank. With the same square interval and prime range, take \(r=\lfloor L^4\rfloor\) and \(t=\lceil L\rceil\). The last quadratic estimate remains \(o(1)\), so at a proportion \(1-o(1)\) of the square interval the normalized product tends to one in probability. In particular every block has a hit there, with all combined moduli exceeding \(\exp(L^2/4)\). This argument gives a lower bound \(1-o(1)\) for the normalized first moment in this version. The control of its upper tail in the proof of (5) uses the larger shift range.

A finite check at \(D=10{,}000\) used four prime blocks and six shifts per block on the full square interval. Direct enumeration and reconstruction of the CRT roots agreed separately for all 720 moduli. They gave 48 total incidences against a model mean of 43.45716206. The finite parameters illustrate the counting identity and the interval placement. [Exact enumeration](check.py), [output](check.txt)

In either version, a hit is one prime dividing one of several shifts in a prescribed block. A candidate for problem 647 is decided by upper bounds on the entire divisor count at every individual shift. No implication from these localized hits to the candidate property has been established.
