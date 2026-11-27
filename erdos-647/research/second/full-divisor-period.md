# The complete divisor count in one period and at its square root

For an integer \(D\ge 2\), let \(P_D=\operatorname{lcm}(1,\ldots,D)\) and count **all** the small positive divisors by
\[
 B_D(t)=\sum_{d\le D}\mathbf1_{d\mid t},\qquad
 C_D(t)=2B_D(t)-\mathbf1_{t\equiv D^2\pmod{P_D}}.
\]
Let \(S(D)\) consist of the classes \(r\bmod P_D\) satisfying \(C_D(r-k)\le k+2\) for every positive integer \(k\). Only \(k<2D-2\) need testing. Set \(s(D)=\min\{r>0:r\bmod P_D\in S(D)\}\). Zero belongs to the set because \(2\tau(k)\le k+2\) for all positive \(k\), by pairing the bound of \(\lfloor k/2\rfloor\) proper divisors with the divisor \(k\).

## The exact arithmetic criterion

For \(D\ge1024\) and \(D^2\le n<(D+1)^2\),
\[
 n\in S(D)\quad\Longleftrightarrow\quad
 \tau(n-k)\le k+2\quad(1\le k<n).                                      \tag{1}
\]
In fact **every** positive member of \(S(D)\) below \((D+1)^2\) is an actual witness above 24. Thus \(s(D)<(D+1)^2\) for any one such \(D\) would solve Erdős–Selfridge #647.

To prove sufficiency, each \(0<m<(D+1)^2\) has \(\lfloor\sqrt m\rfloor\le D\). Divisor pairing gives \(\tau(m)\le 2B_D(m)\), with \(\tau(D^2)=2B_D(D^2)-1\). Throughout this range the subtracted residue occurs only at \(D^2\), since \(P_D\ge D(D-1)(D-2)/2>(D+1)^2\). If \(1\le n<2D-2\), taking \(k=n\) gives \(C_D(0)=2D>k+2\). Thus members in the stated range automatically exceed 24.

For necessity, the elementary bound \(\tau(m)<4m^{1/3}\) follows by multiplying the local maxima of \((a+1)^3/p^a\). The only maxima exceeding one are \(8,3,8/5,8/7\) at \(p=2,3,5,7\). Put \(J=8(D+1)^{2/3}<D\) for \(D\ge1024\). When \(1\le k\le J\) the integer \(m=n-k\) lies strictly between \(D^2-D\) and \((D+1)^2\). For \(m<D^2\) in this interval, \(D\nmid m\) and \(\lfloor\sqrt m\rfloor=D-1\). For \(m>D^2\), its integer square root is \(D\). The only square is \(D^2\). Consequently \(C_D(m)=\tau(m)\) throughout. For \(J<k<n\), \(C_D(m)\le2\tau(m)<J<k\). For \(k\ge n\), \(C_D(n-k)\le2D<k+2\). This proves (1).

A lower bound \(s(D)\ge 2D-2\) follows from the test at zero. In particular, any theorem placing \(s(D)<(D+1)^2\) at infinitely many unbounded \(D\) would imply infinitely many Sophie Germain primes. Indeed for large witnesses the shifts 1 and 2 give \(n-1=2p+1\) and \(n-2=2p\) with \(p\) prime. One quick proof uses the known \(8\mid n\). Then \(n-1\equiv7\pmod8\) has at most three divisors and is no square, while \(n-2=2u\) with \(u\) odd and \(2\tau(u)\le4\). A single successful \(D\) only needs one such prime pair. [Tölö's divisibility theorem](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318)

## A full-period lower bound

Put \(b=2\log2\), \(c_0=2b-1-b\log b\), and \(\kappa=e^{-\gamma}c_0=0.74100159\ldots\). Then
\[
 \frac{|S(D)|}{P_D}\ \ge\ D^{-2\kappa-o(1)}.                             \tag{2}
\]
This holds even if the square correction is dropped. The constraint counts all divisors \(d\le D\) simultaneously. A single divisor \(d\) with a large value of \(\tau(d)\) is only one way to produce that count. The estimate averages over a period of length \(e^{(1+o(1))D}\). The first \((D+1)^2-1\) representatives in (1) have a prescribed location.

Write \(L=\log D, y=\lfloor L/(\log L)^2\rfloor, H=\lfloor L^{0.9}\rfloor, K=\lfloor L^4\rfloor, w=2K\). Draw a class uniformly modulo \(P_D\). Its coordinates at \(p^{e_p}\), \(e_p=\lfloor\log D/\log p\rfloor\), are independent. Condition on divisibility by
\[
 M=\prod_{p\le y}p^{1+\lfloor\log K/\log p\rfloor}.
\]
Its logarithm is \(O(y+\pi(y)\log K)=o(L)\). At \(k\le K\) the part at primes \(p\le y\) is exactly \(g_k=\prod_{p\le y}p^{v_p(k)}\).

For the primes \(y<p\le w\) also require that \(r\bmod p\\) miss \(1,\ldots,H\). This costs \(\exp(-O(H))\) by Mertens' theorem. Write \(T_k\) for the number of divisors of the middle-prime part of \(r-k\), capping valuations at \(e_p\). For \(k\le H\) we have \(T_k=1\). At every other \(k\), \(T_k\) is dominated by a common random variable \(T=\prod(1+V_p)\), with independent exponents and
\[
 \Pr(V_p\ge j)=\frac{1}{(p-H)p^{j-1}}\quad(1\le j\le e_p).
\]
Thus \(\mathbb ET^s=O_s(1)\) for every fixed \(s>0\), and \(\mathbb ET=(1+o(1))\log w/\log y\). This follows by multiplying the local expectations and using \(\sum_{p>y} H/p^2=o(1)\), via the prime number theorem or the fact \(H/y=o(1)\). With probability \(1-o(1)\) in the conditioned middle primes, every \(H<k\le K\) has \(T_k\le ((k+2)/\tau(g_k))^{1/10}\). Indeed \(\tau(k)=k^{o(1)}\) and a union bound using the 70th moment costs \(O(L^{4-6.3+o(1)})\).

For \(p>w\) a prime can hit at most one of the first \(K\) shifts. Its exact truncated valuation vector at those shifts can be obtained by first using independent exponents for each label, with
\[
 \Pr(\widetilde V_{p,k}\ge j)=\frac{1}{(p-K+1)p^{j-1}}\quad(1\le j\le e_p),
\]
and then conditioning on at most one nonzero label at each prime. The odds of a hit against no hit in that conditional row are \(1/(p-K)\), as for a uniform residue. The law of the positive valuation given a hit is unchanged. The conditioning event and any event of simultaneous upper bounds for divisors are decreasing on the product of these independent ordered variables. Harris's inequality bounds the probability of their intersection below by the product of their probabilities. The model before conditioning therefore supplies a lower bound for prefix survival. [Harris's original paper](https://doi.org/10.1017/S0305004100034241)

For a single label in the independent array let
\[
 U=\sum_{\substack{t\le D\\P^-(t)>w}}
       \prod_{p^a\parallel t}\mathbf1_{\widetilde V_p\ge a}.
\]
Include \(t=1\). For fixed middle data it suffices to require no large-prime hits for \(k\le H\), and \(2\tau(g_k)T_k U_k\le k+2\) for \(H<k\le K\). Indeed every small divisor separates into its three prime parts, with its large-prime part at most \(D\). These are decreasing requirements and the independent array gives independent events across labels. The early requirements cost \(\exp(-O(H\log L))=\exp(-o(L))\).

For later use, \(\mathbb E U^s\ll_s (L/\log w)^{2^s-1}\) for fixed \(s>0\), by replacing the truncated sum by the full product \(\prod_{p>w}(1+\widetilde V_p)\) and multiplying local moments. Also,
\[
 \mathbb E U\le (e^{-\gamma}+o(1))L/\log w.                              \tag{3}
\]
To see the sharper constant, the expectation weights each \(w\)-rough integer \(t\le D\) by \(t^{-1}\prod_{p\mid t}(1+c_p)\), with \(c_p=p/(p-K+1)-1\ge0\). Expanding over squarefree divisors of \(t\) multiplies the unweighted rough harmonic sum by at most \(\prod_{p>w}(1+c_p/p)=1+o(1)\), since \(\sum_{p>w} K/p^2\ll1/\log w\). The rough harmonic sum is \((1+o(1))L\prod_{p\le w}(1-1/p)\). For an elementary verification, truncate inclusion–exclusion over \(p\le w\) at adjacent orders \(h,h+1\) with \(h\asymp C\log\log w\). For integers up to \(t\ge e^{\sqrt L}\) the rounding error \(O(w^{h+2})\) is negligible and the normalized main-term gap is bounded by \((\sum_{p\le w}1/p)^{h+1}/(h+1)!\), which is \(o(1/\log w)\) for large constant \(C\). Partial summation gives the harmonic asymptotic. The initial range contributes only \(O(\sqrt L)=o(L/\log w)\). Mertens' product formula proves (3).

Write \(q_k(T_k)=\Pr(2\tau(g_k)T_k U>k+2)\). On the good middle data above, Markov's inequality with \(s=1/5\) gives \(q_k(T_k)=o(1)\) uniformly for \(H<k\le K\), since \(2^{1/5}-1<0.9^2/5\). Averaging their sum with the dominating \(T\), take \(T\) independent of \(U\) and put \(V=2TU\). The bound for this sum is
\[
 \mathbb E f_y(V),\qquad f_y(v)=\#\{k\le K:v\tau(g_k)>k+2\}.
\]
For \(v=y^u\) in a fixed compact neighborhood of \(b\) inside \((1,2)\), \(f_y(v)/(v\log y)=2u-1-u\log u+o(1)\) uniformly. The proof counts \(k/\tau(k)\le v\) and subtracts the effect of its one possible prime factor above \(y\). The cutoff \(K=L^4\) exceeds every relevant \(k\le y^{u+o(1)}\) in this range. For all \(v\), \(f_y(v)/v\le\sum_{k\le K}\tau(k)/k\ll(\log K)^2\). [Derivation, equation (5)](arithmetic-mean.md)

For any fixed \(\varepsilon>0\), the contribution outside \(y^{b-\varepsilon}\le V\le y^{b+\varepsilon}\) to \(\mathbb E V\) is \(O_{\varepsilon}(L^{1-c_\varepsilon})\). Use the \(1+t\) and \(1-t\) moment bounds for \(V\) with a small fixed \(t>0\) and expand \(2^{1+t}-1=1+bt+O(t^2)\). Thus the discarded part of \(\mathbb E f_y(V)\) is \(o(L)\). Equations (3) and the bound on \(\mathbb E T\) give \(\mathbb EV\le(2e^{-\gamma}+o(1))L/\log y\). First restricting to the central range and then letting \(\varepsilon\downarrow0\) bounds the sum of failure probabilities by \((2\kappa+o(1))L\).

It remains to pay for the shifts above \(K\) on the same residues. Conditional on prefix success and any fixed good middle data, fix every large-prime coordinate except \(p\). All residues missing the first \(K\) labels modulo \(p\) are allowed whenever any residue is allowed, by monotonicity. At most \(p^{e_p-j}\) residues hit a given tail label modulo \(p^j\). Its conditional probability is therefore at most \(1/((p-K)p^{j-1})\). Iterating these conditional bounds shows that the large-prime divisor count at a tail label has conditional second moment \(O((L/\log w)^3)\). The free lifts at \(p\le y\) are independent of the prefix. Only primes with \(p^{1+\lfloor\log K/\log p\rfloor}\mid k\) can have a free valuation, and there are at most \(\log k/\log K\) such primes. Each additional geometric valuation costs a bounded factor in the second moment, giving \(O(\tau(k)^2 k^{o(1)})\) uniformly, with the exponent tending to zero as \(K\to\infty\).

Pointwise in the middle data, the conditional expected number of tail failures is bounded by
\[
 R=C(L/\log w)^3\sum_{k>K}\tau(k)^2 T_k^2 k^{-2+o(1)} .
\]
Its mean under the original middle conditioning is \(O(L^{3}K^{-1+o(1)})=o(1)\), since \(\tau(k)^2\le d_4(k)\) and \(\mathbb ET_k^2=O(1)\). Intersect the good middle data with \(R\le1/2\) at a further cost \(1-o(1)\). On this set tail survival costs at most a factor two in the lower bound. For prefix survival the product over bulk labels is at least \(\exp(-(1+o(1))\sum q_k(T_k))\). Jensen's inequality on these middle data divides the upper bound on the mean of the nonnegative sum by at most \(1-o(1)\). Combining the factors proves (2).

The sufficient range in (1) contains only \(O(D^2)\) representatives of the entire period. A positive density of order \(D^{-1.483}\) in that period leaves the location of its first positive representative undetermined.
