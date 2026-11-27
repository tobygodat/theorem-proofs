# A power cutoff at all fourteen compulsory shifts on the improved all-shift family

For every sufficiently large \(X\), set \(V=\log X\), \(D=\lfloor\exp(V^{10/19})\rfloor\), and \(z=X^{1/110}\). For each fixed \(\epsilon>0\) there are \(X^{1-o(1)}\) integers \(X<n\le 2X\) on the shift-120 branch that satisfy the following simultaneously.

1. At all fourteen compulsory shifts \(j\in J=\{1,2,3,4,5,6,8,9,10,12,18,20,24,120\}\), the cofactor \((n-j)/A(j)\) is \(z\)-rough. Thus the **complete** divisor test \(2B_{\lfloor z\rfloor}(n-j)\le j+2\) holds at all fourteen.
2. Every shift in the interval starting at \(\lceil\log X\rceil\) and containing \(\lfloor(\log X)^{0.46}\rfloor\) consecutive labels satisfies \(4\tau(n-k)\le k+2\).
3. The same genuine inequality holds at every \(V^{\alpha+\epsilon}<k<n\), where \(\alpha=\inf_{s>1}(2^s-1)/(s-1)=2.988206\ldots\).
4. Every shift satisfies \(c_k\tau((n-k)_{\le D})\le k+2\), with coefficients 2 on \(J\) and 4 elsewhere.

The power cutoff is explicit. The argument uses ordinary integers, so primality of the first cofactor is a separate issue. The [prime construction](power-window.md) gives a genuine prime first cofactor and a larger cutoff at the second one with different parameters.

## Adding the specified window to the multiscale sieve

Use the [multiscale proof](multiscale.md) at \(\beta_0=1.89\), \(c=0.89\), \(s=3/2\), mesh \(1/2000\), and \(\epsilon_0=1/10000\). Sum \(k^{-s+o(1)}\) from the lower endpoint of each bin \((H_{i+1},H_i]\). The largest exponent in the sum of violation probabilities is at most
\[
 (1-s)(\beta_0-1/2000)+(2^{3/2}-1)+s\epsilon_0+o(1)
 <0.884+o(1).
\]
The last bit of rounding can also be seen from the exact rational upper bound \(2762/3125=0.88384\), using \(\sqrt2<1.41422\). On each internal bin the expression increases with the lower endpoint, and is maximized when the residual coefficient reaches 1 at that first lower endpoint. Thus \(\rho'=0.886\) and \(\gamma=0.888\) work. These choices satisfy \(1+\gamma<\beta_0<19/10\).

Put the specified window \(S\) among the forbidden labels in **every** prime block \(E_i\), along with the original \(1,\ldots,H_i\). Its length is \(o(H_m)\) since \((10/19)0.89>0.46\). Increase \(w\) to \(4H_1+64\). The choice \(K=L^a\) with \(a\) large contains the whole window. At primes where labels coincide count the distinct forbidden classes. Their number is at most \(H_i+|S|\le2H_i\), and is less than \(p/2\). The product comparison, separate ranks and exponent estimates for the [multiscale construction](multiscale.md) therefore apply. At \(p>2K\) all the newly excluded labels are among the first \(K\), so at least \(p-K\) classes remain available even after conditioning on \(E,F\) and the other rows. Each \(k\in S\), as well as each \(j\in J\), has smooth part exactly \(g_k\) on \(E\), with \(g_j=A(j)\) on \(J\). Choose the fixed \(a\) sufficiently large, and then the fixed middle-prime moment sufficiently high, that the relative loss from the all-shift smooth test inside \(EF\) is \(O(V^{-20})+o(e^{-\Gamma}/P_F)\). This follows from the explicit \(L^{3-a+o(1)}\) and \(L^{a-\epsilon_0t}\) estimates.

## External level on ordinary integers

For every fixed \(\sigma<1\), \(l\ge1\), and every optional additional bounded single-label test \(G_k\) on capped rows, uniformly in \(k\le T\) the comparison is
\[
 \sum_{d\le X^\sigma,\ P^-(d)>D}\tau_l(d)\max_{b\bmod d}
 \left|\mathbb E_X[\mathbf1_{EF}G_k\mathbf1_{n=b\bmod d}]
  -\frac{b_E\mathbb E_*[\mathbf1_FG_k\mid E]}{d}\right|
       =o(b_Ee^{-4\Gamma}).                                        \tag{1}
\]
Take \(G_k=1\) when there is no extra label. To prove this, keep the external residue next to each of the mutually coprime specified mark classes throughout (7)–(11) of the multiscale proof. It changes the main terms by precisely \(1/d\), and each unnormalized rounding error on the base progression remains \(O(Q_0/X)\). After summing (8), (9), the outer rank and the external \(d\)-sum, rounding contributes \(X^{-1+\sigma+o(1)}\). Here \(\sum_{d\le X^\sigma}\tau_l(d)=X^{\sigma+o(1)}\). The model errors cost only \(\sum\tau_l(d)/d\ll_l V^{O_l(1)}\). Adjust the fixed constants in the ranks. This proves (1), including nonsquarefree external moduli.

## An explicit elementary sieve for fourteen residues

For every \(D<p\le z\) exclude \(n=j\bmod p\) for each \(j\in J\). The roots are distinct. Write \(W(z)=\prod_{D<p\le z}(1-14/p)\asymp (L/V)^{14}\) by Mertens' theorem. Divide this prime range into blocks
\[
 \max(D,z^{2^{-i-1}})<p\le z^{2^{-i}},\qquad i=0,1,\ldots .
\]
End with the last nonempty interval. Each block's expected number of hits is at most \(14(\log2+o(1))<10\) uniformly, and its avoidance probability is greater than \(e^{-11}\), since its least prime exceeds \(D\to\infty\). In each block use adjacent Bonferroni upper/lower polynomials through ranks \(50+2i,51+2i\). Their model gap relative to its avoidance probability is at most
\[
 e^{11}\left(\frac{10e}{51+2i}\right)^{51+2i}.
\]
The sum over all \(i\ge0\) is below \(10^{-7}\), using \(10e/51<0.54\). The product upper/lower inequality from the multiscale proof gives a lower main term at least \(0.99W(z)\). The product upper gives at most \(1.01W(z)\). All combined moduli satisfy
\[
 q\le z^{\sum_{i\ge0}(51+2i)2^{-i}}=z^{106}=X^{106/110}.
\]
A given squarefree \(q\) selects the prime subsets in its blocks uniquely. Each yields at most \(14^{\omega(q)}=\tau_{14}(q)\) choices of residues. The possible summands in the product lower inequality add at most \(O(\log V)\) since there are that many blocks. Hence (1) compares these polynomial sums with total error \(o(b_Ee^{-3\Gamma})\). The resulting population is at least \(0.98b_EP_FW(z)\) in base-progression probability for large \(X\). The relative smooth-test losses above are \(o(W(z))\). At \(j\in J\), every divisor of \(n-j\) at most \(z\) divides \(g_j=A(j)\), proving claim 1.

## The full divisor count in the prescribed interval and the far tail

For fixed \(s>0\) put \(h_s=\tau^s*\mu\). At \(p^e\parallel v\) the mean exponent deficit of a random divisor weighted by \(h_s(d)/\tau(v)^s\) is \(\sum_{j=1}^e(j/(e+1))^s\ge 2^{-s-1}e\), by retaining the upper half. As in the multiscale proof there is a fixed \(\xi_s>0\) such that, uniformly for \(v\le2X\),
\[
         \tau(v)^s\ll_s \sum_{d\mid v,\ d\le X^{1-\xi_s}}h_s(d).   \tag{2}
\]
We apply this to the external part \(v=(n-k)_{>D}\). For \(k\le T\) define the bounded test on capped smooth valuations
\[
    G_k=\min(1,(4\tau_{\rm cap}(n-k)/(k+2))^s).
\]
After removing cap overflows, an actual failure is bounded above by \(G_k\tau(v)^s\). The absolute loss for any overflow is \(o(b_Ee^{-\Gamma})\) by the original comparison, and is counted separately.

To retain the fourteen-root density when upper bounding this failure, sieve the fourteen roots only to \(z'=X^\eta\), with fixed \(0<\eta<\min(1/110,\xi_s/212)\). For each selected \(d\) with \(n=k\bmod d\), omit all sifting primes dividing \(d\). This only increases the upper bound. Its product is \(\ll_s W(z)\) uniformly, since \(\prod_{p\mid d}(1-14/p)^{-1}=1+o(1)\) when \(P^-(d)>D\), and \(W(z')/W(z)=O_\eta(1)\). Use the elementary product upper sieve above, now supported on \(q\le X^{106\eta}\), so \(dq\le X^{1-\xi_s/2}\) and \((d,q)=1\). At fixed \(dq\) its total absolute multiplicity is bounded by a fixed divisor function because there are at most \(\tau(dq)\) choices of \(d,q\), at most \(14^{\omega(q)}\) root assignments, and \(h_s(d)\) is bounded by \(\tau_l(d)\) for fixed sufficiently large integral \(l=l(s)\). For the last assertion, at each prime use \((j+1)^s\le\binom{j+l-1}{l-1}\), valid for example for integral \(l\ge2^{\lceil s\rceil}\) by \(\tau^{\lceil s\rceil}\le\tau_{2^{\lceil s\rceil}}\). Enlarging \(l\) absorbs products of divisor-function weights. Thus (1) applies jointly. The arithmetic failure cost at this label is at most
\[
  O_s\!\left(b_EP_FW(z)\,\mathbb E_*[G_k\mid EF](V/L)^{2^s-1}\right)
       +o(b_Ee^{-3\Gamma}).                                         \tag{3}
\]
Here the external Euler product follows from \(h_s(p)=2^s-1\), the bounded prime-power tails, and \(\sum_{D<p\le2X}1/p=\log(V/L)+O(1)\).

For \(k\in S\), the smooth part equals \(g_k\), with \(\tau(g_k)=V^{o(1)}\). Taking \(s=3/2\) in (3), each failure costs at most a fraction
\[
 V^{-3/2+(9/19)(2^{3/2}-1)+o(1)}=V^{-0.6339\ldots+o(1)}
\]
of \(b_EP_FW(z)\) plus the exponential error. Summing the \(V^{0.46}\) positions proves claim 2.

For other \(k\le T\), the conditional smooth divisor moment is \(\ll_s k^{o(1)} L^{2^s-1}\) for \(k\to\infty\), uniformly in \(X\). At the primes above \(2K\) this follows from the \(p-K\) unused classes after conditioning on all other rows. Multiply the local geometric moment bounds. The middle rows contribute bounded moments and the fixed base valuations and free lifts contribute \(k^{o(1)}\) as in the multiscale proof. Therefore summing (3) at \(k>V^b\) gives relative loss
\[
       O_s\!\left(V^{2^s-1+b(1-s)+o(1)}\right)+o(1).
\]
For any \(b>\alpha\) choose \(s>1\) making the exponent negative. At \(k>T\) the multiscale far-tail argument already gives total absolute cost \(b_Ee^{-\Gamma+o(\Gamma)}\), still negligible compared with the lower sieve. This proves claims 3 and 4 on the same integers.

The elementary constants and finite congruence comparisons can be checked by running the [verification script](verify.py). [Recorded values](checks.json)
