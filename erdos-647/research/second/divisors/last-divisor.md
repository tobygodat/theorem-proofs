# A single fixed shift can require the last divisor

**Theorem, conditional on Schinzel's Hypothesis H.** There is a fixed positive even integer \(k_0>29\) such that, for every fixed \(K\ge k_0\), there are arbitrarily large \(n\) for which
\[
\begin{aligned}
 \tau(n-h)&\le h+2 &&(1\le h\le K,\ h\ne k_0),\\
 n-k_0&=Y^2,\qquad Y=\lfloor\sqrt n\rfloor,\qquad
 \tau(Y^2)=k_0+3,\\
 2H_{Y-1}(n-h)&\le h+2 &&(1\le h\le K).
\end{aligned}
\]
At \(h=k_0\) the last inequality is an equality. Accounting for the single central divisor produces a true violation by one. The fourteen actual mandatory prime cofactors are all present. The same \(k_0\) works for arbitrarily long prescribed windows. This gives no control of the shifts above the prescribed \(K\).

The arithmetic construction and the simultaneous local bounds for **all** shifts used below are unconditional. Only the final passage to simultaneous prime values at a finite number of polynomials uses Hypothesis H.

## Making the square row exceed its budget by one

Take a sufficiently large integer \(W\), to be specified by an absolute tail bound below. Let \(s_0=6^5\), and let \(L\) be the square of the least common multiple of \(1,\ldots,2W+4\), multiplied by \(6^{12}\). It is divisible by 726. Choose \(b\) coprime to \(L\) with \(s_0b\equiv27\bmod121\). This is possible by CRT. Since \(27^2\equiv3\equiv-360\bmod121\), and \(6\mid s_0\), the number \((s_0b)^2+360\) is divisible by \(726=6\cdot121\). Choose a positive integer \(a\) with
\[
 726a\equiv-(s_0b)^2-360\pmod L,\qquad k_0=726a+360>W .
\]
Choose a prime \(q>k_0+2W+4\) congruent to 1 modulo 4 and put \(s=s_0q^a\). For a prime \(P\nmid s\) we will use \(Y=sP\) and \(n=Y^2+k_0\). Then
\[
  \tau(Y^2)=3\cdot11^2(2a+1)=k_0+3.                                \tag{1}
\]

For every \(p\le W\) choose a \(p\)-adic unit \(x_p\) with \(k_0+s^2x_p^2=0\). Indeed \(-k_0\equiv(s_0b)^2\bmod L\). For odd \(p\) the valuations match after stripping \(p^{2v_p(s_0)}\), and the residual unit is a nonzero square modulo \(p\). At 2 the stripped unit is a square modulo 8. The usual square criteria in \(\mathbb Z_p\) prove the assertion, including at 2 and 3 by the extra factor \(6^{12}\) in \(L\). At \(q\), choose a unit \(x_q\) with \(x_q^2=-1\) and put \(c_q=k_0-s^2<0\).

## The local choices simultaneously protect every other shift

At primes \(p>W\), \(p\ne q\), choose independently and uniformly a residue \(r_p\) for which \(r_p-k_0\) is a nonzero square modulo \(p\) and
\[
                    r_p\notin\{1,\ldots,\lfloor p/4\rfloor\}.
\]
There are at least \((p-1)/2-\lfloor p/4\rfloor\ge p/5\) choices for large \(W\). Choose a uniform \(p\)-adic lift \(c_p\) above \(r_p\). This lift has the form \(c_p=k_0+s^2x_p^2\) with \(x_p\) a \(p\)-adic unit. At the first primes put \(c_p=0\), as constructed above, and retain \(c_q=k_0-s^2\). For every fixed \(h\ge1\) let
\[
              G(h)=\prod_p p^{v_p(c_p-h)} .
\]
Away from \(q\), primes \(p>\max(W,4h)\) cannot contribute. The chosen coordinates are almost surely different from \(h\) at every random prime, simultaneously for the countable set of \(h\)'s. The fixed centers are nonpositive. In particular the product is finite.

If \(h\le W/4\), then \(G(h)=h\). The large random primes cannot hit, and \(h\ne k_0\bmod q\). At any \(h\ne k_0\), the part from \(p\le W\) divides \(h\). The factor arising from \(q\) satisfies
\[
                      v_q(c_q-h)+1\ll\log(2h)                         \tag{2}
\]
with an absolute constant. To check this, a nonzero valuation forces \(h>k_0\), because \(q>k_0\). If \(v_q(h-k_0)<2a\) it equals \(v_q(h-k_0)\). Otherwise \(h-k_0\ge q^{2a}\), so \(h-c_q=h-k_0+s_0^2q^{2a}\le (1+s_0^2)h\). Here \(s_0=6^5\) is fixed.

At a random prime, \(\Pr(v_p(c_p-h)\ge j)\le5p^{-j}\). The identity \((v+1)^2=1+\sum_{j=1}^v(2j+1)\) therefore bounds the corresponding second moment by \(1+C/p\) for an absolute \(C\). Independence, (2), and the elementary upper bound for the sum of prime reciprocals give absolute \(B,C_1\) such that
\[
        \mathbb E\,\tau(G(h))^2\le C_1\tau(h)^2(\log(4h))^B
        \qquad(h\ne k_0).                                             \tag{3}
\]
The product in this estimate runs only to \(4h\) at the random primes. None of the constants depends on \(W,a,k_0,q\).

By Markov's inequality and the union bound, the probability of any hit \(4\tau(G(h))>h+2\) at \(h>W/4,\ h\ne k_0\), is bounded by
\[
              16C_1\sum_{h>W/4}\frac{\tau(h)^2(\log(4h))^B}{h^2}.
\]
This convergent tail tends to zero since \(\tau(h)=h^{o(1)}\). Choose \(W\) large enough to make the bound less than one, and fix a successful set of local coordinates. It has \(G(h)=h\) for \(h\le W/4\) and \(4\tau(G(h))\le h+2\) at **every** larger \(h\ne k_0\). Enlarging \(W\) to exceed 120 at the outset also puts the branch-16 mandatory shifts in the first group.

## Realizing any finite part of the fixed local solution

Fix \(K\ge k_0\). Use the finite set \(S\) of primes at most \(4K+4\), together with \(q\). For \(p\in S\), take \(e_p\ge v_p(L)\) large enough that a unit \(P\equiv x_p\bmod p^{e_p}\) fixes the exact valuation of \(k_0+s^2P^2-h\) for every \(1\le h\le K\), \(h\ne k_0\). The valuations are finite. The same condition fixes the valuations of both factors when \(h-k_0\) is a nonzero square, since their valuations sum to the valuation of the product. Use CRT to write \(P=P_0+Mt\), \(M=\prod_{p\in S}p^{e_p}\), in those classes. All possible prime factors of \(G(h)\) have been included.

For \(h\ne k_0\) with \(h-k_0\) not a square of an integer, the polynomial
\[
                 \frac{k_0+s^2P^2-h}{G(h)}
\]
is integral and irreducible over \(\mathbb Q\). Its numerator splits over \(\mathbb Q\) exactly when \(h-k_0\) is a rational square, hence an integer square. If \(h-k_0=b_h^2>0\), use the two linear factors \(sP-b_h\) and \(sP+b_h\), each divided by its prescribed \(S\)-part. Their prescribed parts multiply to \(G(h)\). Add the form \(P\) itself.

Every displayed normalized form takes unit values at each \(p\in S\), because its prescribed valuation has been removed exactly. At any prime outside \(S\), the leading coefficients are nonzero and the sum of the degrees is at most \(2K+1<p\). Thus the family is admissible, all forms are primitive, and their leading coefficients are positive. Remove identical normalized forms if necessary. Hypothesis H gives arbitrarily large positive \(t\) at which all values are prime. [Erdős's original use of the fixed-window hypothesis, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

For \(h\le W/4\) the quadratic does not split, since \(h<k_0\). It gives \(\tau(n-h)=2\tau(h)\le h+2\) for large \(t\). In particular the fourteen mandatory cofactors on the branch \(16\mid n\) are primes. At \(W/4<h\le K,\ h\ne k_0\) there are at most two extra prime factors, so \(\tau(n-h)\le4\tau(G(h))\le h+2\). At \(h=k_0\), use (1).

Finally, for large \(t\), \(Y=\lfloor\sqrt n\rfloor\) and \((Y-1)^2<n-h\) throughout the fixed window. Away from \(k_0\), pairing gives \(2H_{Y-1}(n-h)\le\tau(n-h)\). At \(k_0\), omitting the square root gives \(2H_{Y-1}(Y^2)=\tau(Y^2)-1=k_0+2\). Including it gives \(2H_Y(Y^2)=k_0+4\), and the corrected count is \(k_0+3\). Thus \(Y\) is precisely the first rejecting cutoff in the window.

**Unconditional all-shift corollary.** For this one fixed \(k_0\) and \(s\), every finite \(D\) has infinitely many endpoints \(n=(sP)^2+k_0\), with \(P\) prime, that pass the complete strong test at every positive shift through divisor cutoff \(D\), while the real violation at \(k_0\) requires the very last divisor. To see this, select \(P\) in the reduced CRT class of the \(x_p\) modulo the largest power of each \(p\le D\) at most \(D\). For \(h\ne k_0\) every divisor counted by \(H_D(n-h)\) then divides \(G(h)\). The low and high bounds on \(G(h)\) give \(2H_D(n-h)\le h+2\). At \(h=k_0\), choose \(P>D\) by Dirichlet. Then \(2H_D((sP)^2)\le2\tau(s^2)=2(k_0+3)/3\le k_0+2\). Shifts \(h>2D-3\) are automatic. This corollary needs no simultaneous primality conjecture.

For comparison, a separate construction uses the explicit nonmandatory shift 29, with a nonsquare target, and attains a bounded additive distance from the last divisor. A concrete unconditional square example has \(k=25704\) and \(360360\mid n\). [Constructions and numerical certificates](near-square.md)

## An unconditional strict square failure in every surviving residue class

Fix \(D\ge260\), put \(M=\operatorname{lcm}(1,\ldots,D)\), and let \(r\bmod M\) pass every strong periodic inequality at cutoff \(D\). Then **infinitely many positive \(n\equiv r\bmod M\)** have a genuine violation at a fixed shift \(k_r>D\) whose first detecting cutoff is exactly \(\lfloor\sqrt n\rfloor\). The shift can depend on the given residue class. The other shifts retain their prescribed success at level \(D\).

The finite forcing proof gives \(360360\mid r\), so \(6\mid r\) and \(11\mid r\). Also \(726\mid M\). Since \(r-360\equiv3\bmod11\) and 3 is a nonzero square modulo 11, it has a unit square root modulo 121. With \(s_0=6^5\), choose a unit \(b\bmod M\) such that \((s_0b)^2\equiv r-360\bmod121\). The same congruence holds modulo 6. Consequently one may choose \(a>0\) with
\[
           726a\equiv r-360-(s_0b)^2\pmod M,\qquad k_r=726a+360>D .
\]
Take a prime \(q>D\), set \(s=s_0q^a\), and let \(P\equiv bq^{-a}\bmod M\) run through sufficiently large primes, using Dirichlet. Then \(n=(sP)^2+k_r\equiv r\bmod M\) and \(\tau(n-k_r)=3\cdot121(2a+1)=k_r+3\). At \(Y=sP=\lfloor\sqrt n\rfloor\) the same divisor-pair count gives \(2H_{Y-1}(n-k_r)=k_r+2\). This proof applies to every strong class individually, including any class whose least representative is still unknown. [Forcing \(360360\) at level 260](joint.md) · [Earlier corrected-score tie construction](../square-shell/README.md)

## A fixed sequence in which every finite window can pass

The same local construction gives a positive version. For a sufficiently large fixed \(W\) take \(L=\operatorname{lcm}(1,\ldots,2W+4)^2\). **Every** fixed positive \(b>W\) with \(b\equiv-1\bmod L\) has the following property. Assuming Hypothesis H, for every fixed \(K\) there are arbitrarily large primes \(P\) such that \(n=P^2+b\) satisfies every genuine inequality through \(K\). Unconditionally, for every fixed \(D\) there are arbitrarily large primes \(P\) in this same sequence such that \(n\) satisfies the strong complete periodic test at every positive shift.

Indeed the low-prime center zero is locally possible since \(-b\) is a \(p\)-adic unit square at every \(p\le W\). Use \(s=1\), \(k_0=b\), omit the exceptional \(q\), and use exactly the independent nonzero-square choices above. Equations (2) and (3) now hold without any exceptional valuation. For \(h\ne b\), the resulting profile has \(G(h)=h\) when \(h\le W/4\) and \(4\tau(G(h))\le h+2\) otherwise. At \(h=b\), the genuine count is \(\tau(P^2)=3\). The same finite family of split and irreducible polynomials therefore proves the conditional conclusion, including any \(K\ge b\).

For the unconditional assertion, fix \(D\) and select the finitely many \(P\)-coordinates at \(p\le D\) so that all valuations needed for \(1\le h\le2D-3,\ h\ne b\) agree with the profile, up to the largest power relevant at \(D\). Dirichlet gives unbounded prime representatives \(P>D\) in the resulting reduced class. Every divisor counted by \(H_D(n-h)\) then divides \(G(h)\). At \(h=b\) only the divisor 1 of \(P^2\) is counted. Every \(h>2D-3\) is automatic. This supplies a fixed prime-square family for all cutoffs. The theorem gives no bound that puts \(P\) below \(D\).

The full infinite set of local coordinates cannot itself be an ordinary positive endpoint \(n\). At every sufficiently large \(p>4n\) the first-quarter condition excludes the residue \(n\). The construction takes different ordinary representatives of finite projections. Locating one such representative below the square-root threshold remains a separate arithmetic condition.
