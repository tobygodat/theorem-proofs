# Violations at the remaining shifts when several cofactors are prime

Write \(V=\log X\), \(H=\lfloor V^2\rfloor\), and let \(I\) be any interval of \(X\) consecutive integers. Take \(1\le W\le H\), a set \(S\subseteq[1,W]\) of \(J\ge1\) shifts, and a residue \(a\bmod M\), where \(M\le X^{1/8}\) has all its prime factors at most \(W\). We count \(n\in I\), \(n>H\), that satisfy
\[
 n\equiv a\pmod M,\qquad p\nmid \prod_{s\in S}(n-s)\quad(W<p\le X^{1/16},\ p\text{ prime}).                         \tag{1}
\]
Write \(N_{\bar S}(n)\) for the number of \(1\le k\le H\) outside \(S\) for which \(\tau(n-k)>k+2\). There are absolute positive constants \(c_i,C\) such that, uniformly when
\[
 \sqrt V\le L\le c_1 V,\qquad 1\le J\le c_2 V/L,
\]
the number of endpoints satisfying (1) and \(N_{\bar S}(n)\le c_3 L\) is
\[
 \ll \frac{X}{M}\left(\frac{CJ\log(2W)}{V}\right)^J
       \exp(-c_4 V/L).                                                       \tag{2}
\]
Thus the saving from the other shifts persists after imposing the prime conditions. For fixed \(W,J,M\) and \(L=\sqrt V\), (2) has size \(O_{W,J,M}(X(\log X)^{-J}e^{-c_4\sqrt{\log X}})\). It applies in particular to each of the fixed fourteen compulsory prime patterns in \((X,2X]\) for large \(X\). A prime cofactor exceeding \(X^{1/16}\), with the remaining factor supported on primes at most \(W\), implies (1) at that shift. [Prime-cofactor derivation](../prime-branches/obstruction.md)

## Comparing simultaneous divisor certificates

Use the small-prime partition and the certificates \(J_k\) of [equation (6)](stopped-transfer.md#from-the-square-root-bound-up-to-logarithmically-many-violations). In a small-prime class modulo \(M^*=\operatorname{lcm}(M,\prod_{p\le z_1}p)\) the high primes \(H<p\le z=e^L\) supply certificates at shifts \(k\notin S\). The certificate at \(k\) names the first \(t_k\) distinct hit primes, with their product at most \(e^{bL}\), where \(b\) is absolute. These certificates imply genuine violations. Dropping the \(J\) labels in \(S\) costs at most \(J\) in their total model expectation. Taking \(c_2\) small, the remaining expectation is still at least \(c_5 L\) since \(V/L\le L\).

Let \(E\) specify that the high primes avoid all \(J\) distinguished shifts. In the independent-prime model it has probability \(P_E=\prod_{H<p\le z}(1-J/p)\). Conditional on \(E\), each prime independently chooses uniformly among its remaining \(p-J\) residues. For each other shift its hit probability increases from \(1/p\) to \(1/(p-J)\), so its increasing certificate event has at least its former probability. The indicators on different shifts are still negatively associated. Indeed for each prime at most one label can be selected, different primes are independent, and the increasing functions defining distinct labels use disjoint collections of these indicators. In each small-prime class choose a segment in the ordered complement of \(S\) with conditional mean \(\lambda\) between \(c_5L/2\) and \(c_5L/2+1\).

Take an even rank \(R\asymp\theta V/L\) at least four. Choose \(\theta\) small and then \(c_1,c_2\) sufficiently small that \(J\le R\) and rounding \(R\) changes it by at most a constant factor. For an intersection of at most \(R+1\) certificates split the event into the exact first-hit specifications of the cited proof, now also imposing \(E\). A named prime already avoids the \(J\) special shifts. An unnamed prime must miss at most \(J+R+1\) residues. For each specification the model main term is exactly \(P_E\) times its conditional mass. The absolute count of all Chinese remainder terms, summed over participating lists, specifications and sieve polynomials, is bounded by \(\exp(C_6(R+J+1)L)\). To obtain this bound, the named modulus is at most \(e^{b(R+1)L}\), and the sieve ranks in the blocks \(L/2^{i+1}<\log p\le L/2^i\) are \(O_A(R+J+i+1)\). The two adjacent ranks give relative model error \(O(e^{-AR})\) for any fixed \(A\) with a corresponding \(C_6\). The primes in this comparison exceed \(H\). [Detailed count of specifications](stopped-transfer.md#from-the-square-root-bound-up-to-logarithmically-many-violations)

## Sifting the remaining primes

Discard the small-prime classes which hit \(S\) at a prime in \((W,z_1]\). This leaves exactly the fraction \(\prod_{W<p\le z_1}(1-J/p)\) if \(W<z_1\), and all classes otherwise. For primes in \((\max(W,z_1),H]\) and \((z,X^{1/16}]\) use a Selberg upper sieve with level parameter \(D_s=X^{1/16}\). Its nonnegative square weight \(\Phi\) is one on (1). Its model expectation is \(1/G\), where
\[
 G=\sum_{d\le D_s}\mu^2(d)\prod_{p\mid d}\frac{J}{p-J}
\]
with the sum supported on the two sifting ranges and including \(d=1\). The local density is \(J/p\) since \(p>W\). The two prime sets are disjoint from the high-prime certificates and their congruences are coprime to \(M^*\). [Selberg square weight and coefficients](correlation/README.md#part-2-disjoint-prime-selberg-sieve-coupled-with-early-exclusion--middle-window-taylor-bonferroni)

Put \(Z=X^{1/32}\). Restrict the first-range part of \(d\) to be at most \(Z\). This retains at least half its Euler product. Under the normalized product weights the expected log of that part is \(\sum_{p\le H}(J/p)\log p\ll J\log H=o(V)\). For the second-range part,
\[
 \sum_{d\le Z,\,P^-(d)>z}\mu^2(d)\prod_{p\mid d}\frac{J}{p-J}
 \ \ge\left(\sum_{q\le Z^{1/J},\,P^-(q)>z}\frac{\mu^2(q)}q\right)^J
 \ \ge\left(\frac{c_7 V}{JL}\right)^J .
\]
For the first inequality assign the \(J\) squarefree factors to their squarefree union. A prime used in any nonempty set of positions has total coefficient \((1+1/p)^J-1\le J/(p-J)\), and the union divides their product. For the second inequality take \(T=Z^{1/J}\). If \(T\le z^4\) the term \(q=1\) suffices after choosing \(c_7\) small. Otherwise use the normalized weights \(1/q\) over products of primes in \((z,T^{1/4}]\). Mertens' product estimate gives total mass \(\gg\log T/\log z\). Their mean log product is at most \(\sum_{p\le T^{1/4}}\log p/p\le(1/4+o(1))\log T\), so a fixed fraction has product at most \(T\). Both parts together fit within \(D_s=Z^2\).

Multiply the upper and lower high-prime comparison polynomials by \(\Phi\) before taking expectations. This preserves both inequalities. The disjoint prime sets factor in the model. The absolute sum of the extra congruence terms from \(\Phi\) is at most \(D_s^2(1+\log D_s)^{2J}=X^{1/8+o(1)}\). Indeed its standard sieve coefficients have absolute value at most one and \(J^{\omega(d)}\le\tau_J(d)\), where \(\tau_J\) counts ordered products of \(J\) positive integers. Together with \(M^*\le X^{1/8+o(1)}\), the total normalized rounding error is \(O(e^{-c_8 V})\) on taking \(\theta\) small. The relative errors retain the factor \(P_E/G\).

Finally thin each certificate by \(u=R/(B\lambda)\) with a fixed large \(B\). The even Bonferroni polynomial bounds the product \(\prod_k(1-uJ_k)\) above. Its conditional-model relative comparison errors contribute at most \(O(e^{-AR+u\lambda})\) after factoring out \(P_E/G\), by negative association. Its omitted model term is at most \((eu\lambda/(R+1))^{R+1}\), whereas the exact conditional expectation is at most \(e^{-u\lambda}\). On \(N_{\bar S}\le\lambda/4\) the product is at least \(e^{-u\lambda/2}\). This gives the factor \(e^{-cR}\) with a remaining additive \(e^{-c_8 V+O(R)}\). The product of all no-hit factors for \(W<p\le z\) is at most \((C\log(2W)/L)^J\) by Mertens' estimate. This proves (2) after summation over base classes. The additive rounding term is negligible even at the largest \(J\), since \(J\log V+R=o(V)\).

## Shifts selected after observing the integer

If at least \(J\) shifts among the first \(T\le W\) have no prime divisor in \((W,X^{1/16}]\) and the endpoint has at most \(c_3L\) genuine failures, summing (2) over the \(\binom TJ\) possible subsets gives
\[
 \ll \frac XM\left(\frac{C' T\log(2W)}{V}\right)^J e^{-c_4V/L}.
\]
For example, with \(W=T=\lfloor V^{1-\xi}\rfloor\), \(0<\xi<1/2\), and \(J=\lfloor c_2\sqrt V/2\rfloor\), this is \((X/M)\exp(-c_{\xi}\sqrt V\log V)\) at \(L=\sqrt V\). Applying it to every candidate would require proving that many rough cofactors occur at these shifts. The existing fourteen-, sixteen- and seventeen-prime conditions have fixed counts. [Finite structural conditions](construct/LOCAL_CLASSES.md)

An unconditional consequence for actual prime endpoints uses \(S=\{1\}\). Fix \(M,a\) with \(\gcd(a-1,M)=1\), and take fixed \(W\) large enough to contain the prime factors of \(M\). For every positive \(\varepsilon_X\to0\), a proportion tending to one of the \(X<n\le2X\) with \(n\equiv a\pmod M\) and \(n-1\) prime have more than \(\varepsilon_X\log X\) violations at \(2\le k\le H\). Indeed choose \(L=\max(\sqrt V,\varepsilon_X V/c_3)\) in (2). The prime number theorem in this fixed progression gives \((1+o(1))X/(\varphi(M)V)\) such prime endpoints before imposing the violation count. Thus their exceptional proportion is \(O_{M,W}(e^{-c_4 V/L})=o(1)\).

An exact check compares every residue modulo \(7\cdot11\cdot13\cdot17\) with the conditioned model, then multiplies by a nonconstant sieve square on the disjoint prime 19. Three choices of protected shifts also check the signed truncations and joint-event bounds. [Finite verifier](check-prime-conditioned.py)
