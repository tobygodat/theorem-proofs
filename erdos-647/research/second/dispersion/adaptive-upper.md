# Allowing the selected shifts to have medium prime factors

Use \(V,H,L,W,S,J,M\) and \(N_{\bar S}\) from the [prime-conditioned theorem](../prime-conditioned.md). Write \(\nu_k(n)=\#\{W<p\le X^{1/16}:p\mid n-k\}\). For each fixed \(0<t<1\) put \(h=(1-t)J\). Under the original hypotheses the following soft version holds:
\[
 \sum_{\substack{n\in I,\ n>H,\ n\equiv a\bmod M\\N_{\bar S}(n)\le cL}}
 t^{\sum_{k\in S}\nu_k(n)}
 \ll \frac XM
     \left(\frac{C(1+h)\log(2W)}{V}\right)^h e^{-c'V/L}.                 \tag{1}
\]
In particular a candidate need not have \(J\) rough shifts for the extra counting saving to apply.

Independently at each prime, activate its \(J\) forbidden residues with probability \(1-t\). The expected avoidance indicator, for fixed \(n\), is the left-hand weight, since \(p>W\) can hit at most one shift. At high primes conditional on avoidance, the probability of selecting a specified outside shift is \(1/(p-h)\). The rows remain independent and at most one outside shift is marked per prime. Thus the certificate mean and negative association used in the original bound still hold. In the high-prime specification expansion one may first fix the coins. Every block estimate is uniform over their realizations, with at most \(J+R+1\) exclusions per prime. Averaging each resulting main term gives the joint prime-and-coin model. At small primes this gives \(1-h/p\) on averaging over the permitted base classes. At the remaining primes use the nonnegative Selberg square on the activated hits with weights optimized for \(g(p)=h/p\). The real-dimension denominator and the same absolute term count are given in the [audit](prime-conditioned-audit.md). The original thinned Bonferroni comparison therefore proves (1). The product of no-hit factors through \(z\) is bounded using \(\log(1-h/p)\le-h/p\) and Mertens; this also handles \(h<1\).

Take \(T=W=\lfloor V^{1-\xi}\rfloor,\ 0<\xi<1/2,\ L=\sqrt V,\ J=\lfloor c_0\sqrt V\rfloor\) with admissible \(c_0>0\). Set \(\gamma=\xi/(4\log(1/\xi))\). The number of actual candidates having **at least \(J\) shifts** \(k\le T\) with \(\nu_k(n)\le\gamma\log V\) is
\[
                     \ll_\xi (X/M)\exp(-c_\xi\sqrt V\log V).             \tag{2}
\]
The same holds with at most \(cL\) genuine violations across all \(H\) shifts. In (1) choose \(t=\xi\), multiply by \(t^{-\gamma J\log V}\), and sum over the \(\binom TJ\) possible observed subsets. The coefficient of \(J\log V\) in the logarithm, apart from \(o(1)\), is
\[
 (1-\xi-\tfrac12)-\tfrac12(1-t)+\gamma\log(1/t)=-\xi/4.
\]
Thus off this counted exception, a hypothetical candidate has more than \(\gamma\log V\) distinct medium factors at all but fewer than \(J\) of the first \(T\) shifts. These factors can all be extracted after observing \(n\).

The complementary case has no cardinality contradiction. A marked row gives \(\tau(n-k)\ge2^{\nu_k(n)}\), so a candidate can absorb this many factors at \(k\gg V^{\gamma\log 2}\). More quantitatively, using only the candidate budgets on the first \(J=V^{\beta+o(1)}\) shifts gives \(\sum_{k\le J}\nu_k(n)\le(\beta/\log2+o(1))J\log V\). Among subsets with \(J\) shifts, taking the first \(J\) minimizes this raw sum of budget bounds. With fixed \(t\) the resulting saving in (1), beyond \(e^{-c'V/L}\), has leading coefficient
\[
           (1-t)(1-\beta)-(\beta/\log 2)\log(1/t)
\]
per \(J\log V\) when \(W\) is a power of \(V\). It is nonpositive for \(\beta\ge\log2/(1+\log2)=0.40938\ldots\), since \(\log(1/t)\ge1-t\). Thus the raw individual bounds and a common thinning cannot give the saving in (2) for every candidate at the square-root rank. Additional arithmetic restrictions on the complementary factors would be needed. An [explicit family of residue classes](prime-poor.md#an-exact-complementary-prime-reduction) exhibits exactly such a remaining primality problem.
