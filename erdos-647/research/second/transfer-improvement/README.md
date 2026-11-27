# Multiscale localization for Erdős–Selfridge #647

Write \(m_{\le D}\) for the full \(D\)-smooth part of \(m\) and \(B_D(m)\) for its number of positive divisors at most \(D\). The strongest all-shift estimate here is unconditional. For any fixed \(0<\delta<1/(e\log2)=0.5307378454\ldots\), \(X^{1-o(1)}\) integers in every sufficiently large dyadic interval satisfy
\[
  c_k\tau((n-k)_{\le D})\le k+2\quad(1\le k<n),
  \qquad D=\lfloor\exp((\log X)^\delta)\rfloor ,
\]
with coefficient 2 on the fourteen compulsory shifts of branch 120 and 4 elsewhere. In particular the least positive representative of the complete periodic test obeys \(s(D)\le\exp((\log D)^{e\log2+\epsilon})\) for every fixed \(\epsilon>0\). [Proof, including the separate sieve ranks and the far-tail estimate](multiscale.md)

At \(\delta=10/19>1/2\) the same endpoints can also pass \(2B_{\lfloor X^{1/110}\rfloor}(n-j)\le j+2\) at all fourteen compulsory shifts. They pass the genuine bound \(4\tau(n-k)\le k+2\) throughout a prescribed block of \(\lfloor(\log X)^{0.46}\rfloor\) consecutive shifts starting at \(\lceil\log X\rceil\), and at all shifts beyond \((\log X)^{2.9882063+\epsilon}\). [Simultaneous power-cutoff result](fourteen-power.md)

There is a separate prime version at every fixed \(0<\delta<1/2\) on arbitrarily large scales. The first shift is genuinely prime and the second cofactor \((n-2)/2\) can be taken squarefree with at most two prime factors, both exceeding \(X^{1/8}\). At \(\delta=0.49\) the other twelve compulsory cofactors can simultaneously be taken \(X^{1/250000}\)-rough, with the same prescribed growing block and far shifts genuinely passing. A different weight permits \(X^{0.22}\) at the second cofactor when allowing three factors. [Prime level of distribution](prime-transfer.md) · [Two-factor switching proof](prime-switch.md) · [Larger cutoff for three factors](power-window.md)

The arithmetic threshold for an actual answer to #647 is one \(s(D)<(D+1)^2\) at \(D\ge1024\). These estimates leave a superpolynomial height in the complete all-shift problem. They permit a genuine two-prime cofactor at shift 2 even on the prime family. [Square-root criterion](../full-divisor-period.md)

To reproduce the exact parameter checks and finite probability comparisons, run the following from the workspace root.

```bash
python3 research/second/transfer-improvement/verify.py
```

The checks include a complete 425,425-point interval of the base progression, the exact mixed valuation expansion on 675 residues, 25,931 joint patterns for the limited-independence example, and rational bounds for both positive sieve constants. [Saved output](checks.json)
