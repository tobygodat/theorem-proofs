# Divisor switching at an actual prime tuple

For \(M=n-k\), choose divisors \(D_i<\sqrt M\). Each divisor of a \(D_i\) and its complementary divisor in \(M\) are distinct and occur on opposite sides of \(\sqrt M\). These choices prove a strict violation if
\[
2\left|\bigcup_i\{d:d\mid D_i\}\right|>k+2. \tag{1}
\]
At the certified fourteen-prime value \(n=77\,733\,076\,741\,658\,784\,646\,200\), all 35 violations admit certificates (1). The minimum number of chosen divisors has the following distribution.

| Minimum number | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Violating shifts | 16 | 8 | 5 | 1 | 2 | 1 | 2 |

At \(k=15\) two choices suffice, \(519195\) and \(1532074155\). At \(k=660\) four are necessary and sufficient. The smallest successful individual divisor across all shifts is \(52824\) at \(k=48\). For each of the 94 fully classified integers in the search data, some shift has a one-divisor certificate. These counts use full factorization data, exact bit sets for the divisors and enumeration of every smaller family of maximal choices. [Prime tuple](../../construction/results/prime_tuple_1.json) · [Union checker](packing.py) · [Single-divisor checker](probe.py)

Every multiple of \(360360\) through \(10^{13}\) has a one-divisor certificate. The exact sieve needed no \(D>27864\) there and no \(D>14918\) through \(10^{12}\). Among all endpoints through \(10^7\), the only endpoints above 24 without such a certificate are \(32,48,60,72,168,360,720\). For \(n=Lt\), the sieve checks \(D^2+k<Lt\) and \(Lt\equiv k\bmod D\) for each \(1\le k\le 2\tau(D)-3\). Dividing the congruence by \((L,D)\) gives a single progression in \(t\) when the gcd divides \(k\). It was cross-checked by direct scanning at four small choices of \(L\) and endpoint bound. [Residue sieve](pair_sieve.cpp)

## When a single divisor suffices

Let \(M\) be nonsquare. It has a factorization \(M=DE\) with
\[
\min(\tau(D),\tau(E))\ge\sqrt{\tau(M)/2}.
\]
At every prime of exponent \(e\ge2\), split the exponent as \(\lfloor e/2\rfloor+\lceil e/2\rceil\). Both resulting divisor counts are at least \(\sqrt{e+1}\). Divide the primes of exponent one into two sets whose sizes differ by at most one. This costs at most the factor \(\sqrt2\). Take the numerically smaller of \(D,E\); it is strictly below \(\sqrt M\). Hence \(\tau(M)>(k+2)^2/2\) guarantees a one-divisor certificate. For square \(M\), taking \(D=\sqrt M\) gives \(2\tau(D)-1\) distinct paired divisors and \(\tau(D)\ge\sqrt{\tau(M)}\).

At any nonsquare violating \(M\) with a prime factor \(P>\sqrt M\), \(D=M/P\) certifies the violation since \(\tau(M)=2\tau(D)\). In particular, an individually missed nonsquare violation has largest prime below the square root and satisfies \(k+2<\tau(M)\le(k+2)^2/2\). More generally, for a proper product \(U\) of whole prime powers of \(M\) with \(U>\sqrt M\), failure of (1) for every single choice implies \(2\tau(M)\le(k+2)\tau(U)\), by taking \(D=M/U\). This restricts how much of \(M\) a few of its largest prime powers can carry. At the actual fourteen-prime endpoint, the largest ratio \(\tau(n-k)/(k+2)^2\) over the 35 failing shifts is \(16/81\), attained at \(k=16\). Thus the quadratic sufficient condition detects none of them.

## A strict violation can require almost linearly many chosen divisors

Let \(b\ge3\) be odd, \(a=2^b\), \(k=2^a\), \(j=a-b\), and \(r=(j-1)/2\). Choose \(j\) distinct primes \(q_i\in[Q,C_jQ]\), with \(C_j\) fixed and \(Q\) sufficiently large. Bertrand's postulate gives such a choice with \(C_j=2^j\). Put \(M=k\prod q_i\). Then
\[
\tau(M)=(a+1)2^j=k+k/a>k+2.
\]
Every divisor with at most \(r\) of these primes lies below \(\sqrt M\), even when multiplied by \(k\). Every divisor with more than \(r\) of the primes lies above \(\sqrt M\). These facts follow by comparing the powers of \(Q\), since \(j\) is odd.

A choice \(D_i<\sqrt M\) contains at most one subset of exactly \(r\) of the primes. For every missed subset \(S\), (1) misses all \(a+1\) divisors \(2^e\prod_{i\in S}q_i\), \(0\le e\le a\), and their \(a+1\) complements. Consequently the number \(s\) of choices in a strict certificate must satisfy
\[
s>\binom jr-\frac{k/a-2}{2(a+1)}.
\]
The central binomial estimate gives \(s\gg k/(\log k)^{3/2}\). At \(k=256\), at least 9 divisors are needed. At \(k=4\,294\,967\,296\), at least 18,024,699 are needed. These examples and lower bounds are unconditional.

## Compatibility with every other shift in a prescribed window

Assume Schinzel's Hypothesis H. For any one of these \(k\) and any fixed \(K\ge k\), the balanced example occurs at infinitely many positive integers \(n\) satisfying the full divisor inequalities at every \(1\le h\le K\) other than \(k\). All fourteen mandatory prime cofactors are actual primes on the branch \(32\mid n\). The same argument works for \(k=15\), \(j=3\), with a single-divisor certificate impossible at the sole failing shift and two choices sufficient.

For the proof, fix \(j-1\) distinct positive integers \(a_i\), let \(A(T)=\prod_{i<j}(a_iT-1)\), and use the polynomial
\[
F_C(T)=k[1+A(T)(CT-1)].
\]
The oddness of \(j\) gives \(F_C(0)=0\). For \(h>0\) with \(h\ne k\), the polynomial \((F_C-h)/k\) is linear in \(C\), with relatively prime coefficients \(TA(T)\) and \(1-h/k-A(T)\) in \(\mathbb Q[T]\). At the zeros of \(TA(T)\), the latter takes the nonzero values \(-h/k\) or \(1-h/k\). Gauss's lemma therefore gives irreducibility in \(\mathbb Q[C,T]\). The constant term in \(T\) is nonzero and rational, so irreducibility also holds in \(\mathbb Q(C)[T]\). The integral Hilbert irreducibility theorem gives a single positive integer \(C\), distinct from the \(a_i\), retaining irreducibility for the finitely many \(h\) in the window. [Zywina, §1.1, Theorem 1.2](https://davidzywina.github.io/papers/Quantitative-HIT.pdf#page=2)

Choose \(L\) divisible by \(32\) and by every \(1\le h\le\max(K,24)\), enlarging \(K\) to 24 if necessary. The integer polynomials \((F_C(Lt)-h)/h\) for \(h\ne k\), the \(a_iLt-1\), and \(CLt-1\) are irreducible and all take value \(-1\) at zero. Their leading coefficients are positive. Hypothesis H therefore gives arbitrarily large \(t\) with all values prime. With \(n=F_C(Lt)\), at every \(h\ne k\) in the window we have \(\tau(n-h)=2\tau(h)\le h+2\). The last inequality follows by counting all proper divisors among the integers at most \(h/2\). At \(h=k\) the \(j\) prime factors have bounded ratios and the preceding count applies. For \(k=15\), the three similarly sized primes give \(\tau(n-15)=32\), and each single \(D_i\) has at most \(2\tau(15)=8\) divisors. Taking \(15q_1,15q_2\) proves (1). [Erdős's fixed-window application of Hypothesis H, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

The construction permits further violations beyond \(K\). To prove universal nonexistence by (1) with a bounded number of choices, one would have to find a different shift there or use other structure of the full candidate.

## Nearby perfect powers

The two recorded prime-tuple files have \((n,H)\) equal to \((77733076741658784646200,829440)\) and \((890482635311625756199800,1244160)\). Here \(H\) is their certified global upper bound for \(\tau(m)\) at \(m\le n\). For neither pair does \(n-h=c z^\ell\) hold with \(0\le h\le H\), \(1\le c\le H\), \(z\ge2\), and prime \(\ell\). Any composite exponent would yield a prime exponent by absorbing a power into \(z\). Thus a difference-of-powers witness with coefficient \(c\le k\) starting anywhere inside the possible witness window misses both actual endpoints.

The search checks the largest possible \(z\) for each \(c\), or the largest possible \(c\) for each \(z\), whichever loop is shorter. Where \(c\le H\) could occur one has \(z^\ell\ge(n-H)/H>H\). The gaps between consecutive powers near \(n/c\), after multiplication by \(c\), also exceed \(H\), since \(n>H(H+1)\) here. All acceptance comparisons and final root corrections use integers. [Exhaustive checker](power_switch.py) · [Second prime tuple](../../construction/results/prime_tuple_2.json)
