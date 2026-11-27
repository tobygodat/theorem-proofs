# Compatible residue configurations for #647

The constructions below distinguish prescribed local divisibility, actual divisor counts at a finite prefix, and simultaneous primality. Use the notation and the two interpolation theorems of the [main note](README.md).

## A construction that avoids every allowed rational denominator

Fix \(0<3\gamma<\beta<1\), with \(\gamma<1/3\) and \(\gamma<1-\theta\). The choice \(\gamma=\beta/10\) in Konyagin's argument meets these requirements for his parameters. Let \(K\) tend to infinity, \(B=2K\), \(W=\lfloor K^\gamma\rfloor\), and take a prime \(W<A\le2W\). Set

\[
 Y=\max\{65A,\lfloor\sqrt{AB+1}\rfloor\},\quad
 P=\prod_{Y<p\le B}p,\quad L=\operatorname{lcm}(1,\ldots,B),\quad S=L/P .
\]

All factors of \(P\) occur in \(L\) to exponent one. The Chinese remainder theorem gives a residue class modulo \(L^2\) with

\[
 n\equiv0\pmod{S^2},\qquad An+1\equiv0\pmod{P^2}. \tag{8}
\]

All assertions through (11) hold for every sufficiently large positive member of this explicit progression.

**The divisor counts available from primes at most \(B\).** For \(1\le h\le B\) the entire part of \(n-h\) supported on primes at most \(B\) is

\[
 d_h=\frac{h}{(h,P)}(Ah+1,P). \tag{9}
\]

At \(q\le Y\), \(v_q(n)>v_q(h)\), so the valuation equals \(v_q(h)\). For \(p\mid P\), subtract \(Ah+1\) from \(An+1\). As \(Ah+1\le AB+1<p^2\) and \(p\nmid A\), its valuation in \(n-h\) is exactly its valuation in \(Ah+1\). The integer \(Ah+1\) cannot have two prime factors exceeding \(Y\), counted with multiplicity. Thus at most one such prime contributes at any given shift. When it does, \(h\ge(p-1)/A\ge65\). For those shifts \(2\tau(d_h)\le4\tau(h)\le8\sqrt h\le h+2\). At every other shift \(2\tau(d_h)\le2\tau(h)\le h+2\), since every proper divisor of \(h\ge2\) is at most \(h/2\). Hence

\[
 2\tau(d_h)\le h+2\qquad(1\le h\le 2K). \tag{10}
\]

In particular *all* complemented-divisor tests involving only primes through \(2K\) pass simultaneously. Even the union of the divisor sets of any number of such divisors, together with their complements, has cardinality at most \(2\tau(d_h)\). At the fourteen early shifts on the branch \(32\mid n\), (9) gives \(d_h=h\) for large \(K\).

**The obstruction to rational approximation.** Let \(u=wp\), with \(2\le w\le W\) and \(K<u<K+K^{1-\beta}\), as in #1095. Then \(p>K/W>Y\) for large \(K\), because \(\gamma<1/3\). Also \(p\le B\). Put \(t_p=(An+1)/p\), which is coprime to \(A\). For any integer \(b\), any \(a\ge1\) for which \(N=(n-b)/a\) is integral, and any rational \(v/q\) with \(1\le q\le W\),

\[
 \frac{N}{wp}=\frac{t_p}{Aaw}-\frac{1+Ab}{Aawp},\qquad
 \left|\frac{t_p}{Aaw}-\frac vq\right|\ge\frac1{Aawq}.
\]

The second inequality holds because the first fraction in lowest terms still has a denominator divisible by the prime \(A>W\). Thus if \(p\ge2|1+Ab|W\),

\[
 \left|\frac{N}{wp}-\frac vq\right|\ge\frac1{2AawW}. \tag{11}
\]

For \(N=n\) and \(N=n-1\) this is \(\gg K^{-3\gamma}\), strictly larger than the required \(K^{-\beta}\). Every eligible \(wp\) avoids **every** denominator \(q\le W\), including denominators unrelated to \(w\). It holds simultaneously for the actual fourteen linear quotients \(N=(n-h_0)/h_0\) on this branch, regardless of primality. More generally it remains larger than \(K^{-\beta}\) uniformly for \(a\le K^\lambda,\ |b|\le K^\kappa\) when \(3\gamma+\lambda<\beta\) and \(3\gamma+\kappa<1\).

At \(K<p<K+3K^\theta\), the same argument with \(w=q=1,\ a=1,\ b=0\) gives \(\|n/p\|\ge (1-1/p)/A\gg K^{-\gamma}\). This is larger than \(K^{\theta-1}\). The least positive shift \(h\) hit by \(p\) lies in \([(p-1)/A,p-(p-1)/A]\), within \([1,K]\) for large \(K\). The next hit at \(h+p\) is at most \(2K\), since \(p-K=O(K^\theta)=o(K/A)\). Thus \(p\) actually divides \(\binom{n-1}{2K}\) as well, by two multiples in the numerator and just one in \((2K)!\). Both shifts satisfy (10). Multiplying by the special coefficient \(A\) recovers divisibility of \(An+1\) itself, but an original shift touched by such a prime still satisfies \(p\mid Ah+1\), already accounted for in (9).

**Actual passing prefixes under Dickson's conjecture.** Choose a representative \(R\) of (8) and put \(n=R+L^2t\). The \(B\) linear forms \(F_h(t)=(n-h)/d_h\) have positive integer slopes. At primes at most \(B\) every form is always a unit by (9). At a prime \(q>B\) their product has at most \(B<q\) roots. The forms are nonproportional because their roots \((h-R)/L^2\) are distinct. Dickson's conjecture for these fixed forms, for each fixed \(K\), gives infinitely many \(t\) with every \(F_h(t)\) prime and greater than \(B\). Then \(\tau(n-h)=2\tau(d_h)\le h+2\) for **every** \(h\le2K\). The fourteen true prime cofactors, both legal hits for every prime in the outer band, and the failure of every rational-approximation condition (11) coexist. Qualitative Dickson alone gives no upper bound on the resulting \(n\). In fact (8) implies \(An+1\ge P^2\), and \(\log P=(2+o(1))K\) by the prime number theorem. This construction is outside \(n\le E(K)\) for the prescribed \(K\).

## What can coexist inside the theorem's size range

There are three independent statements here.

1. **Every endpoint.** Let \(X\ge2\), \(D=D(n)\), and take integer \(K\in[X,2X]\) with \(2K<n\). The number of these scales at which a prime in \((K,K+3K^\theta)\) divides \(n-h\) for some failing \(h\le K\) is at most
   \[
     (1+3(2X)^\theta)D\,\frac{\log n}{\log X}. \tag{12}
   \]
   A failure requires \(h<D\). For each such \(h\), at most \(\log n/\log X\) primes above \(X\) divide \(n-h\). A fixed prime is in the band of at most \(1+3(2X)^\theta\) integer scales. One may replace \(D\) by the actual number of failing \(h\le2X\). At \(X=n^{1/3}\), \(D=n^{o(1)}\), so (12) is \(o(X)\) for every \(n\to\infty\). For almost every such \(K\), **all** outer-band hits are harmless, including the exceptional primes discarded by the interpolation argument. These scales are within \(K^{2-\theta}/2<n\le E(K)\) for sufficiently large \(n\).

2. **An in-range sequence with genuine early prime shapes, conditional only on a fixed quantitative prime-tuple conjecture.** Fix \(J\ge24\) and \(M=\operatorname{lcm}(1,\ldots,J)^2\). Take \(X=K^3,\ n\in(X,2X]\), and prescribe the \(J\) forms \(n/j-1\) prime on \(n\equiv0\bmod M\). They are admissible, because for \(n=Mt\), \(t=0\) avoids all zero residues. The quantitative Hardy–Littlewood conjecture for this fixed tuple gives \(\gg_{J,M} X/(\log X)^J\) such endpoints. They pass the first \(J\) shifts, including the fourteen prime forms of the branch \(32\mid n\).

   Put \(H=(\log X)^{J+4}\). The number of *all* endpoints in \((X,2X]\) failing any \(h>H\) is \(O(X(\log X)^3/H)=o(X/(\log X)^J)\). Indeed \(\tau(m)^2\le d_4(m)\) prime power by prime power and \(\sum_{m\le2X}d_4(m)\ll X(\log X)^3\) by the fourfold divisor sum. Use \(1_{\tau(n-h)>h+2}\le \tau(n-h)^2/h^2\) and sum over \(h>H\). For an endpoint passing this tail, every shift selected by (1) passes at *every* eligible scale in the medium-to-large range, including scales near \(E^{-1}(n)\). This holds simultaneously for every nonnegative affine description \(n=aN+b\). Indeed if \(a\ge H\) or \(b\ge H\), then \(h=b+aj>H\). In the remaining case \(N\ge(n-H)/H\) and \(N\le E(K')\) forces \((K')^\theta>H\) at the tested scale \(K'\). The latter follows already from \(\log K'\gg\sqrt{\log N}\). Negative translations can place part of the window outside the original shift range. For arbitrary \(b\in\mathbb Z\), only \(O_J((\log K')^{2(J+4)+1})\) band primes can hit a shift \(1\le h\le H\). When \(a\ge H\) there are at most two such labels, each admitting at most \(\log N/\log K'\) primes. When \(a<H\) and \(b<H\) then \(n\le H(N+1)\), so \(H\ll_J (\log N)^{J+4}\). The bulk of \(\gg (K')^\theta/\log K'\) output primes supplies no requirement to hit one of these labels.

   At the specific in-range scale \(X=K^3\) one can also make the **entire outer band** harmless and the bounded-denominator input sparse, at the same endpoints. The number of \(n\in(X,2X]\) with \(p\mid n-h\) for any \(1\le h\le D(2X)\) and \(K<p<K+3K^\theta\) is \(O(XK^{\theta-1+o(1)})\), by counting residues and using \(D(2X)=K^{o(1)}\). For the rational input put \(\delta=K^{-\beta}\). At each integer \(u\in(K,K+K^{1-\beta})\) the fraction of residues \(n\bmod u\) with \(n/u\) within \(\delta\) modulo one of some \(v/q,\ 1\le q\le W\), is \(O(W^2(\delta+1/u))\). Count at most \(O(W^2)\) centers, each with at most \(2\delta u+2\) residues. The same bound up to an absolute factor holds on \((X,2X]\), since \(X\ge u\). Averaging and Markov's inequality show that all but \(O(XK^{-(\beta-2\gamma)/2})\) endpoints have only \(O(K^{1-\beta-(\beta-2\gamma)/2})\) near-rational integers \(u\). This is \(o(K^{1-\beta})\), whereas #1095's proof needs a positive proportion. The same estimate applies to \(n-1\) by translation. Both endpoint exceptions have power savings, so the quantitative fixed-tuple lower bound survives all exclusions. The middle shifts \(J<h\le H\) at these endpoints remain unclassified. With \(J=1\), the same statements for \(n-1\) prime and the tail are unconditional by the prime number theorem.

3. **Unconditional local conditions growing with the endpoint.** For \(T\ge24\) take \(M=\operatorname{lcm}(1,\ldots,T)^2,\ X=2^M,\ H=(\log X)^5\). All multiples \(n\in(X,2X]\) of \(M\) have \((n-h)_{\le T}=h\) for every \(h\le T\), and all the fourteen normalized forms on the branch \(32\mid n\) have no prime factor at most \(T\). Every divisor \(d\le T\) dividing \(n-h\) divides \(h\), so \(2\tau(d)\le h+2\) for every positive shift. The preceding elementary tail bound excludes \(O(X/(\log X)^2)=o(X/M)\) endpoints. Thus for an unbounded sequence satisfying all these local conditions every late shift passes, and every nonnegative affine interpolation output in (1) passes throughout the eligible size range. The fourteen cofactors here are certified only to be \(T\)-rough. One can take the least multiple that passes the tail in the indicated finite interval to specify the sequence without choice.

## An explicit in-range family for both sets of moduli together

For \(T\to\infty\) put \(L=\operatorname{lcm}(1,\ldots,T)\), \(M=L^2\), \(K=L^{40}\), \(H=K^{1/10}\). Take \(n=K^2+sM,\ 0\le s<K/M\). We can require that every modulus in the following two families have least positive shift **greater than \(H\)**, even allowing composite moduli.

- Every integer \(d\in(K,K+3K^{11/20})\).
- Every integer \(d\) with \(K<wd<K+K^{4/5}\) for some \(2\le w\le K^{1/50}\).

Indeed exclude endpoints for which \(n\bmod d\) is within \(H\) of zero on either side. Our endpoint interval has length \(K\). In the first family each modulus excludes at most \(2H+1\) integers in this interval, even before restricting to multiples of \(M\). The total cost is \(O(K^{13/20})\). At a fixed \(w\) in the second family there are \(O(K^{4/5}/w+1)\) moduli, each excluding at most \((2H+1)(w+1)\) integers. Summing costs \(O(K^{23/25})\), less than \(K/M=K^{19/20}\). Choose the least surviving \(s\). Then every hit of any modulus in either family at any positive original shift satisfies \(h>H>D(n)\) for \(T\) large, so *all* of these hits pass #647. The last inequality follows uniformly from \(n\asymp K^2\). The endpoint also has \((n-h)_{\le T}=h\) at every \(h\le T\). This supplies unconditional growing local roughness for the fourteen forms, and places \(n\) within the medium-to-large range of van Doorn and Tang and below Konyagin's binomial threshold. Neither simultaneous primality nor survival at the remaining shifts is assumed here. The binomial theorem in [the companion proof](binomial.md) guarantees \(\gg K^{4/5}\) actual prime divisors at these same endpoints.

## A finite endpoint with all fourteen primes certified

At \(n=77\,733\,076\,741\,658\,784\,646\,200\), take \(K=50\,000\,000\), \(\theta=11/20\). All 2,879 primes in \((K,K+3K^\theta)\) hit a passing shift in \([1,K]\). Every one of the 941 inner-band primes satisfies (1), and each divides \(\binom{n-1}{2K}\) via two multiples at passing shifts. The endpoint itself first fails at \(h=11\), where \(\tau(n-11)=16\).

The calculation checks the fourteen prime cofactors by Lucas certificates, enumerates the bands by a segmented sieve with integer-power endpoints, and computes \(2D(\lfloor n/K\rfloor)=57\,600\) by nonincreasing prime exponents. Five hits required individual factorization under (2), with pairs \((h,\tau(n-h))=(9366,64),(25891,16),(40027,32),(40286,128),(42570,192)\). This particular pair has \(n>E(K)\) and provides a direct check of the prime placements.

There is also a 314-digit example inside the stated size inequality. Set \(p=2^{521}-1,\ K=p-1,\ M=\operatorname{lcm}(1,\ldots,120)^2,\ n=M\lfloor (K^2+K/2)/M\rfloor\). The checker certifies \(p\) by Lucas–Lehmer, verifies \(6M<p\), and checks the normalized cofactors are 120-rough throughout the first 120 shifts. Here \(K^2\le n<2K^2\) and \(p=K+1\) is in the inner band. With \(j=n\bmod p\), the two terms \(n-j=p(p-2)\) and \(n-j-p=p(p-3)\) both have at most \(4\sqrt{p-2}<j+2\) divisors. The residue is between \(p/3\) and \(2p/3\). To check the theorem's numerical upper bound, \(\log K>520(2/3)>346\), \(\log\log K<\log521<7\), and \(\log n<(21/10)\log K<(\log K)^2/(20\log\log K)\). The example exhibits its prime directly. Its early cofactors have only the indicated roughness certificate. [Robinson's computation and the Lucas–Lehmer criterion](https://t5k.org/mersenne/literature/robinson.html?rewrite-strtolower-url=research%2Fprimes%2Fmersenne%2FLukeMirror%2Flit%2Flit_024s.htm)

From the workspace root run the following command.

    python3 -B research/second/interpolation/check.py

It also verifies (8)–(11) at all 1,024 shifts of one progression and all 4,096 shifts of another. At \(K=200\,000,\ n=40\,000\,085\,714\), 405 out of 1,265 distinct prime products with illustrative \(2\le w\le3\) avoid every tested rational denominator and give binomial factors at passing shifts. The checker verifies each carry, the divisor maximum, and the factorial divisibility used in (6) in three intervals. The finite calculations use only Python's standard library and the existing integer-arithmetic certificate routines. [Checker](check.py) · [Recorded output](checks.json) · [Endpoint certificate](../../construction/results/prime_tuple_1.json)
