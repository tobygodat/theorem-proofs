# A lower bound on the odd part of an Erdős–Selfridge candidate

**Theorem.** For every odd \(1\le u<10000\) and every integer \(a\ge0\), the number \(n=45045u\,2^a\) has a positive shift \(k<n\) with \(\tau(n-k)>k+2\). Consequently any candidate \(n>10^5\) has odd part at least \(45045\cdot10001=450\,495\,045\). The implication uses Tölö's theorem that \(360360\mid n\) in this range. The finite checks below cover all exponents, including those for which the endpoint exceeds any fixed search limit. [Tölö's divisibility theorem](https://github.com/fjordmindlabs/math/blob/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean#L318) · [Veljanoski's finite endpoint search](https://github.com/veljjanoski/erdos647)

## Divisors obtained from the exponent

Write \(n=m2^a\), with \(m\) odd. For \(0\le j<a\) and \(d\mid a-j\), write \(t=(a-j)/d\). Put \(k=m2^j\). If
\[
t>\max\bigl(6,d,\max_{p\mid m}\operatorname{ord}_p(2)\bigr),
\]
then
\[
\tau(n-k)\ \ge\ (j+1)\tau\!\left(m(2^d-1)\right)2^{\tau(d)}. \tag{1}
\]
Indeed \(n-k=m2^j(2^{dt}-1)\) contains \(m2^j(2^d-1)\). For each \(e\mid d\), Bang–Zsigmondy supplies a prime of multiplicative order \(et\) for 2. These primes are distinct and coprime to the fixed divisor, since their orders exceed \(d\) and every order at a prime of \(m\). Multiplying their divisor counts proves (1). [Zsigmondy, *Zur Theorie der Potenzreste*](https://zenodo.org/records/2131326)

For example let \(m=14549535\), take \(60\mid a\) with \(a>3600\), and choose \(j=0,d=60\). The fixed divisor \(m(2^{60}-1)\) has exponents \(4,3,2,2,2,1,1,1,1,1,1,1,1\) at \(3,5,7,11,13,17,19,31,41,61,151,331,1321\), respectively. Its divisor count is \(138240\). The twelve fresh primes give
\[
\tau(n-14549535)\ge138240\cdot2^{12}=566231040>14549537.
\]
The primes in the second group depend on the actual exponent of the tested endpoint.

There is also an inequality directly at the exponent of any possible candidate. Define \(J_m=\{1,6\}\cup\{\operatorname{ord}_p(2):p\mid m\}\). Selecting a primitive prime at every order \(e\mid a-j\) outside \(J_m\) gives the necessary condition
\[
(j+1)\tau(m)\,2^{\,\tau(a-j)-|\{e\mid a-j:e\in J_m\}|}\ \le\ m2^j+2
\qquad(0\le j<a). \tag{2}
\]
In particular the excess \(\max_{0\le j<a}(\tau(a-j)-j)\) is bounded on any fixed odd part admitting candidates. It is at most \(|J_m|+\log_2((m+2)/\tau(m))\), after dropping the factor \(j+1\). Erdős considered whether the corresponding excess with positive shifts tends to infinity. [Erdős, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

## Two primes at some orders

At orders \(4s\) with odd \(s\ge7\), there are at least two distinct primitive primes. This is a case of Schinzel's theorem on primitive prime factors. Here is a direct verification for the base 2. Write \(w=1+i\). The integer norms \(N(\Phi_s(w))\) and \(N(\Phi_{2s}(w))\) multiply to \(\Phi_{4s}(2)\), using
\(\Phi_s(X)\Phi_{2s}(X)=\Phi_s(X^2)\) for odd \(s>1\). Indeed after setting \(w^2=2i\), the product of the conjugate values is \(\Phi_s(-4)=\Phi_{4s}(2)\). At \(s=1\) absolute values give the same positive identity. The two norms divide \(N(w^s-1)\) and \(N(w^s+1)\). Both are odd, and their difference up to sign is \(4\operatorname{Re}(w^s)=\pm2^{(s+3)/2}\), which proves coprimality. [Schinzel's primary paper](https://doi.org/10.1017/S0305004100040561)

For \(l=s,2s\), the Möbius formula bounds the norm below by \(2^{\varphi(s)-25}\). In fact, with \(\rho=2^{-1/2}\),
\[
\left|\log|\Phi_l(w)|-\varphi(l)\log|w|\right|
\le \sum_{h\ge1}-\log(1-\rho^h)
\le \frac{\rho}{(1-\rho)^2}<8.25.
\]
Squaring gives the asserted bound. For odd \(s\), one has \(\varphi(s)\ge\sqrt s\) prime power by prime power. For \(s>4096\), \(2^{\sqrt s-25}>s\). For \(s\le4096\), just 20 values require explicit norms after applying the lower bound against the largest prime factor \(P\) of \(4s\). Only \(s=1,3,5\) have a norm at most \(P\). The odd prime divisors of \(\Phi_{4s}(2)\) are primitive except possibly \(P\) to exponent one. To see this, at an odd prime \(p\) of order \(f\), the valuations of the cyclotomic factors are \(v_p(2^f-1)\) at \(f\), one at the indices \(fp^v\) for \(v\ge1\), and zero elsewhere, by lifting the exponent. Since \(f\mid p-1\), an imprimitive \(p\) is the greatest prime factor of its index. The two coprime norm factors exceeding \(P\) therefore supply the required primitive primes. [Exact norm checks](aurifeuille.py)

In (1) each fresh order \(et\equiv4\bmod8\), \(et\ge28\), thus supplies one extra factor of two. The same rule counts extra primitive primes in the fixed integer \(2^d-1\) whenever an order is incompletely represented in the trial-division table.

The one-prime assertion used in (1) also has a short independent check for base 2. Möbius inversion gives
\[
\Phi_h(2)\ge2^{\varphi(h)}\prod_{l\ge1}(1-2^{-l})>2^{\varphi(h)-2}.
\]
The first two factors of the product give \(3/8\), and the remaining product is at least \(1-\sum_{l\ge3}2^{-l}=3/4\). For \(\varphi(h)\ge5\), this exceeds \(\varphi(h)+1\), which is at least the largest prime factor of \(h\). The valuation calculation above then yields a primitive prime. At \(h=1,2,3,4,5,6,8,10,12\), the full list with \(\varphi(h)\le4\), the cyclotomic values are \(1,3,7,5,31,3,17,11,13\). Only 1 and 6 lack a primitive prime.

## Verifying all exponents

The checker refines congruence classes of \(a\) successively. At an ordinary leaf \(a\equiv r\bmod T\), it records \(k,D\) with \(D\mid m2^a-k\) throughout the class. It checks the odd divisibility at \(r\) and its preservation under \(a\mapsto a+T\) by modular exponentiation. The power of two dividing \(D\) is checked separately. For \(a\ge100\) it verifies \(D^2+k<m2^{100}\) and \(2\tau(D)>k+2\), so the divisors of \(D\) and their complements prove the claim.

At an exponent-switch leaf it checks \(d\mid T\) and \(d\mid r-j\), and verifies that (1), with any applicable extra factors, strictly exceeds \(m2^j+2\). For the fixed divisor count, all primes through 50,000 are tested directly or by their orders and exact valuations. At each remaining order \(e\mid d\), one primitive prime is counted unless \(e=1,6\), and two are counted when \(e\equiv4\bmod8\), \(e\ge28\) in the strengthened run. Known primes at that order are credited only once. All prime factors of the tested \(m\) belong to the table. For the fresh primes, the strengthened run takes the minimum count over all values of \(t\bmod8\) permitted by the progression. A second calculation verifies the local factors directly. Every exponent below the validity threshold on a closed leaf is checked individually. At each refinement, the lists of leaves and remaining classes match the full list of children exactly. [Exhaustive checker](dynamic_rays.py) · [Arithmetic for (1)](exponent_switch.py)

The first two runs close 4,996 of the 5,000 odd multipliers. The two-prime refinement closes \(u=4199,5015,7709,8075\), with final periods \(1441440,4410806400,720,5040\), respectively. The logs include the numbers of each type of certificate and their hashes. All assertions must be enabled in Python. From this directory run

~~~sh
python3 dynamic_rays.py 1 999
python3 dynamic_rays.py 1001 9999
for u in 4199 5015 7709 8075
do
  python3 dynamic_rays.py "$u" "$u" aurif
done
~~~

The result is computationally certified in Python, with the number-theoretic inputs proved above or explicitly sourced. [First range](rays-1-999.log) · [Second range](rays-1001-9999.log) · [Last four rays](final-four.log)

## The remaining pointwise obstruction

There is a further restriction on an infinite surviving ray. If \(n=m2^a\) with fixed odd \(m>3\) yielded candidates at unbounded exponents, take a subsequence on which all odd-prime-adic coordinates of \(m2^a\) converge. Its limit \(x\) cannot be a diagonal rational number. For all sufficiently large \(a\), \(n-1\) and \((n-2)/2\) are primes. Indeed the first is odd and has at most three divisors, while \(n-1\equiv7\bmod8\) rules out a square. The second is odd and has at most two divisors. These primes tend to infinity. Thus \(x-1\) and \(x-2\) are units at every odd prime, and \(x/m\) is also a unit there. If \(x\) were rational, each would belong to \(\{\pm2^h:h\in\mathbb Z\}\). The only ordered pairs of signed powers of two differing by one are \((2,1),(-1,-2),(1/2,-1/2)\), by clearing denominators and inspecting parity. Hence \(x\) would be \(3,0,3/2\). The unit condition on \(x/m\) excludes all three for odd \(m>3\). A nonrational point in the product of the local rings is still possible. The rational calculation supplies no descent to an actual exponent.

All switches in (1) and (2) use \(k\ge m\). If \(m\ge2\sqrt n\), then \(\tau(n-k)\le2\sqrt{n-k}<m\) for every such \(k\). More generally the maximal-order bound \(\tau(x)=x^{o(1)}\) rules out these witnesses whenever \(m\ge n^\epsilon\) and \(n\) is sufficiently large for fixed \(\epsilon>0\). Reducing the shift modulo \(2^{a-j}-1\) reaches some such endpoints. An unconditional construction with \(n-1\) prime escapes the entire collection of reduced moduli while failing at any prescribed \(k\ge2\). The two certified prime-tuple endpoints also have no shifted perfect-power representation with coefficient inside the full possible witness window. Arbitrarily large, largely squarefree odd parts require another source of medium factors. The unbounded prize question remains open in these results. [Reduced shifts and explicit counterexamples](reduced.md) · [Divisor-switch tests and lower bound](packing.md)
