# A divisor lower bound for each CRT class

Fix a modulus $M$, a residue $r$, and a shift $k$. Write $d=\gcd(r-k,M)$. Suppose $j\ge1$ distinct primes $q_1,\ldots,q_j$ outside the support of $M$ divide $n-k$, where $n\equiv r\pmod M$ and $n>k$. Write $Q=\prod_i q_i$ and $q=\max_i q_i$. The shift fails whenever either of the following inequalities holds.

1. $2^j\tau(d)>k+2$.
2. $2^{j+1}\tau(d)>k+2$ and $n-k>d^2Qq$.

For the second assertion, suppose the shift passes. Write $n-k=Dc$, where $D$ is the full part supported on primes of $M$. Then $d\mid D$, both integers have the same prime support, and $\tau(c)\ge2^j$. Consequently $\tau(D)<2\tau(d)$. Each exponent $v_p(D)$ is at most $2v_p(d)$. Indeed a larger exponent would double the associated factor $v_p(d)+1$ of the divisor count. Hence $D\le d^2$.

Also $\tau(c)<2^{j+1}$. A further prime factor outside $q_1,\ldots,q_j$ would already give $2^{j+1}$ divisors. Among the $j$ exponents, any exponent at least three, or any two exponents at least two, would have the same consequence. Thus $c\le Qq$, contradicting $n-k>d^2Qq$. The first assertion follows by multiplying the divisors of $d$ by the squarefree divisors of $Q$.

The Metal filter uses the weaker size test $n-k>d^2B^{j+1}$ with $q_i\le B$, so it can precompute the tests once per progression. The independent checker compares every surviving multiplier, across all three branches, on finite samples with and without the high-prime residue filter. The strong and weak versions both count distinct violating shifts. The filter can admit a point with additional violations at other shifts or larger primes. A whole-integer certificate settles each shortlisted point.
