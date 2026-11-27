# Cyclotomic exclusions in two exponent variables

Put \(A=a+3,B=b+2\) and \(n=5005\,2^A3^B\). Of the 4,362 exponent classes modulo \(T=55440\) left by the [original exponent-box calculation](../../exponent-box.md), **2,510 are now excluded for every actual exponent pair, leaving 1,852 original classes**. This statement covers the original interior \(a\ge9,b\ge6\), with the earlier finite proof for \(\max(a,b)\le10^6\). The [fixed-ray calculation](fixed-rays.md) also covers the edges \(a<9\) and \(b<6\) with the other exponent unbounded. The whole two-dimensional family and the original problem remain open.

The first pass at the original period proves 2,010 cyclotomic and 147 ordinary exclusions. An exhaustive check of the fixed-period cyclotomic shifts adds eight classes. Congruences from further primes close 350 of the 2,205 classes left by the first pass, overlapping five of the additional eight. The checks also construct 1,851 genuine integer endpoints beyond the previous exponent box and find a failing compulsory shift at every one.

## Keeping known divisors in the cyclotomic bound

For positive integers \(k,d,D,x\) with \(D\mid x^d-1\),
\[
 x>2kD^2+1\quad\Longrightarrow\quad
 \tau\big(k(x^d-1)\big)\ge2^{\tau(d)}\tau(kD). \tag{1}
\]
Indeed for each \(h\mid d\) the [cyclotomic lemma](../../algebra/README.md) supplies a divisor \(U_h\mid\Phi_h(x)\) exceeding \(kD^2\), with the \(U_h\) pairwise coprime. Take \(V_h=U_h/\gcd(U_h,D)\). The product \(D\prod_h V_h\) equals \(\operatorname{lcm}(D,\prod_h U_h)\), so divides \(x^d-1\). Each \(V_h>kD\), and it is coprime to every other \(V_j\). Consequently it cannot divide \(kD\prod_{j<h}V_j\). If \(u\nmid S\), the divisors of \(S\) and their \(u\)-multiples give \(2\tau(S)\) distinct divisors of \(Su\). Applying this successively proves (1).

For a squarefree \(m\in\{1,2,3,6\}\), write \(x=my^2\). Define \(s_m(d)\) by counting the following divisors \(h\) of \(d\).

| \(m\) | condition on \(h\) |
|---:|---|
| 1 | \(h\) odd |
| 2 | \(h\equiv4\pmod8\) |
| 3 | \(h\equiv6\pmod{12}\) |
| 6 | \(h\equiv12\pmod{24}\) |

Then
\[
 x>16(kD^2+1)^2\quad\Longrightarrow\quad
 \tau\big(k(x^d-1)\big)\ge2^{\tau(d)+s_m(d)}\tau(kD). \tag{2}
\]
For \(m=1\), replace \((x,d)\) by \((y,2d)\) in (1). The extra number of divisors is \(\tau(2d)-\tau(d)\), the number of odd divisors of \(d\).

For the other rows, take \(h\) in the indicated class and put \(F=\mathbb Q(\zeta_h)\), \(\beta=\sqrt m\,\zeta_{2h}\), using compatible primitive roots. The nonidentity automorphism of \(\mathbb Q(\zeta_{2h})/F\) changes the sign of both factors of \(\beta\). To check the radical, use \(\sqrt2=\zeta_8+\zeta_8^{-1}\), \(\sqrt3=\zeta_{12}+\zeta_{12}^{-1}\), and multiply them for \(\sqrt6\). The automorphism raises roots of unity to the power \(1+h\). Thus \(\beta\in F\), with \(\beta^2=m\zeta_h\). Two rational integers satisfy
\[
 \left|N_{F/\mathbb Q}(1-y\beta)N_{F/\mathbb Q}(1+y\beta)\right|=\Phi_h(x).
\]
Each absolute norm is greater than or equal to \((\sqrt{x}-1)^{\varphi(h)}\).

These two norms are coprime. If a common prime \(p\nmid h\) existed, reduction at one prime ideal above \(p\) would give two conjugates \(\sigma\beta,\sigma'\beta\) with \(y\sigma\beta=1\), \(y\sigma'\beta=-1\) in the residue field. Squaring gives \(\sigma\zeta_h=\sigma'\zeta_h\) there. The \(h\)-th roots remain distinct because \(p\nmid h\), hence \(\sigma=\sigma'\), forcing \(p=2\). Every displayed \(h\) is even. A common prime dividing \(h\) is also impossible, since at \(h>2\) every such divisor of \(\Phi_h(x)\) has valuation one. This last assertion is the elementary valuation calculation in the cyclotomic lemma.

Remove the possible single imprimitive prime from the norm it divides. This prime is at most \(\varphi(h)+1\). Both factors remaining have magnitude at least \((\sqrt{x}-1)^{\varphi(h)}/(\varphi(h)+1)\), which exceeds \(kD^2\) under (2), since \(\varphi(h)\ge2\). All their primes have order \(h\) for \(x\). Thus they are coprime to the retained factors at every other index. Use the original \(U_j\) at unsplit indices and the same cancellation of \(D\) as in (1).

## A whole excluded class

For \((a,b)\equiv(1320,23650)\pmod T\), take \(r=3,s=0,d=12\), \(k=5005\cdot2^3=40040\), and \(x=2^{(A-r)/12}3^{B/12}\). The exponents in this last product are even and odd, respectively. Therefore \(x=3y^2\), and \(h=6\) splits. The factorization at this index is explicitly \(\Phi_6(x)=(x+1-3y)(x+1+3y)\). The two-variable congruence gives
\[
 D=5\cdot7\cdot13\cdot127=57785\mid x^{12}-1,\qquad \tau(kD)=432.
\]
The six ordinary indices give the lower bound \(27648\). The seventh factor raises it to \(55296>40042\). Both exponents can increase independently by arbitrary nonnegative multiples of 55,440.

## Verifying the cells

For tested \(0\le r\le35,0\le s\le24\), set \(k=5005\,2^r3^s\). Only use \(r\le A,s\le B\). Take a divisor \(d\mid\gcd(T,A-r,B-s)\) and write \(x=2^{(A-r)/d}3^{(B-s)/d}\). The largest fixed divisor available from separate unit periods is
\[
 D=\gcd\big(2^{A-r}3^{B-s}-1,G\big),\qquad G=\gcd(2^T-1,3^T-1).
\]
The integer \(G\) has 489 bits and exactly 55 distinct primes, the largest 332641. Its full factorization is checked by trial division. Both powers in this gcd are evaluated modulo \(G\), including when the chosen least nonnegative representatives give a negative exponent. When \(2d\mid T\), the squarefree kernel of \(x\) follows from the known parities of \((A-r)/d,(B-s)/d\). Otherwise the checker takes the smallest improvement over all four kernels. The threshold holds whenever \(10^6-\max(r,s)\ge d\,\mathrm{bitlength}(\text{threshold})\), since \(x\ge2^{(\max(a,b)-\max(r,s))/d}\). Ordinary leaves use an explicit divisor of \(n-k\) whose square is smaller than \(n-k\).

[Original cell generator](cells.cpp) · [Search](scan.cpp) · [Independent integer verifier](verify.py) · [Certified leaves](aurif.leaves) · [Surviving cells](aurif.live)

### Exhausting the fixed-period test

For this paragraph \(r,s\) run over all nonnegative integers uniformly below the exponents in their original cell. Every eligible \(d\) divides \(T\). The extra number in (2) is at most the number of odd divisors of \(d\), so the total number of indices is at most 144. Also \(\tau(kD)\le16(r+1)(s+1)\tau(G)\), where \(\tau(G)=121597189939003392\). Since \((r+1)/2^r\le1\) and \((s+1)/3^s\le1\), these bounds rule out \(r>200\) and \(s>125\). Testing the 13,341 pairs below the joint bound, and the divisors of \(\gcd(T,A-r,B-s)\), gives eight additional classes. Three have a conservative validity threshold exceeding one million. A separate program finds an actual failing shift at all 56,630 points below those three thresholds and outside the earlier box, with the largest shift 24. The other 2,197 cells survive every test (1) and (2) using a uniform \(r,s,d\), this rectangular period, its fixed divisor \(G\), and these quadratic splitting rules. [Exhaustive fixed-period search](complete.py) · [Finite threshold checker](verify_extra.py) · [Threshold verification](verify-extra.log)

### Combining the new congruences

Write \((a,b)=(a_0,b_0)+T(i,j)\). Suppose \(p\ge17\) is a prime outside \(G\) and \(n\equiv k\pmod p\). For an ordinary shift, the new factor multiplies the original fixed divisor count by two. For a cyclotomic shift it multiplies \(\tau(kD)\) in (1) or (2) by two, since \(p\) divides neither \(k\) nor \(D\). The program first records shifts for which one such prime up to 200,000 suffices, including the increase in the required base size. It then checks
\[
 5005\,2^{a_0+3}3^{b_0+2}(2^T)^i(3^T)^j\not\equiv k\pmod p.
\]
Once the two orders of \(2^T,3^T\) divide a modulus for \(i,j\), this is a finite test on the residues. The search grows that modulus one factor at a time. An independent verification rederives all the shifts used for a claimed empty cell, enumerates both exponent coordinates directly, and applies modular exponentiation. It certifies 330 empty cells at refinement multiplier 3, 17 further at multiplier 6, one further at multiplier 780, and two at multiplier 2,340. The counts refer to original classes, with every lift exhausted. [Search](modular.cpp) · [Independent direct-residue verification](verify_modular.py) · [Verification log](verify-modular.log)

A deeper finite-model run uses 848 new primes at multiplier 562,194,032,400. It found an explicit surviving residue pair for 1,852 initial cells, exhausted 350 and reached its search budget on three. Five of the eight extra fixed-period exclusions already belong to the exhausted cells. The other three exclude cells that had finite-model survivors. The three budget cases remain open. Of the 1,852 representatives, 1,851 lie outside the earlier box. All have a prime divisor of a compulsory predecessor cofactor. The largest least such prime was 18,671, at \((a,b)=(55733,2565604128857)\) and \(k=4\), so \(4\cdot18671\mid n-4\) and \(\tau(n-4)\ge8>6\). The least value here is among test primes at least 17, in increasing order, for the 14 required shifts at these interior endpoints. [Actual endpoint checks](points.py) · [Endpoint verification](points.log)

## Profinite restrictions

Consider a sequence of genuine endpoints from this family tending to infinity, and pass to a subsequence along which \(A,B\) converge in \(\widehat{\mathbb Z}\) to \(\alpha,\beta\). At primes \(p\ge5\) let \(z=5005\,2^\alpha3^\beta\) denote the resulting limit of the endpoints. Powers of 2 and 3 in the unit group are defined by reduction at each finite modulus. For every nonzero polynomial \(P\in\mathbb Q[X]\), a positive-density set of primes \(p\) has \(P(z_p)\) a unit. In particular one polynomial cannot vanish at the center in every coordinate, even if different coordinates select different algebraic roots.

First suppose \(z=P/Q\) for coprime integers with \(Q>0\). Integral coordinates imply \(Q=2^u3^v\). The fixed valuations of the endpoints at \(5,7,11,13\) give \(5005\mid P\), and imply \(P\ne0\). At \(k=1,2,3,4\), the [compulsory prime shapes](../../../obstruction/obstruction.md) give \(n-k=kP_k\) with \(P_k\) prime tending to infinity. Each \(P-kQ\) is consequently a nonzero signed integer supported on 2 and 3. If \(6\mid Q\), all four are \(\pm1\). If \(3\mid Q\) and \(Q\) is odd, the two odd values are \(\pm1\) and differ by \(2Q\ge6\). If \(2\mid Q\) and \(3\nmid Q\), at least two of these odd values are coprime to 3 and hence \(\pm1\), forcing \(Q\le2\). For \(Q=2\), one \(\pm1\) gives \(|P|\le9\). For \(Q=1\), at least one of four consecutive integers is coprime to 6, so \(|P|\le5\). All cases contradict the preceding divisibility or spacing.

Here is a general local statement for the two generators. Suppose there is a nonzero polynomial \(P\in\mathbb Q[X]\) for which the set of primes with \(P(z_p)\) a unit has density zero, or even upper density zero. The conclusion is that \(\alpha,\beta\) are ordinary integers and \(z\) is a rational root of \(P\). More precisely, if \(z\) is not a rational root, the argument constructs a positive-density set of unit coordinates. Discard a constant multiple and any powers of \(X\), since \(z_p\) is a unit for all but finitely many \(p\). The constant-polynomial case is immediate.

Let \(r_1,\ldots,r_s\) be the distinct nonzero roots and let their splitting field \(K\) have degree \(D\). For \(m\ge1\), let \(a_0,b_0\) represent \(\alpha,\beta\) modulo \(m\) and put \(U=5005\,2^{a_0}3^{b_0}\). In every residue field away from 6,5005, the quotient \(z_p/U\) is an \(m\)-th power. Define
\[
 F=K(\zeta_m),\qquad L=F\big((r_i/U)^{1/m}:1\le i\le s\big),\qquad H=\operatorname{Gal}(L/F).
\]
The extension \(L/\mathbb Q\) is Galois. An element of \(H\) acts on the roots of \(X^m-r_i/U\) by a scalar \(m\)-th root of unity, the character \(\chi_i\). If an element is outside every \(\ker\chi_i\), its whole rational Frobenius conjugacy class fixes no root of any of the displayed binomials. Chebotarev gives a positive-density set of rational primes with that conjugacy class. They split in \(F\). After deleting finitely many ramified primes and primes of bad reduction, no \(r_i/U\) is an \(m\)-th power in the residue field. Thus \(P(z_p)\) is a unit on this entire set. [Chebotarev theorem and Frobenius interpretation](../../algebra/descent.md)

If this construction fails at every \(m\), then \(H=\bigcup_i\ker\chi_i\). Counting the subgroups gives an index \(t=[H:\ker\chi_i]\le s\) for at least one \(i\). Hence \((r_i/U)^t\in F^{\times m}\), since every element of \(H\) fixes the \(t\)-th power of the chosen root. Taking the product over all elements of \(\operatorname{Gal}(K/\mathbb Q)\), extended individually to automorphisms of \(F\), gives
\[
 R=\left(\frac{N_{K/\mathbb Q}(r_i)}{U^D}\right)^{2t}\in F^{\times m}\cap\mathbb Q_{>0}.
\]
The positive real \(m\)-th root \(x\) of \(R\) belongs to \(F\) because \(F\) contains all \(m\)-th roots of unity. Put \(E=\mathbb Q(\zeta_m)\). The degree \(j=[E(x):E]\) is at most \(D\). The norm of \(x\) down to \(E\) is \(x^j\) times a root of unity in \(E\), hence \(x^j\in E\).

For any positive rational \(V\), the degree of the positive real \(m\)-th root of \(V\) is \(m/\gcd(m,\{v_p(V)\}_p)\). All conjugates have the same absolute value, so the absolute norm in a field of degree \(d\) is \(V^{d/m}\in\mathbb Q\). This gives the lower bound for the degree, and the binomial of that degree gives the upper bound. A real subfield of an abelian extension of \(\mathbb Q\) is Galois and totally real. Consequently when that root lies in \(E\), the degree is at most two because the binomial has a nonreal root at any larger degree. Applying this to \(V=R^j\) gives \(m\mid2jv_p(R)\) for every prime \(p\).

Put \(C=4\operatorname{lcm}(1,\ldots,D)\operatorname{lcm}(1,\ldots,s)\), independent of \(m\). At \(p=2,3\), respectively, we obtain
\[
 m\mid C\big(Da_0-v_2N_{K/\mathbb Q}(r_i)\big),\qquad
 m\mid C\big(Db_0-v_3N_{K/\mathbb Q}(r_i)\big).
\]
Take \(m=n!\) and pass to an infinite subsequence with the same \(i\). Torsion-freeness of \(\widehat{\mathbb Z}\) yields \(D\alpha=v_2N_{K/\mathbb Q}(r_i)\) and \(D\beta=v_3N_{K/\mathbb Q}(r_i)\). An ordinary integer divisible by \(D\) in \(\widehat{\mathbb Z}\) is divisible by \(D\) in \(\mathbb Z\). Thus \(\alpha,\beta\) are ordinary integers. The resulting diagonal rational \(z\) must be an actual root of \(P\), since a nonzero rational is a unit at almost every prime. The four compulsory shifts already excluded such a rational endpoint. This rules out finite mixtures of algebraic local centers, including every center with a diagonal rational positive power. General nonalgebraic centers remain open.

### A restriction at every exponent prime

For each fixed positive integer \(k\), only finitely many primes \(p\ge5\) can satisfy \(z_p\equiv k\pmod p\). Otherwise choose \(t\) such primes with \(2^t>k+2\). All sufficiently late endpoints have \(n-k\) divisible by their product. Similarly an infinite valuation at one prime contradicts the bound by taking a large prime power.

There is an additional restriction on the **input exponents**. For every input prime \(q\), the pair \((\alpha_q,\beta_q)\) cannot equal a pair of ordinary nonnegative integers, even if all other coordinates are unrestricted. Suppose it equals \((r,s)\). For each fixed \(e\), sufficiently late endpoints have \(q^e\mid A-r,B-s\). Eventually \(A\ge r,B\ge s\), since any smaller value is in a finite set and cannot converge to the required coordinate. Put \(k=5005\,2^r3^s\), \(d=q^e\), and factor \(n=kx^d\). For this fixed \(e\), the base \(x\) tends to infinity. Inequality (1) with \(D=1\) then gives \(2^{e+1}\tau(k)\le k+2\). Taking \(e\) large contradicts this. This eliminates every construction that assigns, at even one exponent prime, an ordinary exponent pair from a genuine endpoint.

More generally, for any fixed \(r,s\ge0\) eventually below \(A,B\), the supernatural gcd
\[
 g_{rs}=\prod_q q^{\min(v_q(\alpha_q-r),v_q(\beta_q-s))}
\]
is an ordinary positive integer. Each finite divisor \(d\) of this product gives the same argument, so \(2^{\tau(d)}\tau(k)\le k+2\). Infinite support or an infinite valuation would contradict this by making \(\tau(d)\) arbitrarily large. When both exponents tend to infinity this applies to every nonnegative pair \(r,s\). The augmented inequalities (1) and (2) apply to each \(d\mid g_{rs}\) and each fixed \(D\) whose divisibility is forced along the subsequence. General nonalgebraic centers satisfying these conditions remain unresolved.

The bounded-coordinate calculation gives a further finite obstruction. At least one of the five input primes 2, 3, 5, 7, 11 must have an exponent coordinate outside the ordinary integers from −3 through 3. The coordinate pairs with both entries nonnegative have already been ruled out. Matching the remaining pairs to the original five prime powers leaves two possible states. In both cases the exact 2- and 3-primary exponent components and the original congruences at 5, 7, 11 force a further prime at a failing shift. [Direct bounded-coordinate check](verify_modular.py)

## Replay

From this directory, compile and run the following commands. All certifying Python scripts use the standard library with assertions enabled.

~~~sh
c++ -O3 -std=c++17 cells.cpp -o cells
./cells >cells.txt
c++ -O3 -std=c++17 scan.cpp -o scan
./scan 55440 55440 400000 6000 35 24 cells.txt aurif.live aurif.leaves
python3 verify.py
python3 complete.py
python3 verify_extra.py
c++ -O3 -std=c++17 vulnerable.cpp -o vulnerable
./vulnerable <aurif.live >vulnerable.txt
c++ -O3 -std=c++17 modular.cpp -o modular
./modular vulnerable.txt modular.tsv 200000 1500 200000 3 2 13 5 2 3 7 23 17 19 11 2 5 2 7 3
python3 verify_modular.py
python3 points.py
python3 verify_rays.py
python3 verify_18.py
~~~
