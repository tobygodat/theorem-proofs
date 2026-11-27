# A fourteenth prime cofactor for Erdős problem 647

A candidate satisfies \(\tau(n-k)\le k+2\) for every positive \(k<n\). Use the previously proved implication \(360360\mid n\) for candidates above \(10^5\). Let \(D_k\) be the full part of \(n-k\) supported on \(2,3,5,7,11,13\).

## Checking the thirteen shapes

Set \(K=(1,2,3,4,5,6,8,9,10,12,18,20,24)\). Every \(k\) divides \(360360\). An exponent can rise above its value in \(k\) only when \(v_p(k)=v_p(360360)>0\). These shifts admit at most one rising prime each. Since \(4\tau(k)>k+2\), the integer \(u=(n-k)/D_k\) has at most three divisors. In
\[
(D_k/k)u=n/k-1
\]
reduce modulo 7 if the rising prime is 2 or the multiplier is 1. Use 11 when the rising prime is 3 or 5. The modulus divides \(360360/k\), the multiplier is a quadratic residue and \(-1\) is a nonresidue. This excludes 1 and squares. Thus \(u\) is prime and \(2\tau(D_k)\le k+2\).

Testing all 5,400 lifts of \(360360\) modulo \(2^6 3^5 5^3 7\cdot11\cdot13\) leaves 2,750 residues and 40 joint denominator profiles. An exponent reaching one of the first three modulus caps already breaks the divisor budget at that shift. The enumeration gives \((D_8,D_{24})=(8,24)\) or \((16,96)\). Thus \(16\mid n\) or \(n\equiv56\pmod{64}\). The individual options, including the individually allowable \(D_{24}=48\), are in [profiles.txt](profiles.txt).

## A disjunction at 16, 56 and 120

Every candidate \(n>10^5\) has a prime cofactor at one additional shift. Above \(30{,}000{,}000\), this prime and the original thirteen are distinct.

| Condition | Shift \(k\) | Form of \(D_k\) | Minimum \(\tau(D_k)\) |
|---|---:|---|---:|
| \(16\mid n\) | 16 | \(2^e,\ e\ge4\) | 5 |
| \(n\equiv56\pmod{128}\) | 56 | \(2^e7^f,\ e\ge7,\ f\ge1\) | 16 |
| \(n\equiv120\pmod{128}\) | 120 | \(2^e3\,5^f,\ e\ge7,\ f\ge1\) | 32 |

The last two rows exhaust \(n\equiv56\pmod{64}\). The valuation at 3 in the last row is 1 because \(9\mid n\). In every row \(4\tau(D_k)>k+2\). To show \(u=(n-k)/D_k\) is prime, it remains to exclude 1 and squares.

* At 16, reduce \(2^eu=n-16\) modulo 3 for even \(e\) and modulo 5 for odd \(e\). In each case \(u\) is a nonresidue.
* At 56, \(2^{e-3}7^{f-1}u=n/56-1\). The primes 2 and 7 are both nonresidues modulo 5 and modulo 11. Both moduli divide \(360360/56\). For odd \(e+f\) use 5, where \(-1\) is a square. For even \(e+f\) use 11, where \(-1\) is a nonresidue.
* At 120, \(2^{e-3}5^{f-1}u=n/120-1\). The primes 2 and 5 are both nonresidues modulo 3 and modulo 13. Both moduli divide \(360360/120\). For even \(e+f\) use 3. For odd \(e+f\) use 13.

Now \(2\tau(D_k)\le k+2\) gives \(D_k\le245760\) in all three rows. At \(n>30{,}000{,}000\) every prime cofactor exceeds 120. A common prime at two shifts would divide their positive difference, at most 119.

## Choosing the shift-120 branch

When \(n\equiv120\pmod{128}\), each residue in the following table forces a **fifteenth prime cofactor** for sufficiently large candidates.

| Residues | Additional shifts, respectively |
|---|---|
| \(n\equiv9,18\pmod{27}\) | 36, 72 |
| \(n\equiv5,10,15\pmod{25}\) | 30, 60, 15 |
| \(n\equiv7,14,21,28,42\pmod{49}\) | 7, 14, 21, 28, 42 |

In the first row \(D_{36}=4\cdot3^e\) or \(D_{72}=16\cdot3^e\) with \(e\ge3\). The nonresidue test uses 11 or 13 respectively. In the second row \(D_k/k=5^{e-1}\) with \(e\ge2\), and 11 works throughout. In the last row \(D_k/k=7^{e-1}\) with \(e\ge2\), and 3 works throughout. Each row gives \(4\tau(D_k)>k+2\), so the nonsquare test forces a prime. Then \(2\tau(D_k)\le k+2\) bounds its complementary factor. A genuine candidate can have fifteen prime cofactors. This table identifies the extra requirements.

The computation uses
\[
 n\equiv-8\pmod{256},\quad n\equiv0\pmod{27},\quad
 n\equiv-30\pmod{125},\quad n\equiv0\pmod{7\cdot11\cdot13}.
\]
Equivalently \(n\equiv658377720\pmod{864864000}\). The ordered denominators at \(K\) followed by 120 are
\[
 1,2,3,4,5,6,16,9,10,12,18,100,96,9600.
\]
The lift \(n\equiv20\pmod{25}\) reduces the prime forms at 20 and 120 without forcing another prime at 15, 30 or 60. The broad numerical grid allows all lifts at 7. The sharpness construction below takes the zero lift there.

The exhaustive runs also use \(n\equiv70\pmod{125}\), equivalently the 5-adic template \(-55\). The fourteen denominators stay the same. In fact, on the displayed 2-adic branch with \(27\mid n\) and \(n\equiv20\pmod{25}\), these two lifts are the natural choices. A lift of 20 modulo 125 makes \(\tau(D_{20})\ge12\), too large for a prime cofactor. A lift of 120 makes \(\tau(D_{120})\ge64\), also too large. A lift of 45 forces an additional prime at \(k=45\), since \(D_{45}=9\cdot5^e,\ e\ge3\), and the nonresidue test works modulo 11. This leaves 70 and 95 if no additional prime is to be forced at that shift.

## Exact comparison of the singular series

For \(n=R+Mt\), the forms are \(F_k(t)=(R+Mt-k)/D_k\). All are protected units at \(p\mid M\). At \(p\nmid M\) the number \(\nu(p)\) of distinct roots of their product is the number of different shift residues modulo \(p\). For \(j\) forms write
\[
 \mathfrak S=\prod_p(1-\nu(p)/p)(1-1/p)^{-j}.
\]
Fixing a nonroot residue at an extra prime multiplies this series per remaining index by \(p/(p-\nu(p))\) and restricts the indices searched. For the thirteen forms, \(\nu(17),\nu(19),\nu(23)=11,11,12\), and \(\nu(p)=13\) for larger primes. The gains at \(17,19,23,29,31,37\) decrease in that order, including per unit of log modulus. These primes define the search wheels.

For fourteen forms on common wheel prime support through 13, the shift-120 series exceeds the shift-16 series by \(22528/13125\) and the shift-56 series by \(2288/2125\). These are exact finite ratios because the root counts coincide at primes above 120. The shift 120 collides with an existing shift modulo 17, 19, 23, 29, 37 and 59. With wheel prime support through 31, the respective ratios are \(16/15\) and \(429/425\). Through 37 they are \(46/45\) and \(3289/3400\). The thirteen-form series itself is common to all protected profiles on the same wheel prime support. Counts predicted using \(\mathfrak S\prod 1/\log F_k(t)\) are heuristic.

## Sharpness for any fixed set of sieve primes

**Proposition.** For every finite prime set \(P\) containing the first six primes there are arbitrarily large \(n\) on the selected CRT branch for which
\[
 4\tau((n-k)_P)\le k+2\qquad(1\le k<n,\ k\notin K\cup\{120\}).
\]
At the fourteen exceptional shifts the \(P\)-parts equal the displayed denominators and \(2\tau((n-k)_P)\le k+2<4\tau((n-k)_P)\). Thus fourteen is sharp for forcing cofactors with at most three divisors by this fixed-prime test.

Let \(r(k)\) be \(k\) stripped of all factors 2 and 5. Put
\[
 D(k)=2^{v_2(k+8)}5^{v_5(k+30)}r(k).
\]
The positive \(k\) with \(4\tau(D(k))>k+2\) are exactly the fourteen exceptions. For \(1\le k<2^{18}\), [sharpness.py](sharpness.py) counts the divisors of \(k\) coprime to 10 and multiplies by the two valuation factors.

For the tail, \(\tau(r)\le2r^{1/3}\) when \((r,10)=1\). The maxima of \((a+1)^3/p^a\) for \(p=3,7\) are \(3,8/7\), and all \(p\ge11\) have maximum 1, as seen from consecutive ratios. Take \(2^j\le k<2^{j+1}\) with \(j\ge18\). Because \(k+30<2^{j+2}\) and \(5>4\), the two exponent factors are bounded by \(j+2\) and \((j+4)/2\). Hence
\[
 4\tau(D(k))\le4(j+2)(j+4)k^{1/3}\le k.
\]
Indeed \(4(j+2)(j+4)\le2^{2j/3}\) holds at \(j=18\) and the growth ratio on the left is at most \((21/20)^2<2^{2/3}\).

For each \(p\in P\) use its least power \(p^{e_p}>H+30\). Modulo those powers set \(n\equiv-8\) at 2, \(n\equiv-30\) at 5 and \(n\equiv0\) elsewhere. Choose the CRT representative in \([M,2M)\) for \(M=\prod_{p\in P}p^{e_p}\). At \(k\le H\), \((n-k)_P\) divides \(D(k)\), and equality holds at the fourteen exceptional shifts for \(H\ge120\). For \(k>H\), \(M=O_P(H^{|P|})\) and \(4\tau((n-k)_P)\le4(1+\log_2(2M))^{|P|}=o_P(H)\). This proves the proposition. The same construction with 55 replacing 30 in the 5-adic offset works for the second lift. The finite enumeration gives the same fourteen exceptions and denominators, and \(k+55<2^{j+2}\) suffices for the tail. The permitted rough cofactors can still have too many divisors at actual shifts.
