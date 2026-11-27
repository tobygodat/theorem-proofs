# Changing the prime at a single intermediate integer

Let \(N,X\) be multiples of \(M=360360\). An intermediate \(Y\) can carry one prime from \(N\) and a different one to \(X\), even if \(Y\) itself violates the necessary congruences. Write the two steps as
\[
 Y=e(N-k)/d+j,\qquad X=g(Y-\ell)/f+s,
\]
with all four labelled slots from the 47-pair shape table and \(j\ne\ell\). After composing and reducing the slope, write \(bX=aN+c\) with \(\gcd(a,b)=1\). Clear both original denominators before checking that the reduced intercept \(c\) is an integer multiple of \(M\). Exhausting all choices gives 1,383 formal endpoint maps, including the identity. **548 have nonzero translation**, arising from 1,076 different slot patterns. Reduced multiplier height can reach 1,677,721,600. The smallest translated slope heights include \(10/21\), \(21/10\), \(25/28\), and \(28/25\). [Composition](two_leg.py) · [Computed counts](two-leg.json) · [Translated patterns](two-leg-patterns.txt)

For a certified example take \(N=151\,926\,158\,466\,270\,590\,121\,720\). Then
\[
\begin{aligned}
 q&=(N-3)/3=50\,642\,052\,822\,090\,196\,707\,239,\\
 Y&=15360q+120=777\,861\,931\,347\,305\,421\,423\,191\,160,\\
 r&=(Y-10)/50=15\,557\,238\,626\,946\,108\,428\,463\,823,\\
 X&=15360r+120=238\,959\,185\,309\,892\,225\,461\,204\,321\,400.
\end{aligned}
\]
Both \(q\) and \(r\) have recursive Lucas certificates. In this case \(X=1572864N-4684680\). It passes nine necessary tests and fails at \(k=1\), with eight divisors. Across the 23,376 seeds this search found 16,683 paths surviving both primality screens, landing at 16,498 different destinations. For an actual prime at each end the full small-prime part is exactly the displayed denominator. Searching the \(2,3,5,7\) components of these destinations over \(10^{22}<n\le10^{32}\) tested 6,462,682 integers, none passing thirteen tests. [Example certificates](two-example-certificate.json) · [Exact endpoint results](two-example-verified.json) · [Bridge census](translated-two-leg.json) · [Component search](translation-lattice.log)

To cover every potential two-step image, one may drop both intermediate primality requirements. For \(N=Mv\), a reduced map is integral and gives a multiple of \(M\) precisely when \(av+c/M\equiv0\bmod b\). Start at every seed, test its formal images, expand new endpoints passing at least eight screens, and continue through any number of two-step moves. Without a height cutoff this exhausted 7,248,720 image occurrences, 1,296,334 with nonzero translation. The smallest tested image exceeded \(3\cdot10^{18}\). No new endpoint passed fourteen tests. Both newly emitted thirteen-test endpoints were ordinary doubles. [Complete search log](two-leg8.log) · [Code](two_leg_search.cpp)

One is \(45\,762\,873\,702\,104\,300\,742\,000\), obtained by doubling a twelve-prime seed from the second construction search. It has exactly thirteen compulsory primes and first fails at \(k=7\) with 16 divisors. Its full certificate finds 36 violating shifts. The other double is the ten-prime-transfer example in the main report. [Exact thirteen-prime result](new-double-verified.json) · [Whole-integer certificate](new-double-whole.json) · [Every violation](new-double-result.json)

## Maps impossible for every source

All target images satisfy \(X\equiv Mr\bmod aM\) with \(r\equiv(c/M)b^{-1}\bmod a\). For any shift \(k\), put \(d=\gcd(Mr-k,aM)\), \(T=\tau(d)\). If \(2T>k+2\), any prime divisor of \(X-k\) outside \(d\)'s support proves failure. If all its prime divisors occur in \(d\), let \(E\) be the greatest exponent in \(d\) and \(p\) its greatest prime divisor. Adding \(w\) prime factors counted with multiplicity increases the divisor count to at least \(T(1+w/(E+1))\), by expanding the product of the exponent ratios. Thus any passing value must have
\[
 X-k\le d\,p^{\lfloor(k+2)(E+1)/T\rfloor-(E+1)} .
\]
A negative exponent means \(T>k+2\), which already excludes the image. Using \(1\le k\le2000\) proves **73 of the 548 translated maps impossible for every target above \(10^{22}\)**. This includes fourteen of the twenty-five integer affine maps, all excluded at shift 120. The other eleven integer maps have \(c=-4684680\), with \(196608\le a\le4718592\). [All 73 small certificates](map-obstructions.json) · [Integer proof calculation](map_obstructions.py)

For the remaining eleven, iterate \(X_{t+1}=aX_t+c\) from every seed for \(1\le t\le256\). The iterates are in the shift-120 class. For each \(17\le p\le5003\) prime, pull every forbidden shift back \(t\) times under \(u\mapsto a^{-1}(u-c)\bmod p\). Of 65,826,816 seed-map-exponent combinations, 22 avoid these proper divisors. All 22 fail a divisor-budget or Fermat test. [Integer affine search](integer_rays.cpp) · [Complete log](integer-ray.log)

## Admissible simultaneous prime patterns

For a translated map with a fixed bridge pattern, ask whether **all fourteen cofactors at both endpoints** form an admissible system of 28 linear forms. Among the 548 maps, **316 admit at least one such bridge and profile pair**. For the other 232 every bridge and profile pair has a local obstruction. The preceding count of 73 concerns the whole divisor inequality at the destination, which is a different test.

Take \(N=M(s_0+bh)\), \(X=M(t_0+ah)\), with \(bt_0=as_0+c/M\). At \(p=2,3,5,7\), a denominator profile demands \(v_p(N-k)=v_p(d)\) at each slot. For an endpoint let \(e\) be the highest required exponent. Choosing a slot with this exponent reduces the allowed residues modulo \(p^{e+1}\) to at most \(p\) possibilities. Intersect their inverse images for the two endpoints by CRT. Applying this computation to the 500-profile superset leaves 415 individually locally realizable profiles before pairing. The two bridge slots must have exactly the prescribed complements in the selected profiles.

The primes 11 and 13 already divide \(M\) and divide none of the shifts. At \(p=17,19,23\) test every \(h\bmod p\) directly. Above 28 the primitive forms have at most 28 roots in total. Thus these tests decide local admissibility for a fixed pair. The calculation stores a source and target progression for each admitted map. A separate verifier checks the 28 primitive affine forms, their distinct rational roots, all protected primes, both branch conditions, and the intermediate identities. [Classification](joint_admissibility.py) · [316 explicit CRT witnesses](joint-admissibility.json) · [Independent replay](verify_joint.py)

For example the smallest admitted slope \(10/21\) satisfies \(21X=10N+360360\). One class is
\[
 \begin{aligned}
 N&=3435478791184440+5181180202598400t,\\
 X&=1635942281533560+2467228667904000t.
 \end{aligned}
\]
Here \(N\) uses extra shift 56 with complement 57344 and \(X\) uses extra shift 120 with complement 30720. The intermediate slots are \((24,24)\) and \((9,27)\). Dickson's conjecture would give infinitely many simultaneous fourteen-prime endpoints for each admitted map. The original problem imposes many additional divisor inequalities at each endpoint. [Verified coefficients](joint-replay.json)

## Replay

~~~sh
python3 -B two_leg.py --maps > two-leg-maps.txt
python3 -B two_leg.py --translated-patterns > two-leg-patterns.txt
python3 -B map_obstructions.py
python3 -B joint_admissibility.py > joint-admissibility.json
python3 -B verify_joint.py
python3 -B bridge_examples.py combined-seeds.txt
./two_leg_search 8 two-leg-maps.txt < combined-seeds.txt
./integer_rays integer-maps.txt < combined-seeds.txt
python3 -B certify_route.py --check two-example-certificate.json
python3 -B certify_route.py --check new-double-certificate.json
python3 -B ../../construction/whole.py --check new-double-whole.json
~~~
