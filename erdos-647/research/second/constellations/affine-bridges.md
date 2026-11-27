# Prime transfers through ineligible integers

The ordinary transfer theorem uses \(360360\mid N,X\) at both ends. An intermediate integer can still carry a large prime at a labelled slot while failing this divisibility. This permits one extra affine map, and suggests two new families of trial integers. These families can be tested even when the intermediate prime identities needed for an actual chain do not all hold.

## The unique nonzero translation

Use all 47 allowed \((k,d)\) pairs. A labelled prime at an arbitrary positive integer \(Y\) means \(Y-k=dq\) with \(q>13\) prime. A transfer from \((k,d)\) to \((j,e)\) has equation
\[
 bY=aN+c,\qquad a/b=e/d\text{ in lowest terms},\qquad c=bj-ak .
\]
Suppose two distinct primes are transferred between the same integers. Write the second identity as \(Y=g(N-\ell)/f+s\). Subtracting gives
\[
 N(ef-gd)=efk-gd\ell+df(s-j).
\]
The absolute value of the right side is at most \(360\cdot245760^2=21\,743\,271\,936\,000\). Above that bound the two slopes agree, and so do the intercepts. This step does not require divisibility of either integer by \(M=360360\).

Group the 2,209 individual transfers by their reduced triples \((a,b,c)\). Across all shape labels, exactly 50 nonidentity triples can carry two distinct shifts. Forty-eight are pure dilations with prime factors among \(2,3,5\). The other two are
\[
 T(N)=\frac{9(N+8)}{16},\qquad T^{-1}(Y)=\frac{16Y}{9}-8 .
\]
The map \(T\) takes the cofactors at \((8,16),(24,96)\) to the ones at \((9,9),(18,54)\). In particular it actually carries two certified primes from \(N_0=77\,733\,076\,741\,658\,784\,646\,200\). Multiples of 360 at both endpoints exclude either translated map. Among two-step compositions of any of the 50 maps from one multiple of \(M\) to another there are 275 possible reduced images. All are pure dilations and their maximum ratio height is 144. [Exact list computation](bridges.py) · [Finite arithmetic](bridges.json) · [Certified source primes](certified.json)

I also removed the divisibility and branch restrictions at **all intermediate vertices** of the two-prime graph. A vertex can donate any of the 47 labelled forms, including forms from different branches. Above the determinant bound the 50 maps exhaust the possible images. The program directly enumerates all target labels for every source cofactor below that bound. An edge requires two distinct shared cofactors. Possible pseudoprimes can only enlarge the computed graph. Starting from the union of both local source collections, 23,376 distinct integers, the queue exhausted **1,135,700 vertices**, including 487,621 ineligible intermediates. Its six fourteen-test survivors were already seeds. The smallest visited integer was \(104\,480\,690\,581\,667\,400\), above the determinant bound. [Code](unrestricted.cpp) · [Closure counts](unrestricted.log) · [Survivors](unrestricted-hits.tsv)

From \(N_0\) alone the unrestricted two-prime closure has 59 possible vertices, including 31 ineligible ones. Its sole fourteen-test survivor is \(N_0\). [Source component](unrestricted-single.log)

## Two dilations around different centres

Apply \(T\), any sequence of pure two-prime dilations with combined ratio \(\lambda=a/b\), and finally \(T^{-1}\). The endpoint satisfies
\[
 X+8=\lambda(N+8).
\]
When \(N,X\) are multiples of \(M\), \(45045\mid a-b\). Both \(N+8\) and \(X+8\) are coprime to 3 and 5, whereas every prime in the reduced \(\lambda\) belongs to \(\{2,3,5\}\). Thus \(\lambda\) is a power of 2 whose exponent is divisible by \(\operatorname{ord}_{45045}(2)=60\).

In the reverse orientation use \(T^{-1}\), the pure dilations, and \(T\), obtaining
\[
 2X-9=\lambda(2N-9).
\]
Now \(80080\mid a-b\), the quantities on the two sides before scaling are odd and coprime to 5, and \(\operatorname{ord}_{80080}(3)=60\). Thus \(\lambda=3^{60t}\). In both cases \(t\) is an integer. There are no integral negative-exponent images above \(10^{22}\) among the 23,376 seeds tested. The formulas classify this one translated excursion with pure intermediate dilations. More general interleavings of \(T,T^{-1}\) belong to the graph search above.

For each seed, independently test the two positive-exponent families
\[
 X_t=2^{60t}(N+8)-8,\qquad Y_t=\frac{3^{60t}(2N-9)+9}{2}.
\]
They preserve \(M\)-divisibility. The dyadic family enters the shift-120 branch for every \(t\ge1\). For the ternary family the 2-adic branch is recomputed.

| Constructed integers | Number for \(1\le t\le256\) | Survived the compulsory small-divisor sieve | Outcome |
|---|---:|---:|---|
| \(X_t\) | 5,984,256 distinct | 12 | Each has a concrete divisor-count violation at a secondary shift |
| \(Y_t\) | 5,984,256 distinct | 38 | Nineteen fail the 2-adic class and nineteen have a secondary violation |

The largest integers were 15,457 and 24,442 bits respectively. These eliminations use proper divisors and factor-count lower bounds. The code also has a Fermat stage, which these runs never reached. For the dyadic example from \(N=11\,683\,252\,428\,010\,925\,481\,720,\ t=150\), the full prime powers collected at \(k=7\) have product \(5453\) and eight divisors. The remaining coprime factor exceeds 1, so \(\tau(X_t-7)\ge16>9\). [Dyadic run](lifted-search.json) · [Ternary run](ternary-search.json) · [Implementation](lifted_search.py)

## Excluding all exponents on an individual ray

Write \(z_t=(CG^t-s)/u\) for the appropriate integers \(C,G,s,u\). For each prime \(p\) with \(G^L\equiv1\bmod p\), sieving a compulsory shift excludes full classes of \(t\bmod L\). The dyadic run uses \(L=27720\), the ternary run \(L=10080\). The ternary calculation includes the 2-adic branch restriction, whose period divides sixteen. A prime bound of 1999 alone excludes 3,096 entire positive dyadic rays and 612 ternary rays. [Dyadic classes](sandwich.json) · [Ternary classes](ternary-rays.json)

A second test uses all \(\tau(z_t-k)\) inequalities for \(k\le H\). Fix a residue \(t\bmod L\). For each \(p\le B\), take the highest power \(p^e\le65536\) for which \(G^L\equiv1\bmod p^e\). When \(u=p=2\), test modulo \(2p^e\) before division. At the prime dividing \(G\), the large exponent fixes the residue directly. This determines a divisor \(d\mid z_t-k\) by multiplying the prime powers justified by the class. If \(2\tau(d)>k+2\) and \(z_t-k>B^{k+1}\), every member of the class fails. Indeed, a prime outside the support of \(d\) doubles its divisor count. If all primes of \(z_t-k\) are in that support, \(\tau(z_t-k)\le k+2\) implies \(\Omega(z_t-k)\le k+1\) and \(z_t-k\le B^{k+1}\). The implementation verifies the required global size inequality for all \(t\ge257\). The finite search settles \(t\le256\).

With \(B=1999,\ H=128\) this excludes another 18,436 dyadic rays and 19,747 ternary rays. The remaining exponent classes can be lifted to longer periods and tested at further shifts by the same argument. [Dyadic period calculation](lifted-cover.log) · [Ternary period calculation](ternary-cover.log) · [Exact covering code](periodic_middle.cpp)

Increasing the divisor-count window to \(H=800\), using \(B=20011\), and lifting only the surviving exponent classes gives the following cumulative results. Each row counts whole positive-exponent rays settled by the finite and periodic proofs together.

| Family | Final period | Entire rays excluded | Rays retaining classes | Remaining exponent classes |
|---|---:|---:|---:|---:|
| \(2^{60t}(N+8)-8\) | 8,288,280 | **22,303 of 23,376** | 1,073 | 89,351 |
| \((3^{60t}(2N-9)+9)/2\) | 1,441,440 | **22,519 of 23,376** | 857 | 42,920 |

The dyadic refinement multiplies the initial period first by 13 and then by 23. The ternary refinement uses 11 and 13. Each child class is tested with every applicable prime power. The number of surviving dyadic classes rose from 24,999 to 89,351 at the last lift while 16 more whole rays were closed. [Dyadic final lift](lifted-lift23.log) · [Ternary final lift](ternary-lift13.log) · [Independent checks of divisor masks](cover-audit.json)

To try producing a witness from the surviving classes, take their first 32 exponents at or above 257. At each exact exponent all primes through 5003 are available irrespective of their order modulo the period. Every one of 2,859,232 dyadic points and 1,373,440 ternary points has a certified short-shift obstruction of the same divisor-count type. The remaining periodic classes still have infinitely many untested exponents. [Dyadic points](dyadic-points.log) · [Ternary points](ternary-points.log)

## Replay

The main report gives the C++ build commands. The included source files freeze the exact seed snapshot.

~~~sh
python3 -B bridges.py
./unrestricted shapes.txt < combined-seeds.txt
python3 -B lifted_search.py combined-seeds.txt --family dyadic --horizon 256 --prime-bound 5003
python3 -B lifted_search.py combined-seeds.txt --family ternary --horizon 256 --prime-bound 5003
python3 -B sandwich.py combined-seeds.txt --family dyadic --period 27720 --masks lifted-live.gz > sandwich.json
python3 -B sandwich.py combined-seeds.txt --family ternary --period 10080 --masks ternary-live.gz > ternary-rays.json
gzip -dc lifted-live.gz | ./periodic_middle 2 27720 1999 128 hex 1 > lifted-sparse.tsv
./periodic_middle 2 27720 20011 800 sparse 1 < lifted-sparse.tsv > lifted-deep.tsv
./periodic_middle 2 27720 20011 800 sparse 13 < lifted-deep.tsv > lifted-lift13.tsv
./periodic_middle 2 360360 20011 800 sparse 23 < lifted-lift13.tsv > lifted-lift23.tsv
./periodic_middle 2 8288280 5003 800 points 32 < lifted-lift23.tsv
gzip -dc ternary-live.gz | ./periodic_middle 3 10080 1999 128 hex 1 > ternary-sparse.tsv
./periodic_middle 3 10080 20011 800 sparse 1 < ternary-sparse.tsv > ternary-deep.tsv
./periodic_middle 3 10080 20011 800 sparse 11 < ternary-deep.tsv > ternary-lift11.tsv
./periodic_middle 3 110880 20011 800 sparse 13 < ternary-lift11.tsv > ternary-lift13.tsv
./periodic_middle 3 1441440 5003 800 points 32 < ternary-lift13.tsv
python3 -B cover_audit.py
~~~
