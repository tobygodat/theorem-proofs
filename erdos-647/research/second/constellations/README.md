# Transferring compulsory primes in Erdős problem 647

**No witness to the original problem was found.** Complete one-prime transfer closures from 163 high-scoring seeds contain at most **49,722,777 integers**. No height limit was imposed. The only integers in those closures passing all fourteen compulsory tests were six starting points, each having 29–39 verified violating shifts. [First half of the closure](high0-connected.log) · [Second half](high1-connected.log) · [Whole-shift results](recent-whole.json)

The integer \(N_0=77\,733\,076\,741\,658\,784\,646\,200\) has all fourteen required primes and 35 violations. From this one seed alone the complete single-prime closure reached 723,748 possible vertices over 512 steps, including a 99-digit integer. Requiring two shared primes at every step, while allowing even ineligible intermediate integers, exhausts 1,135,700 vertices from 23,376 seeds. The same six previously known fourteen-prime configurations survive. [Single source](single-one.log) · [Unrestricted intermediates](unrestricted.log)

Two derived exponential constructions permit global ray exclusions. Every positive exponent is ruled out on 22,303 of 23,376 tested dyadic rays and 22,519 ternary rays. A different two-step construction yields 548 translated maps. Of these, 316 admit explicit progressions with locally admissible prime conditions at both endpoints. [Exponential constructions](affine-bridges.md) · [Two-leg constructions and independent CRT verification](two-leg.md)

## Which primes can transfer

Let \(M=360360\), and let \(D_k\) be the part of \(n-k\) supported on \(2,3,5,7,11,13\). Every solution above \(10^5\) is a multiple of \(M\). The primary shifts are
\[
 K=\{1,2,3,4,5,6,8,9,10,12,18,20,24\}.
\]
A fourteenth shift is 16 when \(16\mid n\), 56 when \(n\equiv56\bmod128\), and 120 when \(n\equiv120\bmod128\). The other 2-adic classes fail the primary conditions. In these fourteen positions \(q_k=(n-k)/D_k\) must be prime and \(2\tau(D_k)\le k+2\). There are 47 possible pairs \((k,D_k)\) across all branches. Every \(k\) divides \(n\) on its designated branch. Every permitted \(D_k\le245760\). The primes in different slots are distinct once \(n>30\,000\,000\). [Proof of the shapes](../../prime-branches/obstruction.md) · [Input table](shapes.txt)

Suppose \(q=(N-k)/d=(X-j)/e\) occurs at both integers. Write \(a=e/\gcd(d,e)\), \(b=d/\gcd(d,e)\). Then
\[
 bX=aN+c,\qquad c=bj-ak,\qquad M\mid c .
\]
In all \(47^2=2209\) ordered comparisons the last condition forces \(c=0\). There are 76 possible nonidentity reduced ratios \(a/b\), every entry at most 24. Their prime factors are among \(2,3,5,7\). A common prime on any designated pair therefore forces \(X/N=j/k=e/d\). This applies to distinct integers of arbitrary size in the stated domain. One-step searches beyond ratio height 24 cannot acquire a compulsory prime from another compulsory prime. [Exhaustive arithmetic](transfer.py) · [All ratios and overlap bounds](transfer.json)

For a fixed ratio \(r\), count the distinct pairs of shifts with \(j=rk\) and divisible complement \(e=rd\). Restrict both endpoints to one of their actual branches. Ten is the largest possible count and it occurs only for \(r=2,1/2\). Every ratio involving 7 has upper bound one. Thus **any path carrying two primes at every step preserves the whole cofactor outside \(2,3,5\)**, including the valuation at 7. Repeated single-prime transfers preserve the cofactor outside \(2,3,5,7\).

The ten-prime bound is attained by
\[
 N=2\,144\,679\,348\,230\,445\,147\,521\,400,\qquad
 2N=4\,289\,358\,696\,460\,890\,295\,042\,800.
\]
At \(N\) the successful shifts \(1,2,3,4,5,6,8,9,10,12\) supply the identical primes at twice those shifts of \(2N\). The two integers pass 12 and 13 of their fourteen tests, respectively. The earlier multiplier scan visited the double. It reported a prefix length of at most seven for its new images. The full certification gives
\[
 2N-9=3^2\cdot2999\cdot174703\cdot8098931\cdot112316957,
 \qquad \tau(2N-9)=48>11.
\]
There are exactly 36 violations at \(2N\). [Recursive Lucas certificates](certificates.json) · [Every violating shift at the double](doubled-whole-replay.json) · [Earlier multiplier experiment](../../construction/README.md)

## Prime progressions and Cunningham chains

For four compulsory cofactors \(q_i\) of the same integer, suppose \(q_i\equiv r\bmod t\). Each point \((D_i,k_i)\) satisfies \(n\equiv rD_i+k_i\bmod t\). Consequently, for any three,
\[
 t\mid (D_i-D_j)(k_\ell-k_j)-(k_i-k_j)(D_\ell-D_j).
\]
Enumerate the 500 profiles obtained by allowing all compatible primary 2-adic choices, at most one lift among 9 and 18, at most one among 5, 10 and 20, and every permitted extra denominator. These profiles contain every actual profile. The largest absolute determinant is 5,641,152. The largest number of collinear points off the line \(D=k\) is three. Therefore **if \(t>5\,641\,152\) and at least four cofactors occupy one residue modulo \(t\), all of them have \(D_i=k_i\)**. There are thirteen off-diagonal lines that can hold triples in the profile superset. [Integer enumeration and maximum-attaining triple](geometry.json) · [Proof calculation](geometry.py)

Let \(g=\gcd(t,k_2-k_1,\ldots,k_s-k_1)\). On the diagonal,
\(t\mid(r+1)(k_i-k_1)\), so \(t/g\mid r+1\) and \(t/g\mid n\). For any four diagonal shifts the gcd of the differences is at most six. Thus any such dense prime-progression data supply a common divisor of \(n\) at least \(t/6\). In particular, a prime modulus this large must itself divide \(n\), and the common residue is \(-1\).

For a first-kind Cunningham chain the numbers \(q_i+1\) have a common odd part and are related by powers of 2. For two terms in one candidate, take \(t\) to be the smaller of \(q_i+1,q_j+1\). This is larger than 245,760 in the target range. Since \(t\mid n+D_i-k_i,n+D_j-k_j\), it follows that \(D_i-k_i=D_j-k_j\). The ratio of the two terms after adding one is then exactly the inverse ratio of the denominators, so the odd parts of \(D_i,D_j\) are equal. Conversely, equal values of \((D_i-k_i,\operatorname{odd}(D_i))\) give the same odd part of \(q_i+1\). A single chain supplies at most five slots on the 16 branch and three on the other two branches. At least four chains are necessary on the 16 branch and at least seven on the 56 and 120 branches. These are counts of distinct odd parts. A published chain can cover only a portion of such a class. [Enumeration](geometry.json)

Tight additive constellations face a separate spacing constraint. Distinct denominators in a profile have larger-to-smaller ratio at least \(25/24\). Thus two different compulsory primes have larger-to-smaller ratio at least \((25/24)(n-120)/(n-1)\) in the target range. An ordinary prime cluster of relative span 4% cannot supply two.

### Inverting the published data

Nenad Micic's first-kind archive supplies 1,551,489 roots of chains of lengths 10–18. Its pinned compressed data have SHA-256 `eb52d19ed39acb1c3eb0e10e9918cd5cf2cdc518184a9d73ea3169d5d5c18a44`. Direct parsing found 15,860,253 distinct supplied terms and \(\gcd(p+1)=4290\) over the roots. [Author's data release](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-19-snapshot) · [Input statistics](roots-summary.json)

All supplied \(q\) are \(-1\bmod143\). If \(x=dq+k\) is a possible target, \(143\mid x\) forces \(d\equiv k\bmod143\). The 47-pair table admits only \(d=k\) in this congruence. Hence every possible target is literally \(k2^i(p+1)\). Conversely the scan forms every such product with the required divisibility. Indexing odd parts and powers of two gives four possible source columns, corresponding to the odd parts \(1,3,5,9\) of the diagonal shifts. Among the 1,001,122 target odd parts, every one receives a published term from exactly one column. No published primality claim is required to exclude a candidate. [Reverse index](roots.py)

| Reverse family | Distinct integers tested within that family | Result |
|---|---:|---|
| Published chain terms in a compulsory position | 11,217,122, including 11,214,624 above \(10^{22}\) | Thirteen passed eleven tests, zero passed twelve |
| Entire \(2,3,5,7\) components of all catalogue cores, \(10^{22}<n\le10^{32}\) | 1,000,403,780 | Zero passed thirteen |
| Entire components of 20,526 earlier seeds, same interval | 159,479,827 | Fifteen passed thirteen, one passed fourteen |
| All \(113\)-smooth multiples of \(360360\) divisible by every prime through 31, \(10^{22}<n\le10^{24}\) | 74,792,124 | Zero passed thirteen |

The families can overlap. The figures for positive tests in this table are upper bounds where the finite scanner uses Fermat screens. The catalogue example \(15\,386\,442\,979\,659\,341\,951\,022\,742\,080\) has exactly eleven successful compulsory tests and first fails at 7 with 32 divisors. The unique fourteen-prime case is \(N_0\). [Direct chain run](chain-run.txt) · [Catalogue component run](catalogue-run.txt) · [Seed component run](local-run.txt) · [Smooth component run](smooth-run.txt) · [Exact individual tests](certified.json)

The lattice computation writes \(n=h2^a3^b5^c7^d\) with \(\gcd(h,210)=1\). At a position \(k\), remove \(2,3,5,7\) from \(n/k-1\). This gives the required rough cofactor independently of which other positions use that same divisor of \(n\). Bitset intersection along the \(2\)-exponent joins four entries at odd scale \(s=3^b5^c7^d\), four at \(s/3\), three at \(s/5\), and two at \(s/9\). The extra entry uses the same column four exponents earlier for shift 16, or the \(s/7\) or \(s/15\) column at exponent zero for 56 or 120. This shares modular powers across integers. A final check applies the exact divisor budget at each slot. [Implementation](lattice.cpp) · [Independent enumeration of a complete small component interval](audit.json)

I also inverted every prime term supplied by seven OEIS files, including the arrays of \(i(p+1)-1\), the least \(u\) for which every \(2iu-1\) up to the recorded length is prime, and the two-sign arrays. Among 4,651 possible admissible integers above \(10^5\), the largest was \(6\,108\,013\,756\,316\,052\,060\,480<10^{22}\). [Run and input hashes](projective.json) · [Eight-prime array](https://oeis.org/A101769) · [Least projective scales](https://oeis.org/A124492) · [Two-sign arrays](https://oeis.org/A348348)

## Transfers from distant source shifts

At a source \(N\), for every \(1\le j\le J\) remove all prime powers through 997 from \(N-j\). Write \(N-j=Eq\) for the remaining cofactor. If a proper divisor or a Fermat witness excludes \(q\), discard it. Otherwise reconstruct every possible target \(X=Dq+k\) by the 47 shapes. Deduplicate the shifted integers for each source and intersect the prime claims that land at the same target. Thus the search includes every transfer in this family whose source multiplier \(E\) is 997-smooth and whose transferred prime is large enough to occur at a target above \(10^{22}\).

| Sources | Largest \(j\) | Positions | Source-target pairs | At least two supplied slots, including a nonzero translation |
|---|---:|---:|---:|---:|
| 98 previously certified candidates | 360,361 | 35,315,378 | 120,553 | 376 |
| 20,526 earlier candidate outputs | 8,192 | 168,148,992 | 952,934 | 253 |

There were 629 distinct source-target pairs in the last column across the two runs. Two had four supplied slots. One exact example has
\[
 N=1\,878\,698\,017\,458\,105\,296\,052\,600,\quad
 X=2\,504\,930\,689\,944\,140\,394\,376\,440,\quad
 3X=4N-3M.
\]
The source shifts \(270273,270276,270285,270288\) carry four certified primes to \(k=4,8,20,24\), with source multipliers \(3,12,15,72\) and target multipliers \(4,16,20,96\). The seed \(N\) need not have satisfied the large-offset inequalities to donate the displayed factors. The target passes five compulsory tests and already fails at \(k=1\). Integer scale doubling gave the only thirteen-test target in either offset run. [Four prime identities](audit.json) · [Wide-offset run](offset-wide.log) · [All-seed run](offset-local.log) · [Code](offsets.cpp)

## Unbounded transfer searches

For the unrestricted graph calculation, compute every compulsory \(q\) at each visited \(N\). Remove a shape if its exact small-prime part breaks the divisor budget, a prime through 251 properly divides the rough cofactor, or the base-2 Fermat congruence fails. For every surviving \(q\), generate every possible target \(Dq+k\) using the exact transfer table. Retain targets in the required 2-adic branch that are multiples of \(M\). Group by target and require the desired number of distinct shared slots. Add unseen targets to a queue until the queue empties. Every underlying component in the reported runs has minimum possible \(n>10^8\). Thus all small divisors used in exclusions are proper. A Fermat pseudoprime can add vertices. Every true previously undiscovered witness reachable under the stated rule must survive. [Implementation](connected.cpp)

For \(N_0\), the two-prime graph has only 27 possible vertices, at depths with counts \(1,16,9,1\). A separate Python implementation reconstructs the graph by testing every one of the 47 images for each cofactor, directly checking \(M\mid Dq+k\). It agrees on all depth and score counts. Requiring just one common prime gives the larger 723,748-vertex exclusion stated above. For the 21,168 combined seeds, two-prime transfers go to depth 22. [Independent check](audit.json) · [Two-prime component of \(N_0\)](single-connected.log) · [Single-prime component of \(N_0\)](single-one.log)

As a comparison, allow any one of the 76 formal dilations even if it carries no actual prime. Start at any of those 21,168 seeds and allow intermediate eligible vertices passing at least four of the fourteen tests. This unrestricted-height closure exhausted 3,204,481 tested integers and stopped after depth 28, retaining the same single fourteen-prime integer. [Dilation walk](walk4.log) · [Code](walk.cpp)

The sixteen original seeds passing at least thirteen tests have distinct invariant cores. Complete one-prime transfer closures from all sixteen total 2,785,781 possible vertices. The fifteen thirteen-test survivors and the one fourteen-test survivor were all original seeds. [Unbounded closure through depth 512](top-connected.log) · [Survivors at twelve tests and above](top-connected-hits.tsv)

I then took a fixed snapshot of 2,213 additional local construction outputs. It contains six previously found fourteen-prime roots. Requiring two shared primes at each step exhausted 114,234 vertices. All six fourteen-prime outputs were already in the snapshot. The new images are additional tests of transfers from the other construction search. [Exact source list](recent-seeds.txt) · [Source counts and hash](recent-source.json) · [Two-prime closure](recent-connected.log)

The combined high-score snapshot contains **163 distinct seeds on 163 distinct invariant cores**, each passing at least thirteen screens. Complete one-prime transfer closures examined **49,722,777 distinct integers** without a height cutoff. The two disjoint runs reached depths 515 and 512 and included a 100-digit integer. Their only fourteen-test survivors were the six initial fourteen-prime configurations. All six have complete shift classifications, with 29 to 39 violations each. [First half of the closure](high0-connected.log) · [Second half](high1-connected.log) · [Six replayed all-shift certificates](recent-whole.json)

## Entire dyadic rays

Let \(c>10^8\) be an odd multiple of 45045. For \(a\ge4\), a prime \(p\ge17\) dividing \(c2^a-k\) for any \(k\in K\cup\{16\}\) rules out the candidate when \(p<(c2^a-120)/245760\). For a fixed \(p\), the forbidden exponent classes have period \(\operatorname{ord}_p(2)\).

Modulo 31 two complete doubling orbits lie in the shifts, \(\{1,2,4,8,16\}\) and \(\{5,10,20,9,18\}\). They supply the only single-prime full-orbit exclusions for the 16 branch. For \(p\ge53\) the greatest representative \(x\le24\) of an orbit inside the shifts would have \(x<2x\le48<p\), contradicting maximality. Enumeration of the primes 17 through 47 gives only 31. Powers below three fail \(8\mid n\), and \(a=3\) also fails unless \(c\equiv7\bmod8\). Testing the corresponding extra shift at \(a=3\) shows that 31 alone, with the 2-adic restrictions, excludes **every exponent** on a set of \(c\) of density \(39/124\) among odd multiples of 45045.

Using just \(p=17,31,41\) raises this proven lower bound to \(29311/86428\), about 33.9%. Their orders are 8, 5, and 20. Intersect the allowable exponent masks modulo 40 for each of the \(21607=17\cdot31\cdot41\) odd-modulus residues of \(c\), then check \(a=3\) in the eight odd classes modulo 16. Exactly 58,622 of the \(8\cdot21607\) classes are covered. For example \(c=37\,229\,566\,496\,836\,949\,235\) has residues \(5,12,4\) at these three primes. The three lists of bad exponents cover all forty residues and \(8c\equiv24\bmod64\). [Exact table and example](ray-theorem.json) · [Integer proof calculation](ray_theorem.py)

This also obstructs whole slices in each multiplicative lattice. If \(31\nmid h\), write \(e=\log_3 h\bmod6\) in \((\mathbb Z/31)^\times/\langle2\rangle\). The element 3 generates the full multiplicative group. The exponents of \(2,3,5,7\) in this quotient are \(0,1,2,4\). For \(n=h2^a3^b5^c7^d\), \(a\ge4\), all sizes in the target range with
\[
 e+b+2c+4d\equiv 0\ \text{or}\ 2\pmod6
\]
are excluded by 31. For every fixed \(h,c,d\) with \(31\nmid h\), one third of the \(b\)-classes are therefore impossible for all \(a\ge4\).

For the 1,001,122 archive-derived odd parts we also took primes \(17\le p\le1999\) with \(2^{27720}\equiv1\bmod p\), intersected the exact masks and checked \(a=3\) separately with definite divisor or Fermat exclusions. This proves that 325,548 entire sampled rays contain no solution for any nonnegative exponent. The other 675,574 retain at least one residue of \(a\ge4\) under these tests. The period 2520 already proves 308,464 full-ray exclusions. [Period 27,720 result](dyadic27720.json) · [Period 2,520 result](dyadic2520.json) · [Calculator](dyadic.py)

## Reproduction

Run from this directory with Python 3.11+ and GMP C++ libraries. The Python certificate generator uses the existing construction factorizer. The local certificate replay for the five named examples uses only integer products, gcd, and modular powers. The whole-shift checker enumerates the exact maximum divisor count of every integer through \(n\), settles the tail from that bound, and certifies every unresolved factorization. It therefore handles genuine all-shift successes if a search finds one. [Certificate driver](certify_route.py) · [Whole-shift verifier](../../construction/whole.py)

~~~sh
# macOS with Homebrew GMP. Omit the two Homebrew path flags on systems with GMP on the default paths.
for program in scanner lattice offsets walk connected unrestricted periodic_middle two_leg_search integer_rays; do
  c++ -O3 -std=c++17 -isystem /opt/homebrew/opt/gmp/include \
    -L/opt/homebrew/opt/gmp/lib "$program.cpp" -lgmpxx -lgmp -o "$program"
done
python3 -B transfer.py
python3 -B transfer.py --shapes > shapes.txt
python3 -B transfer.py --ratios > ratios.txt
python3 -B geometry.py
python3 -B projective.py
python3 -B ray_theorem.py
python3 -B certify_route.py --check certificates.json
python3 -B audit.py
python3 -B ../../construction/whole.py --check doubled-whole.json
python3 -B ../../construction/whole.py --check ../../construction/results/prime_tuple_1.json
~~~

~~~sh
# The pinned roots.csv.gz is included. The script checks its SHA-256 before reading it.
python3 -B roots.py roots.csv.gz | gzip -n > columns.txt.gz
gzip -dc columns.txt.gz | ./scanner columns 3
python3 -B seeds.py catalogue | gzip -n > catalogue-cores.txt.gz
python3 -B seeds.py cores > local-cores.txt
python3 -B seeds.py numbers > local-seeds.txt
python3 -B seeds.py certified > verified-seeds.txt
gzip -dc catalogue-cores.txt.gz | ./lattice 10000000000000000000000 100000000000000000000000000000000 1
./lattice 10000000000000000000000 100000000000000000000000000000000 1 < local-cores.txt
python3 -B smooth.py 1000000000000000000000000 113 31 | ./lattice 10000000000000000000000 1000000000000000000000000 1
python3 -B dyadic.py columns.txt.gz --period 27720
~~~

~~~sh
./offsets 360361 997 shapes.txt < verified-seeds.txt > offset-wide-hits.tsv 2> offset-wide.log
./offsets 8192 997 shapes.txt < local-seeds.txt > offset-local-hits.tsv 2> offset-local.log
gzip -dc columns.txt.gz | ./scanner columns 3 > chain-hits.tsv
python3 -B seeds.py walk > walk-seeds.txt
./walk 10 ratios.txt < walk-seeds.txt
./connected 2 shapes.txt < walk-seeds.txt
printf '%s\n' 77733076741658784646200 | ./connected 1 shapes.txt
~~~

The later graph runs use the included snapshot of the other local construction search. Its upstream directory was still receiving results, so use the stored source lists to reproduce these counts exactly.

~~~sh
./connected 2 shapes.txt < recent-seeds.txt
python3 -B high_seeds.py 0 > high0-seeds.txt
python3 -B high_seeds.py 1 > high1-seeds.txt
./connected 1 shapes.txt < high0-seeds.txt
./connected 1 shapes.txt < high1-seeds.txt
python3 -B replay_seeds.py
~~~

All scan runs are single-worker jobs. The negative sieve decisions are exact. The reported positive examples have separate primality proofs. The graph enclosures and sampled families cover only the populations defined above. The original existence question remains unresolved.
