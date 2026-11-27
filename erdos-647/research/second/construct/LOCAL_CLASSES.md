# CRT classes with exactly fourteen low divisor budgets

Let $M=149602080797769600$, let $r$ be a residue modulo $M$, and put
\[
 S_M(r)=\{k\ge1:4\tau(\gcd(r-k,M))>k+2\}.
\]
For every divisor $d$ of $M$ form the set of positive integers $k\equiv r\pmod d$ with $k\le4\tau(d)-3$. Their union is exactly $S_M(r)$. Indeed, $d\mid \gcd(r-k,M)$ implies $\tau(d)\le\tau(\gcd(r-k,M))$. The choice $d=\gcd(r-k,M)$ gives the reverse inclusion. This gives the universal upper endpoint $4\tau(M)-3=294909$.

The search examined 7,569,408 distinct residue classes in the retained score-ranked grids. At every branch with compulsory set $K$ of size fourteen it counted the classes for which $S_M(r)=K$ and those for which $S_M(r)$ comprises $K$ together with one further shift.

| Branch | Exactly $K$ | Exactly one further shift | Example residue with exactly $K$ |
|---:|---:|---:|---:|
| 16 | 1,227 | 11,401 | 49,867,360,265,923,200 |
| 56 | 84 | 1,381 | 84,151,170,448,745,400 |
| 120 | 156 | 2,245 | 9,350,130,049,860,600 |

The prefix through 1024 identified candidates for these two categories. The complete divisor-union calculation then verified every retained class. An independent integer-by-integer check visited all 294,909 shifts at eighteen sampled classes, covering each category and branch. [Enumerator](noextra.py) · [Full divisor-union checker](check_classes.cpp) · [Independent check](noextra_check.py) · [Verification output](noextra-check.log)

The test uses the divisor of $n-k$ forced by the particular finite modulus $M$. Higher powers of a prime of $M$, and primes outside $M$, can still make an actual integer fail. In a 36-pair control with matched small-prime lifts, the classes with $S_M(r)=K$ averaged 37.00 later failures. An ordinary high-scoring class averaged 39.06. The restricted class did better in 21 pairs, tied in two and did worse in thirteen. [Full control outcomes](noextra-control.jsonl)

## Exhaustive wheel

Across all 1,050 small-prime profiles, the wheel contains exactly 2,411,377,920 tuples. This count imposes the branch condition, divisibility by 360360 and avoidance of the fourteen roots at each prime from 17 through 37. It includes every coarse residue at the small prime powers consistent with those conditions.

| Branch | Total tuples | Exactly fourteen local budgets | Exactly fifteen |
|---:|---:|---:|---:|
| 16 | 1,724,310,000 | 1,488 | 24,046 |
| 56 | 325,155,600 | 84 | 1,776 |
| 120 | 361,912,320 | 156 | 2,792 |

To enumerate the first two categories, take the gcd with the small-prime part of the modulus first. More than one extra shift in the prefix through 4096 rules out both categories. When a single wheel coordinate increases the gcd divisor count past the threshold at a shift, record the shift against that coordinate. All assigned coordinates must have the same extra shift if any occur. This left 45,332 possible tuples. The exact divisor-union test at the full modulus gave the table. Each of the 1,728 classes with exactly fourteen budgets has $17\cdot19\cdot23\mid r$. [Exhaustive enumerator](class_domains.py) · [Counts](class-domains.json)

### A fifteenth prime in all 28,614 one-extra classes

At the additional shift $h$, let $d=\gcd(r-h,M)$ and write $n-h=dTC$, where $dT$ is the full part supported on the primes of $M$. Only a prime whose full power in $M$ divides $d$ can divide $T$. Since $4\tau(d)>h+2$, a passing $C$ has at most three divisors. Thus it is 1, prime, or the square of a prime.

Enumerate $T$ by raising each of those valuations while $\tau(dT)\le h+2$. The unit case requires $h+dT\equiv r\pmod M$. In the square case one also has $3\tau(dT)\le h+2$ and
\[
 C\equiv \frac{r-h}{d}\,T^{-1}\pmod{M/d}.
\]
The right-hand side is a unit. At odd prime powers it is a square precisely when its Legendre symbol is positive. At powers of 2 of exponent 2 and at least 3, it must be 1 modulo 4 and 8, respectively. Checking these residues rules out every square and every unit on every one of the 28,614 rays. Therefore a solution on any of these rays must have a prime cofactor at $h$. [Enumerator](supplementary.py) · [Branch counts](supplementary.log) · [All class decisions](supplementary.jsonl)

These extra primes are distinct from the first fourteen when $n>10^{22}$. Since $2\tau(dT)\le h+2<4\tau(d)$, each prime exponent in $dT$ is at most double its exponent in $d$, whence $dT\le d^2$. The largest $d$ in these classes is 4,889,661, and the largest $h$ is 360. The associated prime exceeds 360 and cannot divide a nonzero difference between $h$ and a compulsory shift.

## A fifteenth prime outside 1,728 exceptional classes

**Finite reduction.** Any solution $n>10^{22}$ either belongs to one of the 1,728 residue classes listed above, or has a fifteenth distinct prime cofactor at some $h\le360$ among the 32 shifts
\[
7,11,13,14,15,16,17,19,21,22,23,25,26,27,28,30,32,35,36,40,42,45,48,54,56,60,70,72,112,120,144,360.
\]
On each certified class the chosen $h$ is outside that branch’s fourteen shifts. Every exceptional class is divisible by $17\cdot19\cdot23=7429$, in addition to $360360$.

The prefix moduli are the product of the six small prime powers, followed by the successive primes $17,19,23,29,31,37$. At each exact prefix $m,r$, the certificate provides a shift $h$ for which $4\tau(d)>h+2$, with $d=\gcd(r-h,m)$. The full $m$-part calculation above excludes a unit above $10^{22}$ and excludes every prime square. For a passing integer, the remaining cofactor $C$ is therefore prime. The bound $dT\le d^2$ gives $C>(10^{22}-h)/d^2$. The checker verifies this lower bound exceeds both 37 and every $|h-k|$ at a compulsory shift. Hence $C$ persists after extending the modulus, and differs from each of the fourteen compulsory primes.

| Branch | Disjoint certified prefixes | Full wheel classes they cover | Exceptional classes |
|---:|---:|---:|---:|
| 16 | 8,004 | 1,724,308,512 | 1,488 |
| 56 | 453 | 325,155,516 | 84 |
| 120 | 841 | 361,912,164 | 156 |

The independent verifier enumerates the admissible valuation upgrades and tests units against explicit square-residue tables. It checks that no certificate has a certified ancestor, then sums the exact numbers of admissible completions. A separate native sieve recalculated every local divisor count at every $1\le k\le294909$ for each of the 1,728 exceptional classes. [Certificate tree](force-tree-certificates.txt.gz) · [Generator](force_tree.py) · [Independent certificate verifier](force_tree_check.py) · [Replay output](force-tree-check.log) · [Independent exceptional-class sieve](direct_zero.cpp) · [Sieve output](direct-zero.log)

In the first 30 distinct actual fourteen-prime integers inspected, five also passed two of their additional local prime-cofactor tests. Thirteen passed one. Every integer in that sample failed at some other extra local shift. [Per-integer results](extra-primes-14.jsonl) · [Inspection tool](inspect14.py)

## Sixteen and seventeen prime cofactors

For every solution above $10^{22}$ the same wheel gives two stronger alternatives. A solution outside 24,618 specified classes must have at least sixteen distinct prime cofactors among the small shifts. A solution outside 184,555 classes must have at least seventeen. The certificates use two disjoint cases. A prefix can already give $2\tau(d)>h+2$ and $n-h>d^2$. Pairing each divisor of $d$ with its complementary divisor of $n-h$ supplies $2\tau(d)$ distinct divisors, excluding the whole prefix. Otherwise the verifier checks two or three distinct additional prime forms by the preceding square-residue method, with each prime exceeding the pairwise shift differences.

| Number of additional prime cofactors certified | Wheel classes excluded outright by these certificates | Classes requiring the indicated number | Remaining classes |
|---:|---:|---:|---:|
| 2 | 44,998,482 | 2,366,354,820 | 24,618 |
| 3 | 220,791,329 | 2,190,402,036 | 184,555 |

The two rows are separate disjoint partitions of the same 2,411,377,920 classes. In the first partition the 24,618 remaining classes comprise precisely the 1,728 zero-extra classes and 22,890 of the one-extra classes. The other 5,724 one-extra classes violate a divisor budget outright. Enumeration of the small-prime power lifts shows that all 22,890 remaining one-extra classes permit the fifteen compulsory local divisor budgets simultaneously. Primality of the fifteen quotients is an additional arithmetic condition. [Generator](force_more.py) · [Integer-arithmetic verifier](force_more_check.py) · [Sixteen-prime replay](force2-check.log) · [Seventeen-prime replay](force3-check.log) · [Power-lift enumeration](admissible_fine.py)

One actual fourteen-prime integer in the 1,728 exceptional classes is $425295274613707751483149920$. Its full certificate has 46 violations, beginning with $\tau(n-7)=32$. [Certificate](runs/exactLocal0/fourteen-425295274613707751483149920.json)

## Extending the zero-extra wheel

All 1,728 base classes were extended at 41, then 43, then 47 while preserving exactly the same fourteen low local divisor budgets. There are 12,640 extensions through 41, 83,931 through 43, and 635,440 through 47. To enumerate extensions by $a$ primes, form the divisor union for $4\cdot2^a\tau(d)>h+2$ at the old modulus. For each $h$ outside the fourteen and each divisor $d\mid\gcd(r-h,M)$, the smallest $j$ with $4\cdot2^j\tau(d)>h+2$ forbids matching $h$ on any $j$ new coordinates simultaneously. This exactly describes all invalid extensions. An independent sieve directly recalculated every shift on 54 accepted and rejected controls, through 2,359,293 shifts on the final wheel. [Enumerator](extra_wheel.cpp) · [Final counts](extra-wheel.log) · [Independent replay](extended-exact-check.log)

## Additional cofactor budgets of at most seven divisors

For a passing shift $h$ write $n-h=DC$, with $D$ supported on the primes through 37 and $C$ coprime to their product. If $8\tau(\gcd(r-h,M))>h+2$, then $\tau(C)\le7$. In particular, at most two distinct primes outside the wheel can divide $n-h$.

Every admissible integer on branch 16 has **at least 24** shifts of this kind, outside the fourteen compulsory ones, with $h\le180$. Branch 56 has at least 23 with $h\le120$. Branch 120 has at least 23 with $h\le90$. The minima over all positive shifts in the exact finite-modulus test are 24, 23 and 23 respectively. Exactly 196, 10 and 10 residue classes attain them. The ten classes in each of the last two branches include one with a single additional forced prime shift, namely $h=36$. Their residues modulo $M$ are 34,283,810,182,822,200 on branch 56 and 109,084,850,581,707,000 on branch 120. Both have residue 9 modulo 27 and residue zero at 25, 49 and all wheel primes from 11 through 37.

For the lower bound the certificate records explicit shifts at disjoint CRT prefixes. Their gcd divisor counts only increase upon restricting to a finer prefix. For the terminal classes the independent checker recalculated all local divisor counts through 589,821. On the branch-16 certificate it retained the smallest 24 qualifying shifts, and on the other two branches the smallest 23. Their largest endpoints are the numbers given above. [Enumerator](almost_tree.py) · [Integer-arithmetic and direct-sieve verifier](almost_tree_check.py) · [Full replay](almost-tree-check.log) · [Disjoint prefix certificates](almost-certificates.tsv.gz)
