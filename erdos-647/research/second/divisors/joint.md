# The smallest representatives of the complete truncated divisor system

For \(n\ge25\) define \(\rho(n)\) as the first integer \(D\) for which \(2H_D(n-k)>k+2\) for some \(k\ge1\), where \(H_D(m)=\#\{1\le d\le D:d\mid m\}\), including \(H_D(0)=D\). The exact largest passing cutoff is \(\rho(n)-1\). All values in the tables use the strong count without a square correction. A positive representative through the square root would settle the original question. The published search excludes genuine witnesses through \(10^{22}\). [Erdős and Selfridge's question](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2) · [Published finite exclusion](https://github.com/veljjanoski/erdos647) · [Complete-period and square-interval criterion](../full-divisor-period.md)

## Unrestricted records

| Range of endpoints | Largest passing \(D\) | Least endpoint attaining it | First rejecting shift |
|---|---:|---:|---:|
| \(25\le n\le10^8\) | 114 | 42,882,840 | 30 |
| \(25\le n\le10^{12}\) | 775 | 754,384,831,200 | 24 |
| \(25\le n\le10^{15}\) | 4,132 | 979,460,207,926,200 | 18 |
| \(25\le n\le10^{17}\) | 12,741 | 16,310,883,453,424,560 | 88 |
| \(25\le n\le10^{18}\) | 13,288 | 533,686,494,359,818,800 | 19 |

There are 41 strict records through \(10^{18}\). Among all strong survivors in that interval the largest \(D^2/n\) is \(3/5\), at \(n=60,D=6\). Every endpoint with a cutoff no higher than an earlier one also has a smaller ratio. Thus checking the normalized ratio on the complete ordered record list suffices. [Dense scan](joint-dense.log) · [First progression](joint-prog-1.log) · [Second progression](joint-prog-2.log) · [Third progression](joint-prog-3.log) · [Fourth progression](joint-prog-4.log) · [Independent verification](joint-verify.log)

At a fixed cutoff \(D\), \(H_D\le D\) removes every \(k>2D-3\). At a fixed \(k\), rejection occurs at the \((\lfloor k/2\rfloor+2)\)-th divisor of \(\lvert n-k\rvert\). For the dense scan, compute \(H_D(m)\) by sieving a block with its left overlap of \(2D-3\). The endpoint \(n\) passes exactly when \(\max_{m<n}(m+2H_D(m)-2)\le n\) over that overlap. Each improvement is checked at successively enlarged cutoffs. [Dense implementation](joint_dense.cpp)

A full certificate gives an alternative exact formula. Let \(s=\lfloor\sqrt n\rfloor\), \(T=\max_{m\le n}\tau(m)\), and assume \(2T<s\). If \(n\) has at least one genuine failure, its first strong cutoff is **exactly the smallest** of the indicated divisor orders among its genuine failures alone. Each such order is at most \(s\) by pairing. For \(D\le s-1\) every truncated failure is genuine. Indeed \(n-k>(s-1)^2\) at \(k\le2T\), whereas \(2H_D(n-k)\le2T\) at \(2T<k<n\) and \(2D<n+2\) at \(k\ge n\). Thus a false truncated rejection cannot precede the minimum. If that minimum equals \(s\), the single additional possible tied row is \(k=n-s^2>0\), when the square's true count equals \(k+2\). At other \(m\) in \((s^2-s,(s+1)^2)\), \(H_s(m)\) counts exactly the small divisors without an unpaired square. This formula lets the cutoff checker switch to a full certificate when an endpoint survives a deep direct scan. [Both cutoff calculations](joint_cutoff.py)

The progression reduction has an independently checkable finite proof. If \(L\mid n\), then the divisors of \(\gcd(Lp,Lr-k)\) divide \(n-k\) throughout \(n/L\equiv r\bmod p\). Enumerating those divisors for nonzero \(r\) proves the following implications. The displayed cutoff is the largest needed for that single implication. The maximum of preceding stages must also hold.

| \(L\) | Forced next modulus | Cutoff |
|---:|---:|---:|
| 1 | 2 | 2 |
| 2 | 4 | 4 |
| 4 | 8 | 8 |
| 8 | 24 | 3 |
| 24 | 72 | 9 |
| 72 | 360 | 5 |
| 360 | 2,520 | 14 |
| 2,520 | 27,720 | 99 |
| 27,720 | 360,360 | 260 |

In the final implication the unique nonzero residue requiring 260 is \(n\equiv138600\bmod360360\). Its least positive representative passing through 259 is \(10506434400\), whose failure at 260 is at shift 20. In particular the constant 260 forcing \(360360\mid n\) is sharp. [Finite enumeration](joint_verify.py) · [Representative search](joint-nonzero.log)

For \(n=A+Lt\) and \(p\nmid L\), let \(g=\gcd(L,A-k)\). In the class \(Lt+A\equiv k\bmod p\), the disjoint divisors \(e,pe\) with \(e\mid g\) give
\[
                   H_D(n-k)\ \ge\ H_D(g)+H_{\lfloor D/p\rfloor}(g).
\]
The scan deletes such classes whenever the lower bound suffices. For \(p\mid L\) it also enumerates the divisors of \(Lp^a\) in each fixed class of \(t\bmod p^a\). A wheel combines these necessary conditions. At every retained point, the code counts **all** divisors through the incumbent record at first 80 and then every relevant shift. A separate implementation factors the small-prime part of each \(n-k\), constructs its divisors and verifies both sides of each reported cutoff. [Progression sieve](joint_progression.cpp) · [Separate factorization check](joint_verify.py)

## Known prime tuples and local controls

The tables are snapshots of a concurrently growing search. Each individual row records its endpoint, exact first rejection and every tied shift. The controls include matched arms, the earlier 94 fully classified endpoints, archived prime-test masks and all certified fourteen-prime examples present when the snapshot was taken. A raw mask counts tests passed in its source run. The separate group of fourteen-prime certificates uses the actual mandatory shifts. [All per-endpoint cutoffs](joint-controls.jsonl) · [Group sizes, medians, extrema, explicit divisors at the fourteen-prime examples](joint-controls.log) · [Data collection and direct check](joint_cutoff.py)

In the initial six fourteen-prime examples the cutoffs were \(136,155,329,485,566,1110\). At \(n=77\,733\,076\,741\,658\,784\,646\,200\), the 17 divisors
\[
 1,2,3,5,6,10,15,30,37,74,111,185,222,370,555,733,1110
\]
of \(n-30\) certify the first rejection at \(D=1110\). In the larger snapshot the maximum is 1585, attained at \(n=211\,190\,846\,135\,912\,079\,877\,440,\ k=15\). Across the fully classified fourteen-prime examples, some individual violations survive much deeper into the square interval. [First and last rejection at each endpoint](joint-shell.jsonl) · [An exact example at \(0.91637\sqrt n\)](near-square.md)

In the 34-certificate snapshot, the endpoint attaining 1585 has 41 true violations. The endpoint with the fewest true violations has 29 and reaches its first truncated rejection at 566. The Spearman rank correlation between first rejection and number of true violations in these samples is \(+0.213\), using average ranks for ties.

**The first possible rejection after the thirteen mandatory rows is 29.** Suppose \(360360\mid n\), \(n>1000\), and the thirteen compulsory rows pass with prime cofactors all larger than 29. Then \(\rho(n)\ge29\); equality holds precisely in one of the two disjoint cases
\[
 n\equiv7\pmod{12673}\quad(k=7),\qquad
 n\equiv15\pmod{5386025}\quad(k=15).
\]
Indeed every \(d\le29\) divides \(360360\) except \(16,17,19,23,25,27,29\). A divisor of \(360360\) can contribute at \(k\) only when it divides \(k\). The three exceptional prime powers \(16,25,27\) require \(8,5,9\mid k\), respectively. At any of the four exceptional primes, a residue equalling a compulsory shift is forbidden by its large prime quotient. Enumerating these upper bounds at \(k\le2D-3\) leaves no possible failure for \(D=28\). At 29 it leaves exactly the divisor sets \(\{1,7,19,23,29\}\) and \(\{1,3,5,15,17,19,23,25,29\}\) at shifts 7 and 15. Each full set is necessary and sufficient, giving the stated congruences. At the thirteen compulsory shifts themselves, \(D<\sqrt{n-k}\) and the true inequality suffices. [Elementary upper-bound enumeration](joint_frontier.py) · [Output](joint-frontier.log)

Under Dickson's conjecture each congruence occurs at arbitrarily large genuine fourteen-prime tuples. Use the branch \(16\mid n\), with deep zero residues at primes through 13 so each compulsory cofactor is \((n-h)/h\). For the shift-15 case replace the 5-adic condition by \(n\equiv15\bmod25\); the compulsory shifts 5, 10 and 20 each still have valuation exactly one. Impose the indicated nonzero residues at the primes in the desired congruence, and zero at any remaining prime through 29. Every compulsory form is a unit there. Every other prime exceeds the number of forms, so the linear family is admissible.

Among archived masks of size 13, \(852714029675138251420800\) reaches \(D=12972\) and has 48 true violations. At mask size 12, \(1739264895799312350268800\) reaches \(D=49032\) and has 49. [First full certificate](joint-thirteen-whole.json) · [Second full certificate](joint-twelve-whole.json)

## Targeting the simultaneous count

Smooth progressions of the form \(n=t\operatorname{lcm}(1,\ldots,Y)\) protect many overlapping divisor conditions at the start of the interval. The pilot tried ten million consecutive \(t\) for each \(Y\in\{13,17,19,23,29,31,37,41\}\) above \(10^{22}\). One billion further indices on the \(Y=41\) progression gave
\[
 n=34384699439602831663344000,\qquad \rho(n)=73514,\qquad k=84 .
\]
The whole-integer classifier certifies 47 true violations, starting at \(k=1\), where \(\tau(n-1)=8\). The floor of the square root is over \(5.8\cdot10^{12}\). [Pilot](joint-primorial-pilot.log) · [Billion-index run](joint-primorial-41.log) · [Complete certificate](joint-best-whole.json)

The first hundred million positive indices at each of \(Y=43,47,53,59\) gave an improved absolute cutoff. At \(n=213904465694255233701149764017600\) all shifts pass through \(D=155725\). The first failure is at \(k=8\), where the six smaller divisors \(1,2,4,8,77863,155726\) of \(n-8\) and their complements certify at least 12 divisors against a budget of 10. Here \(\lfloor\sqrt n\rfloor=14625473178473756\). [Four high-modulus grids](joint-large-moduli.log) · [Independent cutoff verification](joint_verify.py)

Nine further grids used \(Y=31,37,41\), each with one hundred million consecutive positive indices. The signed grids prescribe residues \(c_2\in\{0,-8\},c_5\in\{0,-30\}\) on the largest powers of 2 and 5 in the modulus and zero at the other primes. At \(Y=37\) the signed pair \((-8,-30)\) raises the best first rejection from 30620 to 40113. At \(Y=41\) the zero template reaches 71901 while this signed pair reaches 40113. The grids overlap. [Grid definition](joint_grid.py) · [All records](joint-grid.log)

Searching at height at most \(10^{22}\) gives a much smaller representative at a similar cutoff. For \(n=535949127823276767600\) every positive shift passes through \(D=70764\). At \(D=70765\) the shift \(k=5\) has exactly four small divisors, \(1,5,14153,70765\), proving at least eight divisors against a budget of seven. Here \(\lfloor\sqrt n\rfloor=23150575107\). The zero progression \(Y=23\) was exhausted through \(10^{22}\), including 1,867,682,578,410 positive indices. Its maximum passing cutoff is 72919, attained at \(8585138625222629630160\) with first failing shift 160. [Height-limited grids](joint_height.py) · [Ordered records](joint-height.log)

The one-billion-index grid \(L=219060189739591200,\ A=76671066408856920,\ 50000\le t<1000050000\) has exactly 61720 endpoints satisfying every joint constraint through \(D=1585\). Of these, 10355 fail a necessary valuation profile. Among the remaining 51365, at most nine of the fourteen compulsory cofactors pass the strong probable-prime tests at any one endpoint. A failed test proves compositeness, so every endpoint in this grid is excluded. [Complete histogram](joint-hybrid.log) · [Prime-cofactor checks](joint_hybrid.py)

## Searching above a prime square

To try the last-divisor analysis in a family where the square itself is harmless, set \(M=21621600\), \(P=Mt+1\), and \(n=P^2+b\). Fix \(b\equiv-1\bmod M\), making the fourteen mandatory forms exactly \((n-k)/k\) for \(k=1,2,3,4,5,6,8,9,10,12,16,18,20,24\). At \(p=17,19,23,29,31,37,41,43\), choose \(b\bmod p\) to minimize the number of forbidden residues for \(P\), including zero and all roots of \(P^2+b-k\). At each tie use the smallest nonnegative CRT lift of the previous choice. The resulting offset is \(b=3140061475459708799\); the eight forbidden counts are \(9,7,9,7,11,9,7,9\). Every mandatory quadratic is irreducible since \(b>24\), and no prime obstructs the fifteen forms consisting of \(P\) and the fourteen cofactors. [Offset calculation and direct comparisons](joint_square.py) · [Replayed comparisons](joint-square-check.log)

The following two exhaustive runs exclude every endpoint in their ranges **with \(P\) prime**. The modular filters require \(P\) and the fourteen forms to avoid all primes up to the indicated bound. Each retained endpoint must then satisfy the complete joint count through \(D\). All final survivors have a compulsory cofactor proved composite by a failing strong probable-prime test. Two direct enumerations, including a run with primes beyond the divisor cutoff, reproduced every emitted endpoint.

| Index range \(t\) | Divisor cutoff \(D\) | Prime bound | Remaining endpoints | Maximum compulsory cofactors passing primality |
|---|---:|---:|---:|---:|
| \([5000,1000005000)\) | 1,585 | 997 | 42 | 6 |
| \([1000005000,101000005000)\) | 500 | 4,001 | 2,866 | 8 |

These cover 101 billion consecutive indices for this offset. Every \(n\) in the searches is above \(10^{22}\). The offset was chosen for its congruence performance at the first eight unprescribed primes. The existential positive prime-square theorem concerns a different class of offsets. [First search](joint-square.log) · [Second search](joint-square-2.log) · [Fixed prime-square families](last-divisor.md)

## Reproduction

Compile the two C++ sources with a C++17 compiler and optimization, naming the binaries .joint_dense and .joint_progression in this directory. The four unrestricted invocations use the following arguments in order.

| Program | Arguments |
|---|---|
| .joint_dense | 25 100000000 1 |
| .joint_progression | 27720 3608 36075000 115 |
| .joint_progression | 360360 2775278 2772227498 776 |
| .joint_progression | 360360 2775002776 274725274725 4133 |
| .joint_progression | 360360 277500277501 2497502497502 12742 4093 0 fast |

The final progression line of each log gives its interval and incumbent. The fast mode forms two coprime wheels \(W,V\). For every allowed \(r\bmod W\), writing the offset as \(r+Wj\) turns the second wheel into a translate of one sorted residue list modulo \(V\). A binary search jumps straight to the admissible \(j\)'s in the finite interval. The implementation sorts improvements by endpoint before updating the record. Both enumeration orders gave the same ordered records and exact modular-filter survivor counts in four independent comparisons. [Wheel comparison](joint_wheel_check.py) · [Cross-check log](joint-wheel-check.log)

For the targeted grid recorded in joint-hybrid.log run .joint_progression with arguments 219060189739591200 50000 1000000000 1585 997 76671066408856920 emit, then pass its output file to joint_hybrid.py. The square runs use step 21621600, the table's start, length, divisor cutoff and prime bound, followed by the stated offset and square. Run joint_verify.py to independently check the stored control cutoffs, records, and forcing constants. Run joint_shell.py --full to verify the fourteen compulsory primes and replay every endpoint's full certificate when regenerating the near-square table. Run whole.py --check on the three standalone certificates. Every run used one CPU thread and zero GPUs.

Under Hypothesis H the fourteen actual primes can coexist with a single strict failure at the explicit shift 29 in any fixed window, requiring a cutoff within constant distance of \(\sqrt n\). Another fixed shift can require exactly the last integer divisor in every arbitrarily long fixed window. The experiments have produced neither an endpoint passing the complete square-root test nor a pointwise upper bound for \(\rho(n)\) that excludes all sufficiently large endpoints. [Explicit shift 29](near-square.md) · [Last-divisor construction and a positive prime-square family](last-divisor.md)
