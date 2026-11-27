# The family \(360360\cdot2^a3^b\)

Every integer \(n=360360\cdot2^a3^b\) with \(0\le a,b\le10^6\) has a shift \(1\le k\le320\) satisfying \(\tau(n-k)>k+2\). Unique factorization makes these \(1{,}000{,}002{,}000{,}001\) distinct integers. The largest has 778,157 decimal digits. The factor 360360 is forced in any witness above \(10^5\). The bounds on the two exponents and the choice of prime factors 2 and 3 define the search family.

**Divisor certificate.** If \(d\mid n-k\), \(d^2<n-k\), and \(2\tau(d)>k+2\), every \(b\mid d\) gives a divisor \(b\le d\) and a distinct complementary divisor \((n-k)/b>d\). All the certificates for \(n>10^{22}\) use \(d\le10^{10}\) and \(k\le320\), so the square test follows immediately.

First take \(a\ge9,b\ge6\). The exponents of 2 and 3 in \(n-k\) equal those in \(k\). For a period \(T\), any prime power \(p^e\mid360360\gcd(2^T-1,3^T-1)\), \(p\ge5\), has the same value of \(n\bmod p^e\) throughout a pair of exponent classes modulo \(T\). The program uses the primes through 20,000. It tests the two modular powers directly to determine a usable exponent, and includes the known factor of \(p\) in 360360. For each \(k\), multiplying the forced prime powers gives a divisor of \(n-k\). The program caps the accumulated divisor at \(10^{10}\), retaining any exponents that fit. At successive periods \(360,720,5040,55440\), it leaves respectively \(1240,415,686,4362\) exponent pairs modulo that period. At the last stage, every \(n>10^{22}\) with \(a\ge9,b\ge6\) outside those 4,362 classes is thereby excluded, with no upper bound on \(a\) or \(b\).

Inside the specified exponent box, 1,419,543 pairs in the interior survive these steps. Every pair on either edge \(a<9\) or \(b<6\) enters the next test directly. For
\[
 k\in\{1,2,3,4,5,6,8,9,10,12,18,20,24\},
\]
\(k\mid n\) and \(4\tau(k)>k+2\). The same holds at 16 when \(a>0\). If a prime \(17\le p\le200000\) divides \(n-k\), then \(d=kp\) certifies a failure, since \(p\nmid k\). The program computes \(n\bmod p\) by modular exponentiation or by consecutive modular powers. Four pairs remain after this test. Their final certificates are below.

| \(a\) | \(b\) | \(k\) | \(d\mid n-k\) | \(2\tau(d)\) | \(k+2\) |
|---:|---:|---:|---:|---:|---:|
| 243210 | 661078 | 30 | 10830 | 48 | 32 |
| 73313 | 273551 | 13 | 11713 | 16 | 15 |
| 997805 | 526521 | 48 | 290832 | 80 | 50 |
| 687893 | 214551 | 80 | 6064720 | 120 | 82 |

Exactly 986 members of this family lie at or below \(10^{22}\). A separate Python computation factors predecessors until the divisor lower bound exceeds the allowed value. All 986 fail by shift 8. It also checks each of the four displayed divisibility statements and counts the divisors by pairing up to the integer square root. A separate exploratory Python enumeration in the interior gave the same four final exponent pairs, with a larger intermediate divisibility cutoff.

From the workspace root, run

~~~sh
c++ -O3 -std=c++17 -Wall -Wextra -Werror research/second/exponent-box.cpp -o tmp/exponent-box
tmp/exponent-box 1000000
python3 research/second/check-exponent-exceptions.py
~~~

[Complete box checker](exponent-box.cpp) · [Independent small-endpoint and final-certificate checks](check-exponent-exceptions.py)
