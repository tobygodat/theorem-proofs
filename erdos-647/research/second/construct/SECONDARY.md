# Constructing early shifts with small divisor counts

Among the first 34 fully checked fourteen-prime integers, 28 failed at $k=15$ and 25 failed at $k=36$. None passed both. Seventeen passed at $k=7$, 14 at $k=11$, and 14 at $k=13$. Two passed all three.

In the planted-factor search a selected prime $p$ divides $n-h$ at each chosen early shift $h$. The search strips its full power and the part of $n-h$ supported at the primes through 37, yielding a denominator $D$. It requires the remaining quotient to be prime and $2\tau(D)\le h+2$. For example, if $7\parallel n-7$ and $p\parallel n-7$, then a prime quotient gives $\tau(n-7)=8$. The eligible large prime quotients are tested together with the original fourteen prime forms. The expectation that the other shifts will also pass is tested on actual integers. [Sieve](mixed.mm) · [Generator](planted_hunt.py) · [Independent comparison](planted-check.log)

A 36-pair control used the same progression in each pair. Both arms avoided the small prime roots of the original and secondary forms. One arm required the secondary cofactors to be prime. Each of the following rows has twelve pairs. The results favor simultaneous targeting at the three shifts, with substantial variation across pairs.

| Selected shifts | Mean failures outside original fourteen, selected | Uniform | Mean failures also excluding selected shifts, selected | Uniform |
|---|---:|---:|---:|---:|
| 7 | 42.00 | 39.33 | 42.00 | 38.42 |
| 7 and 11 | 39.83 | 41.00 | 39.83 | 39.50 |
| 7, 11 and 13 | 38.58 | 43.58 | 38.58 | 41.25 |

[Pair outcomes](planted-control.jsonl) · [Complete certificates](planted-control-certificates.jsonl.gz)

On each of the two residue classes minimizing the number of secondary almost-prime budgets with only one additional compulsory prime, $n\equiv9\pmod{27}$ forces the prime cofactor at 36. A larger family uses these same 3-adic residues and assigns one prime between 257 and 32,749 to the shift 15. With the remaining quotients prime and their divisor budgets satisfied, every output passes both shifts. The lower prime bound also avoids differences between these shifts and the original fourteen. [Minimum-class proof](LOCAL_CLASSES.md) · [Construction](trade1536.py)

## Simultaneously splitting several secondary shifts

For $n=At^2+Bt$, the shift $n-h$ factors over the rationals exactly when $B^2+4Ah$ is a square. Enumerating divisors of $28A$ lists all $B>0$ for which $n-7$ splits. For $1\le A\le300000$, after requiring at least two of $7,11,13,14,15$ to split and all fourteen branch-16 head shifts to remain irreducible, the search found 1,992 distinct ratios $A/B^2$. Exactly three ratios split three of the five shifts. The lowest-$A$ examples $(A,B)$ are $(30,23)$, $(8580,289)$ and $(84630,71)$. The last splits 7, 11 and 13. For the first,
\[
\begin{aligned}
 n-7&=(t+1)(30t-7),\\
 n-11&=(3t-1)(10t+11),\\
 n-14&=(5t-2)(6t+7),\\
 n-19&=(2t-1)(15t+19).
\end{aligned}
\]
A truncated prime-tuple model through 997, with favorable treatment of the small-prime lifts, estimates only 0.022 fourteen-prime occurrences across these ratios up to nominal height $10^{38}$. That model supplies a comparison of search costs. The exact statements here are the finite discriminant enumeration and the displayed factorizations. The larger direct searches use linear progressions. [Discriminant enumeration](nonlinear_shapes.cpp) · [All shapes](nonlinear-shapes.tsv) · [Truncated model](nonlinear_score.py) · [Model output](nonlinear-score.log)
