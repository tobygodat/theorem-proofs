# Multi-Core Witness Hunt, 50× Frontier Extension & Quantitative Scale Calibration for Erdős–Selfridge #647

This report documents three coordinated computational and analytical deliverables executed on up to **12 CPU threads** (Apple Silicon arm64, Clang `-O3`, `std::thread`, GMP) inside [`research/neon-round/witness-hunt/`](.) without modifying any prior files in `research/frontier/` or `research/second/`.

## Executive Summary

- **No $N = 0$ witness $n > 24$ was found** across $9.8 \times 10^{19}$ new contiguous integers, $1.22 \times 10^9$ bulk-first strict-CRT candidates in $[10^{22}, 10^{23}]$, $9.54 \times 10^{12}$ quiet-bulk `M37` multipliers in 14-prime-first campaigns, and $3{,}800+$ structured algebraic candidates.
- **Task A (Calibrated Scale Model — [`scale_calibration.py`](scale_calibration.py)):** Using exact finite-$y$ segmented-sieve shift tables ([`exact_fy_table.cpp`](exact_fy_table.cpp), $y = 13 \dots 5003$) and 240-sample empirical measurements across $10^{22}$–$10^{28}$ ([`empirical_cal.cpp`](empirical_cal.cpp)) anchored to prior $10^7$ and $10^{13}$ data, the hyperbola-calibrated Selberg–Delange model matches actual arithmetic bulk means within $0.1$–$1.2$ violations out of $40$–$56$ across every tested modulus. Under a variationally optimal modulus $M_y^{\mathrm{var}}$ ($\log M \approx y$), the heuristic crossover $E_{\mathrm{wit}}(X) = 1$ lands at **$X_{\mathrm{cross}} \approx 10^{1.43 \times 10^5}$** (independent shifts) and **$X_{\mathrm{cross}} \approx 10^{1.22 \times 10^6}$** (with measured mid-prime anti-correlation); under the theorem LCM modulus $M_y^{\mathrm{lcm}}$ ($\log M \approx 4y$), it lands at **$10^{6.46 \times 10^6}$** (independent) and **$10^{3.26 \times 10^7}$** (coupled). At $X = 10^{22}$, predicted $E_{\mathrm{wit}} \approx 10^{-20}$ to $10^{-24}$.
- **Task B (50× Contiguous Exclusion to $10^{22} + 10^{20}$ — [`scan_mt.cpp`](scan_mt.cpp)):** An exact 12-threaded divisor-pair scanner (64-bit repeating word masks + exact integer valuation lower bounds, verified bit-for-bit identical against `research/frontier/scan.cpp` at **82× speedup**) closed the interrupted $10^{22} + 2\cdot 10^{18} < n \le 10^{22} + 10^{19}$ gap in **27.79 s** and extended the proven contiguous witness-free frontier **50×** past the prior $10^{22} + 2\cdot 10^{18}$ mark to **$10^{22} + 10^{20} = 1.01 \times 10^{22}$** ($9.8 \times 10^{19}$ new integers, $271{,}950{,}271{,}950{,}272$ multiples of $360360$, $911{,}800{,}634$ post-sieve survivors refuted by shift $k \le 96$, **0 unresolved**, 400 s total).
- **Task C (12-Core Architectural Merger — Every Bulk & Excess Pareto Record Smashed):** All 11 new records below are independently certified over the **full range $1 \le k < n$** via `python3 research/construction/whole.py --check`:
  1. **New global minimum total violations $N = 20$** (beating $N = 21$; **three** independent certified witnesses in $[10^{22}, 10^{23}]$):
     - **`20,845,019,967,218,834,587,200`** (Branch 16, $n \equiv 18 \pmod{27}$): **$N = 20$, $N_{\mathrm{bulk}} = 9$**, $K_{14} = 3/14$, $E = 168$, $\max k = 252$ ([`certs/cert_N20_bulk9_br16.json`](certs/cert_N20_bulk9_br16.json)),
     - **`50,346,445,346,127,974,043,000`** (Branch 120 minimal 23-almost-prime ray `109084850581707000`, $n \equiv 9 \pmod{27}, h = 36$): **$N = 20$, $N_{\mathrm{bulk}} = 11$, $K_{14} = 5/14$**, $E = 760$, $\max k = 520$ ([`certs/cert_N20_br120_am23.json`](certs/cert_N20_br120_am23.json)),
     - **`20,358,028,264,520,657,430,720`** (Branch 16): **$N = 20$, $N_{\mathrm{bulk}} = 10$, $K_{14} = 4/14$**, $E = 300$, $\max k = 918$ ([`certs/cert_N20_bulk10_br16.json`](certs/cert_N20_bulk10_br16.json)).
  2. **New global minimum bulk violations $N_{\mathrm{bulk}} = 9$** (beating $N_{\mathrm{bulk}} = 11$ by 2 full violations!) at `20,845,019,967,218,834,587,200`, plus certified $N_{\mathrm{bulk}} = 10$ hits (`20358028264520657430720`, `11067894917073669074400`).
  3. **New global minimum maximum excess $E = 58$** (breaking the previously unbeaten $E = 64$ wall on **two** independent witnesses, plus $E = 61$):
     - **`48,034,371,168,004,336,315,200`** ($E = 58, N = 34$, [`certs/cert_E58_N34_br16.json`](certs/cert_E58_N34_br16.json)),
     - **`33,274,565,183,704,691,246,400`** ($E = 58, N = 42$, [`certs/cert_E58_N42_br16.json`](certs/cert_E58_N42_br16.json)),
     - **`32,003,849,752,991,933,937,120`** ($E = 61, N = 32$, [`certs/cert_E61_N32_br16.json`](certs/cert_E61_N32_br16.json)).
  4. **New $K_{14} = 11/14$ record $N = 33$** (`33,604,849,500,847,535,710,800`, beating $N = 34$, [`certs/cert_N33_K14_11_br16.json`](certs/cert_N33_K14_11_br16.json)) and **new $K_{14} = 13/14$ bridge $N = 30$** (`28,291,143,374,993,598,699,600`, failing only $k = 1$ among $K_{14}$, [`certs/cert_K14_13_N30.json`](certs/cert_K14_13_N30.json)), plus a brand-new certified all-14-prime integer `53,142,396,331,616,882,690,400` ($N = 41$, [`certs/cert_14prime_N41_new.json`](certs/cert_14prime_N41_new.json)).
  5. **Key structural discovery:** Five of seven new bulk/excess records lie on **$n \equiv 18 \pmod{27}$** (Branch 16) or **$n \equiv 9 \pmod{27}$** (Branch 120) — zero-extra / minimal-23-almost-prime classes untouched by prior $n \equiv 0 \pmod{27}$ bulk searches.

---

## Task A — Quantitative Scale Calibration (`scale_calibration.py`)

### 1. Exact Finite-$y$ Convergence Law and Empirical Audit ($10^7$–$10^{28}$)

Using [`exact_fy_table.cpp`](exact_fy_table.cpp) ([`exact_fy_table.json`](exact_fy_table.json)), we directly sieved exact $y$-smooth divisor counts $\tau_y(k)$ through $K_{\mathrm{eval}} \le 10^8$ across 18 prime cutoffs $y \in [13, 5003]$. Defining the Mertens-normalized saddle ratio $\kappa_{\mathrm{emp}}(y) := v_y \cdot f_y(T^*) / T^*$ (where $v_y = \prod_{p \le y}(1 - 1/p)$ and $T^* = \mathrm{round}(y^{2\log 2})$) guarantees exact cancellation $v_y \cdot (1/v_y) = 1$ for any fixed $y$ as $L \to \infty$, while approaching $\kappa = e^{-\gamma} c_0 = 0.741002\ldots$ as $y \to \infty$:

$$\kappa_{\mathrm{emp}}(y) \approx 0.741002 + \frac{0.7879 \log\log y - 0.0649}{\log y} \qquad (y \in [101, 5003],\; \max |\text{err}| = 0.0015).$$

| $y$ | $T^* = \mathrm{round}(y^{2\log 2})$ | Exact $f_y(T^*)$ | $c_0^{\mathrm{emp}}(y) = \frac{f_y(T^*)}{T^*\log y}$ | $\kappa_{\mathrm{emp}}(y) = \frac{v_y f_y(T^*)}{T^*}$ | Fit |
|---:|---:|---:|---:|---:|---:|
| 13 | 35 | 169 | 1.8825 | 0.9262 | — |
| 37 | 149 | 996 | 1.8512 | 1.0216 | — |
| 101 | 601 | 4,977 | 1.7944 | 0.9865 | 0.9880 |
| 251 | 2,122 | 20,573 | 1.7546 | 0.9729 | 0.9730 |
| 503 | 5,561 | 59,876 | 1.7309 | 0.9629 | 0.9621 |
| 1009 | 14,597 | 172,010 | 1.7037 | 0.9531 | 0.9519 |
| 2003 | 37,766 | 483,432 | 1.6838 | 0.9426 | 0.9427 |
| 5003 | 134,345 | 1,900,079 | 1.6604 | 0.9307 | 0.9315 |

Combining `count_ell(y)` with the Dirichlet-hyperbola-calibrated Selberg–Delange generating function $\sum_{\ell \ge 1} p_\ell z^\ell = \frac{(v_y L_{\mathrm{eff}})^{z-1}}{\Gamma(z)} H_y(z)$ and Hardy–Littlewood 14-tuple density reproduces our 240-sample exact empirical benchmarks ([`logs/empirical_cal.txt`](logs/empirical_cal.txt)) across $10^{22}$–$10^{28}$ with **zero fitted parameters**:

| Dataset (240 samples, $K = 2500$) | $L$ | $y$ | Emp $\overline{N}_{\mathrm{bulk}}$ | Model $\overline{N}_{\mathrm{bulk}}$ | Err | Emp $\overline{N}$ | Model $\overline{N}$ | Emp $\overline{K}_{14}$ | Model $\overline{K}_{14}$ | $\mathrm{Var}_{\mathrm{act}} / \mathrm{Var}_{\mathrm{ind}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e22_M13` | 51.06 | 13 | 35.96 | 34.73 | $-1.23$ | 48.41 | 47.24 | 1.55 | 1.49 | 0.710 |
| `1e22_M23` | 51.06 | 23 | 33.20 | 32.34 | $-0.86$ | 45.27 | 44.60 | 1.92 | 1.74 | 0.684 |
| `1e22_M31` | 51.06 | 31 | 30.43 | 30.19 | $-0.25$ | 42.57 | 42.32 | 1.87 | 1.87 | 0.760 |
| `1e22_M37` | 51.06 | 37 | 29.80 | 29.10 | $-0.69$ | 41.86 | 41.19 | 1.94 | 1.92 | 0.760 |
| `1e22_M43` | 51.06 | 43 | 27.48 | 27.58 | $+0.11$ | 39.32 | 39.57 | 2.15 | 2.01 | 0.971 |
| `1e23_M37` | 53.37 | 37 | 32.00 | 31.36 | $-0.63$ | 44.20 | 43.53 | 1.80 | 1.83 | 0.937 |
| `1e23_M43` | 53.37 | 43 | 30.56 | 29.42 | $-1.14$ | 42.58 | 41.49 | 1.98 | 1.92 | 0.847 |
| `1e25_M37` | 57.97 | 37 | 36.41 | 35.74 | $-0.67$ | 48.81 | 48.06 | 1.60 | 1.68 | 0.878 |
| `1e25_M47` | 57.97 | 47 | 33.48 | 32.88 | $-0.60$ | 45.75 | 45.08 | 1.74 | 1.80 | 0.799 |
| `1e28_M37` | 64.88 | 37 | 43.10 | 41.99 | $-1.11$ | 55.57 | 54.49 | 1.53 | 1.50 | 0.860 |
| `1e28_M47` | 64.88 | 47 | 40.22 | 39.17 | $-1.04$ | 52.70 | 51.57 | 1.52 | 1.60 | 0.918 |
| `1e28_M53` | 64.88 | 53 | 38.35 | 38.29 | $-0.06$ | 50.80 | 50.66 | 1.55 | 1.64 | 0.885 |

Together with the lower-scale anchors from `research/second/size/` ($\mathrm{Var}_{\mathrm{act}}/\mathrm{Var}_{\mathrm{ind}} = 0.763$ at $4\cdot 10^7$ and $0.707$–$0.802$ at $10^{13}$), the measured variance ratio rises gradually from $\sim 0.71$–$0.76$ at $10^{13}$–$10^{22}$ to $\sim 0.80$–$0.92$ at $10^{25}$–$10^{28}$, matching the slow $L^{2\sqrt{2}-2}/L = L^{-0.1716}$ decay of the mid-prime mutual-exclusion covariance.

### 2. Predicted Expected Witnesses $E_{\mathrm{wit}}(X)$ and Heuristic Crossover Scale

**Explicit heuristic assumptions:**
- **(H1)** Bulk rough cofactors follow the hyperbola-calibrated Selberg–Delange distribution; for $L > 250$, $\mu_{\mathrm{bulk}}(X, y) = L_{\mathrm{eff}} \cdot \kappa_{\mathrm{eff}}(y, w_{\mathrm{eff}})$ uses the exact Dickman integral $e^{-\gamma}\int_0^{w_{\mathrm{eff}}} \rho(u)\,du$ plus the fitted finite-$y$ subleading term $(0.7879\log\log y - 0.0649)/\log y$.
- **(H2)** The 14 compulsory shifts obey Hardy–Littlewood prime 14-tuple density $\mathfrak{S}_{>y}(K_{14}) / \prod_{k \in K_{14}} v_y \log(X/k)$.
- **(H3)** $\mathcal{M}_{\mathrm{size}}$ (`ind`) treats bulk shifts as independent; $\mathcal{M}_{\mathrm{coupled}}$ (`cpl`) adds the mid-prime concavity lower-tail suppression $\Delta_{\mathrm{anti}} \approx \frac{1}{2}\sum_{k > y} q_k^2 \log(\log K / \log y) = \Theta(L^{0.8284}\log L)$ from `research/second/size/README.md` §2.
- **(H4)** Compares the **variationally optimal modulus** $M_y^{\mathrm{var}}$ ($e_p = \max(1, \lfloor \log_p(0.5 L / \log L) \rfloor)$, $\log M \approx y + O(\sqrt{L \log L})$) against the **theorem LCM modulus** $M_y^{\mathrm{lcm}}$ ($e_p = 1 + \lfloor \log_p(L^{3.1}) \rfloor$, $\log M \approx 4y$). None of these heuristic estimates constitutes a proof of existence or nonexistence.

Full output in [`logs/scale_calibration.txt`](logs/scale_calibration.txt) and [`logs/scale_calibration.json`](logs/scale_calibration.json):

| $\log_{10} X$ | $L = \log X$ | $y^*_{\mathrm{var}}$ | $\frac{\log M_{\mathrm{var}}}{L}$ | $\frac{\mu_{\mathrm{bulk}}}{L}$ | $\frac{-\log P_{14}}{L}$ | $\frac{\Delta_{\mathrm{anti}}}{L}$ | $\log_{10} E_{\mathrm{wit}}(M_{\mathrm{var}}, \text{ind})$ | $\log_{10} E_{\mathrm{wit}}(M_{\mathrm{var}}, \text{cpl})$ | $\log_{10} E_{\mathrm{wit}}(M_{\mathrm{lcm}}, \text{cpl})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $22$ | $50.7$ | 23 | 0.5478 | 0.6317 | 0.5930 | 0.1489 | $-20.05$ | $-24.01$ | $-50.68$ |
| $28$ | $64.5$ | 23 | 0.4304 | 0.6999 | 0.5201 | 0.1750 | $-23.32$ | $-28.76$ | $-57.92$ |
| $100$ | $230.3$ | 63 | 0.2677 | 0.8329 | 0.2082 | 0.2056 | $-48.45$ | $-69.01$ | $-119.33$ |
| $1{,}000$ | $2{,}302.6$ | 446 | 0.1886 | 0.8505 | 0.0325 | 0.1329 | $-182.42$ | $-320.82$ | $-620.41$ |
| $15{,}000$ | $34{,}538.8$ | 3,305 | 0.0942 | 0.8850 | 0.0032 | 0.0851 | $-841.43$ | $-2{,}118.54$ | $-4{,}524.42$ |
| $100{,}000$ | $230{,}258.5$ | 18,649 | 0.0808 | 0.8739 | 0.0006 | 0.0595 | $-758.02$ | $-6{,}738.91$ | $-18{,}280.04$ |
| $300{,}000$ | $690{,}775.5$ | 51,375 | 0.0742 | 0.8682 | 0.0002 | 0.0485 | **$+4{,}408.39$** | $-10{,}287.23$ | $-39{,}384.81$ |
| $1{,}000{,}000$ | $2.30\times 10^6$ | 143,303 | 0.0624 | 0.8678 | 0.0001 | 0.0392 | $+34{,}710.62$ | $-4{,}515.52$ | $-86{,}595.70$ |
| $3{,}000{,}000$ | $6.91\times 10^6$ | 397,391 | 0.0576 | 0.8627 | 0.0000 | 0.0321 | $+152{,}698.39$ | **$+56{,}106.73$** | $-161{,}088.89$ |
| $30{,}000{,}000$ | $6.91\times 10^7$ | 3,055,923 | 0.0443 | 0.8582 | 0.0000 | 0.0213 | $+2.34\times 10^6$ | $+1.70\times 10^6$ | $-45{,}622.05$ |
| $100{,}000{,}000$ | $2.30\times 10^8$ | 9,491,234 | 0.0412 | 0.8535 | 0.0000 | 0.0172 | $+8.96\times 10^6$ | $+7.24\times 10^6$ | **$+1.93\times 10^6$** |

**Exact heuristic crossover scales ($E_{\mathrm{wit}}(X) = 1$):**
- Variational $M_y^{\mathrm{var}}$ + Independent $\mathcal{M}_{\mathrm{size}}$: **$X_{\mathrm{cross}} \approx 10^{143{,}451}$** ($y^* \approx 23{,}375$),
- Variational $M_y^{\mathrm{var}}$ + Coupled $\mathcal{M}_{\mathrm{coupled}}$: **$X_{\mathrm{cross}} \approx 10^{1{,}223{,}530}$** ($y^* \approx 179{,}759$),
- Theorem LCM $M_y^{\mathrm{lcm}}$ + Independent $\mathcal{M}_{\mathrm{size}}$: **$X_{\mathrm{cross}} \approx 10^{6{,}462{,}705}$** ($y^* \approx 91{,}071$),
- Theorem LCM $M_y^{\mathrm{lcm}}$ + Coupled $\mathcal{M}_{\mathrm{coupled}}$: **$X_{\mathrm{cross}} \approx 10^{32{,}590{,}804}$** ($y^* \approx 498{,}487$).

This quantitatively explains both why the retracted $10^{15{,}000}$ estimate failed ($\log_{10} E_{\mathrm{wit}} \in [-4524, -841]$ there) and why the theorem LCM modulus lands squarely inside the $10^{10^7}$–$10^{10^8}$ band while variational exponent optimization pulls crossover down to $\sim 10^{1.2 \times 10^6}$.

---

## Task B — Independent 12-Core Contiguous Exclusion to $10^{22} + 10^{20}$ (`scan_mt.cpp`)

[`scan_mt.cpp`](scan_mt.cpp) implements the exact same zero-false-negative divisor-pair exclusion algorithm as `research/frontier/scan.cpp` (strictly independent of prime-cofactor scans: Tölö's $360360 \mid n$, 13-shift modular exclusion for $17 \le p \le 997$ via $4\tau(\gcd(360360, k)) > k + 2$ and $(997g)^2 < n - k$, followed by exact full-valuation lower bounds over shifts $1 \le k \le 96$ with prime cutoffs $\{43, 251, 4093\}$), accelerated **82×** using:
1. Exact 64-bit repeating word masks combining all 13 shifts per prime $31 \le p \le 997$,
2. Exact 64-bit modular pre-checks `(idx % p) * (base % p) % p == k % p` before `u128` division,
3. 12 `std::thread` workers dynamically scheduled across the $8{,}448$ admissible $17 \cdot 19 \cdot 23 \cdot 29$ wheel classes.

### Cross-Check Verification Against Single-Threaded Reference (`scan.cpp`)
- Slice $(10^{22} + 2\cdot 10^{18},\; 10^{22} + 2.01\cdot 10^{18}]$: `scan_ref` (2.83 s) and 12-thread `scan_mt` (0.04 s) agreed **bit-for-bit**: `27,750,027,750` multiples, `1,088,150,502` after wheel, `92,937` post-sieve, `92,937` excluded, largest shift `96`, `0` unresolved.
- Published slice $(10^{22} + 10^{15},\; 10^{22} + 10^{17}]$: 12-thread `scan_mt` (0.34 s) matched `research/frontier/README.md` **bit-for-bit**: `274,725,274,725` multiples, `10,772,690,080` after wheel, `920,937` post-sieve, `920,937` excluded, `0` unresolved.

### Completed Certified Contiguous Extension (50× Beyond $10^{22} + 2\cdot 10^{18}$)

| Interval $(10^{22} + a,\; 10^{22} + b]$ | Multiples of $360360$ | After $17,19,23,29$ | After all 13-shift filters | Excluded ($\le 96$) | Max shift | Unresolved | Wall time (12 threads) | Log |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $2\cdot 10^{18}$ to $10^{19}$ *(closes interrupted gap)* | 22,200,022,200,022 | 870,520,409,508 | 74,440,457 | 74,440,457 | 96 | **0** | 27.79 s | [`contiguous_2e18_to_1e19.log`](logs/contiguous_2e18_to_1e19.log) |
| $10^{19}$ to $5\cdot 10^{19}$ | 111,000,111,000,111 | 4,352,602,047,551 | 372,163,347 | 372,163,347 | 96 | **0** | 158.37 s | [`contiguous_1e19_to_5e19.log`](logs/contiguous_1e19_to_5e19.log) |
| $5\cdot 10^{19}$ to $10^{20}$ | 138,750,138,750,139 | 5,440,752,559,445 | 465,196,830 | 465,196,830 | 96 | **0** | 213.84 s | [`contiguous_5e19_to_1e20.log`](logs/contiguous_5e19_to_1e20.log) |
| **Total new contiguous exclusion ($9.8\cdot 10^{19}$)** | **271,950,271,950,272** | **10,663,875,016,504** | **911,800,634** | **911,800,634** | **96** | **0** | **400.00 s** | — |

Combined with the prior contiguous exclusion through $10^{22} + 2\cdot 10^{18}$, **every integer $24 < n \le 1.01 \times 10^{22}$ ($10^{22} + 10^{20}$) is now unconditionally ruled out.**

---

## Task C — 12-Core Architectural Merger Witness Hunt

### Track 1 — Bulk-First Merger in $[10^{22}, 10^{23}]$ ([`merger_bulk.cpp`](merger_bulk.cpp), [`m47_sweep.cpp`](m47_sweep.cpp))

Using [`export_classes.py`](export_classes.py) to export all 1,728 zero-extra CRT classes ([`zero_extra_1728.tsv`](zero_extra_1728.tsv)) and all 216 minimal-almost-prime rays ([`almost_minima_216.tsv`](almost_minima_216.tsv)) from `research/second/construct/`, our L2-cache-segmented (`SEG = 32768`) exact-tiered $h < 3.0$ 12-core sieve ran at **10.3–13.1M candidates/sec**:
- **Phase 1 (All 216 minimal-almost-prime rays):** 20 minimal 23-almost-prime rays on branches 56 & 120 (including the two headline $n \equiv 9 \pmod{27}, h = 36$ rays `34283810182822200` and `109084850581707000`) over $[10^{22}, 5\cdot 10^{23}]$ + 196 minimal 24-almost-prime rays on branch 16 over $[10^{22}, 10^{23}]$ (`183.4M` pts in `13.98 s`) $\to$ immediately broke global $N = 21$ with **`N = 20`** on `109084850581707000`.
- **Phase 2 (Exhaustive 1,728 zero-extra classes strictly in $[10^{22}, 10^{23}]$):** All 1,488 branch-16 + 84 branch-56 + 156 branch-120 classes (`1,039,557,888` pts in `100.93 s`, [`logs/merger_bulk.log`](logs/merger_bulk.log)) $\to$ produced two more $N = 20$ hits, smashed $N_{\mathrm{bulk}}$ to **`9`**, broke the $E = 64$ wall down to **`E = 58`** (twice) and `E = 61`, and lowered $K_{14} = 11/14$ to **`N = 33`**.
- **Phase 3 (Direct exact `M47` sweep, [`m47_sweep.cpp`](m47_sweep.cpp)):** Directly evaluated **all `75,596`** integers in $[10^{22}, 10^{23}]$ across all `2,524` strict zero-extra Transform B+C `M47` classes ($\le 2$ nonzero among $\{29..47\}$) in `1.20 s` (zero sieve false negatives; none beat $N = 20, N_{\mathrm{bulk}} = 9, E = 58$).

### Track 2 — 14-Prime-First + Bulk-Tier Pre-Filter Merger ([`merger_14prime.cpp`](merger_14prime.cpp), [`merger_14prime_allzero.cpp`](merger_14prime_allzero.cpp))

Using 64-bit repeating word masks (`P_sieve = 701`) paired with pure `__uint128_t` CIOS Montgomery base-2 SPRP (100/100 verified against GMP) over quiet-bulk `M37` classes ($11\cdot 13\cdot 17\cdot 19\cdot 23 \mid n$ or $\ge 2$ of $\{17,19,23\}$ dividing $n$), 12 cores achieved **22.4–33.65 billion multipliers/sec**:

| Campaign | Scope & Bulk Filter | Multipliers Screened | Wall Time | Rate | Survivors | $K_{14} = 13$ | $K_{14} = 14$ | Key Certified Outcomes |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **2A** (`TRACK2A`) | Quiet `M37` br16 ($\ge 2$ of $\{17,19,23\} \mid n$), $[10^{22}, 2\cdot 10^{23}]$ | $2.758 \times 10^{12}$ | 110.0 s | 25.07B/s | $6.30 \times 10^8$ | 5 | **2** | Brand-new **14-prime** `53142396331616882690400` ($N=41$), re-found `32787285076034277188400` ($N=35$), new **$K_{14}=13/14, N=30$** (`28291143374993598699600`) |
| **2B** (`TRACK2B`) | Joint `t2` word-mask (`P_bulk = 97` on $\{7,11,13,14,15\}$), $[10^{22}, 2\cdot 10^{23}]$ | $3.048 \times 10^{12}$ | 90.6 s | **33.65B/s** | $1.57 \times 10^8$ | 0 | **1** | 4× fewer survivors & 34% higher throughput; retained `32787285076034277188400` ($N=35$) |
| **2C** (`TRACK2C`) | Quiet Branch 56 (`r3 in {9,0}`, $25 \mid n$), $[10^{22}, 3\cdot 10^{23}]$ | $1.046 \times 10^{12}$ | 43.7 s | 23.96B/s | $2.52 \times 10^8$ | 2 | **1** | Re-found `77733076741658784646200` ($N=35, E=328$) |
| **2D** (`TRACK2D`) | 100% $17\cdot 19\cdot 23 \mid n$, `r3 in {18, 0}`, $[10^{22}, 1.5\cdot 10^{24}]$ | $2.688 \times 10^{12}$ | 120.0 s | 22.40B/s | $6.14 \times 10^8$ | 2 | 0* | `193845910367996701935120` ($r_{27}=18, N=31$): all **14 odd cofactors prime**, failing only $k=16$ via $2^9 \parallel (n-16)$ ($\tau = 20 > 18$) |
| **Total** | — | **$9.540 \times 10^{12}$** | **364.3 s** | **26.2B/s** | **$1.65 \times 10^9$** | **9** | **3 distinct** | Current $K_{14} = 14/14$ record remains $N = 29$ (`27150452403986778867000`); new $K_{14}=13/14$ bridge $N = 30$ |

Logs: [`logs/merger_14prime.log`](logs/merger_14prime.log), [`logs/merger_14prime_allzero.log`](logs/merger_14prime_allzero.log).

### Track 3 — Untried Algebraic & Structured Families Above $10^{22}$ ([`untried_families.cpp`](untried_families.cpp), [`logs/untried_families.log`](logs/untried_families.log))

| Family ($n > 10^{22}$, exact $K = 2000$) | Samples | Mean $N$ | Mean $N_{\mathrm{bulk}}$ | Mean $K_{14}$ | Mean $E$ | $\min N$ | $\min N_{\mathrm{bulk}}$ | $\min E$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1A` Prime-scaled $M_{47} \cdot P$ ($P \in [5, 4000]$) | 548 | 45.24 | 32.94 | 1.70 | 739.2 | 33 | 21 | 151 | Worse than composite control! |
| `1A` Matched composite control $M_{47} \cdot C$ | 548 | **44.26** | **32.16** | **1.90** | **608.7** | **28** | **19** | 160 | Smooth factors in $C$ align extra shifts ($\tau(n)$ is untested) |
| `1B` Prime-scaled $M_{43} \cdot P$ ($P \in [157, 8000]$) | 971 | 42.91 | 30.88 | 1.96 | 616.3 | 28 | 17 | 112 | Lower $\log n$ helps; no prime-multiplier anomaly |
| `1C` Prime-scaled $M_{53} \cdot P$ ($P \in [2, 1500]$) | 239 | 47.46 | 35.18 | 1.72 | 790.2 | 35 | 24 | 167 | $\log n$ penalty outweighs $53 \mid n$ |
| `1D` Prime-scaled $M_{59} \cdot P$ ($P \in [2, 800]$) | 139 | 48.77 | 36.50 | 1.73 | 913.2 | 33 | 23 | 190 | $\log n$ penalty dominates |
| `2` Near-square $n = Y^2 + b$ ($360360 \cdot 17 \mid n$, $Y/g$ prime) | 400 | 53.19 | 40.88 | 1.69 | 2607.3 | 39 | 26 | 363 | Worst family: $n - (b+u^2) = (Y-u)(Y+u)$ splits algebraically |
| `3A` Power-boosted $2^a 3^b 5^c 7^d \cdot M_{47}$ | 213 | **42.59** | **30.77** | **2.19** | **610.0** | **25** | **15** | 144 | Best unscreened structured family ($4\cdot M_{47}$ hits $N = 25$) |
| `3B` Shifted primorials $M_{53} \pm s \cdot M_{37}$ | 1,200 | 44.27 | 32.06 | 1.79 | 693.8 | 31 | 20 | 120 | Matches generic $M_{37}$ baseline at $1.64 \times 10^{23}$ |
| `3C` $\operatorname{lcm}(1..K) \cdot m$ ($K \in \{49, 53, 59, 61\}$) | 237 | 45.78 | 33.61 | 1.82 | 739.5 | 25 | 15 | 147 | Best at $4\cdot\operatorname{lcm}(1..49) = 4\cdot M_{47}$ |

(In addition, zero coprime near-square shifts $b \le 500$ satisfy $-b \equiv \square \pmod{360360}$; the smallest admissible non-coprime shifts are $b = 140, 360, 404, 495$ and the smallest coprime shift is $b = 959$.)

---

## Complete Table of Independently `whole.py --check` Certified Records

Every certificate below was generated by `python3 research/construction/whole.py <n>` and independently replayed across **all $1 \le k < n$** with `python3 research/construction/whole.py --check <cert>` (11/11 passed):

| Role / New Record | $n$ | Br | $n \bmod 27$ | $N$ | $N_{\mathrm{bulk}}$ | $K_{14}$ | $E$ | $\max k$ | Lucas Cert (`rem`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Global $\min N$ & Global $\min N_{\mathrm{bulk}}$** | `20845019967218834587200` | 16 | 18 | **20** | **9** | 3/14 | 168 | **252** | [`cert_N20_bulk9_br16.json`](certs/cert_N20_bulk9_br16.json) (115) |
| **Global $\min N$ (br120, $h=36$ ray)** | `50346445346127974043000` | 120 | 9 | **20** | 11 | **5/14** | 760 | 520 | [`cert_N20_br120_am23.json`](certs/cert_N20_br120_am23.json) (124) |
| **Global $\min N$ (3rd witness)** | `20358028264520657430720` | 16 | 0 | **20** | **10** | 4/14 | 300 | 918 | [`cert_N20_bulk10_br16.json`](certs/cert_N20_bulk10_br16.json) (114) |
| **Low-$n$ $N_{\mathrm{bulk}} = 10$ witness** | `11067894917073669074400` | 16 | 0 | 23 | **10** | 1/14 | 174 | 352 | [`cert_bulk10_E174_br16.json`](certs/cert_bulk10_E174_br16.json) (112) |
| **Global $\min E$ (lower $N$)** | `48034371168004336315200` | 16 | 18 | 34 | 20 | 0/14 | **58** | 504 | [`cert_E58_N34_br16.json`](certs/cert_E58_N34_br16.json) (114) |
| **Global $\min E$ (2nd witness)** | `33274565183704691246400` | 16 | 18 | 42 | 30 | 2/14 | **58** | 360 | [`cert_E58_N42_br16.json`](certs/cert_E58_N42_br16.json) (117) |
| **Sub-64 $E$ (lowest $N$)** | `32003849752991933937120` | 16 | 0 | 32 | 19 | 1/14 | **61** | 330 | [`cert_E61_N32_br16.json`](certs/cert_E61_N32_br16.json) (124) |
| **New $K_{14} = 11$ bridge ($\min N$)** | `33604849500847535710800` | 16 | 18 | **33** | 30 | **11/14** | 816 | 1104 | [`cert_N33_K14_11_br16.json`](certs/cert_N33_K14_11_br16.json) (121) |
| **New $K_{14} = 13$ bridge ($\min N$)** | `28291143374993598699600` | 16 | 0 | **30** | 29 | **13/14** | 434 | 684 | [`cert_K14_13_N30.json`](certs/cert_K14_13_N30.json) (119) |
| **14-odd-prime $r_{27}=18$ near-miss** | `193845910367996701935120` | 16 | 18 | 31 | 30 | **13/14** | 1648 | 1120 | [`cert_K14_13_r27_18_N31.json`](certs/cert_K14_13_r27_18_N31.json) (144) |
| **New certified all-14-prime hit** | `53142396331616882690400` | 16 | 0 | 41 | 41 | **14/14** | 1184 | 2160 | [`cert_14prime_N41_new.json`](certs/cert_14prime_N41_new.json) (128) |

---

## Reproducibility

From the workspace root:

```bash
DIR=research/neon-round/witness-hunt

# 1. Verify all 11 Lucas certificates independently across 1 <= k < n
for f in "$DIR"/certs/*.json; do
  echo -n "$f: "
  python3 research/construction/whole.py --check "$f" | python3 -c \
    'import json,sys; d=json.load(sys.stdin); print("n=", d["n"], "N=", d["count_of_violations"], "E=", d["max_tau_minus_k_among_violations"])'
done

# 2. Task A: Exact finite-y table + empirical calibration + scale model
clang++ -std=c++17 -O3 "$DIR/exact_fy_table.cpp" -o "$DIR/exact_fy_table"
"$DIR/exact_fy_table" > "$DIR/exact_fy_table.json"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/empirical_cal.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/empirical_cal"
"$DIR/empirical_cal" > "$DIR/logs/empirical_cal.txt"
python3 "$DIR/scale_calibration.py" > "$DIR/logs/scale_calibration.txt"

# 3. Task B: 12-core independent divisor-pair contiguous exclusion to 10^22 + 10^20
clang++ -std=c++17 -O3 -pthread -Wall -Wextra -Werror "$DIR/scan_mt.cpp" -o "$DIR/scan_mt"
"$DIR/scan_mt" 2000000000000000000  8000000000000000000  12 "$DIR/logs/contiguous_2e18_to_1e19.log"
"$DIR/scan_mt" 10000000000000000000 40000000000000000000 12 "$DIR/logs/contiguous_1e19_to_5e19.log"
"$DIR/scan_mt" 50000000000000000000 50000000000000000000 12 "$DIR/logs/contiguous_5e19_to_1e20.log"

# 4. Task C: Export classes and rebuild/run Tracks 1, 2, 3
python3 "$DIR/export_classes.py"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/merger_bulk.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/merger_bulk"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/m47_sweep.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/m47_sweep"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/merger_14prime.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/merger_14prime"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/merger_14prime_allzero.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/merger_14prime_allzero"
clang++ -std=c++17 -O3 -pthread -I/opt/homebrew/opt/gmp/include "$DIR/untried_families.cpp" -L/opt/homebrew/opt/gmp/lib -lgmp -o "$DIR/untried_families"
"$DIR/merger_bulk" 12
"$DIR/m47_sweep"
"$DIR/merger_14prime" 12 110
"$DIR/merger_14prime_allzero" 12 120
"$DIR/untried_families"
```
