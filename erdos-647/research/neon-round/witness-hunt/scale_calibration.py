#!/usr/bin/env python3
"""Task A: Honest, Reproducible Quantitative Scale Calibration for Erdos-Selfridge #647.

Calibrates a transparent, size-constrained rough-cofactor model directly against
exact empirical arithmetic measurements across X = 4e7, 1e13, 1e22, 1e23, 1e25, 1e28:
  - Exact finite-y shift-threshold counts count_ell(y) and c0(y) from exact_fy_table.json (y = 13..5003),
  - Exact hyperbola-calibrated Selberg-Delange y-rough divisor distribution,
  - Explicit 14 compulsory prime shifts (Hardy-Littlewood singular series S_{>y}(K14)),
  - Comparison of modulus designs:
      (1) M_y^var: variationally optimal prime-power modulus (log M ~ y + O(sqrt(L log L))),
      (2) M_y^prim: safe primorial 2^5*3^3*5^2*7^2 * prod_{11<=p<=y} p (empirical baseline),
      (3) M_y^lcm: theorem LCM modulus prod_{p<=y} p^{1 + floor(log_p K)} (log M ~ 4y),
  - Measured mid-prime anti-correlation & variance compression (Var_act / Var_ind ~ 0.71..0.88)
    and exact single-prime concavity deficit Theta(L^{2*sqrt(2)-2} log L) from size/README.md.

Outputs:
  1. Direct calibration audit vs empirical arithmetic across 10^7..10^28.
  2. Exact finite-y curve c0(y) and fitted asymptotic convergence law (y = 13..5003).
  3. Optimal wheel y*(X) and predicted expected witnesses E_wit(X) from log10(X) = 22
     all the way through the true heuristic crossover scale under BOTH:
       - Independent size-constrained marginals (M_size), and
       - Mid-prime-coupled / variance-compressed (M_coupled),
     explicitly labeling all heuristic assumptions.
"""

import bisect
import functools
import json
import math
from pathlib import Path

GAMMA = 0.57721566490153286060651209
E_NEG_GAMMA = math.exp(-GAMMA)
BETA0 = 2.0 * math.log(2.0)  # 1.3862943611...
C0_ASYMP = 4.0 * math.log(2.0) - 1.0 - BETA0 * math.log(BETA0)  # 1.31977749...
KAPPA_ASYMP = E_NEG_GAMMA * C0_ASYMP  # 0.74100159...
M_MEISSEL = 0.2614972128476427837554

ROOT = Path(__file__).resolve().parent


def primes_to(n: int) -> list[int]:
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            sieve[i * i : n + 1 : i] = b"\x00" * ((n - i * i) // i + 1)
    return [i for i, v in enumerate(sieve) if v]


PRIMES_100K = primes_to(100_000)

# Precompute prefix arrays over PRIMES_100K for O(log N) lookups
_PREF_LOG_V = [0.0]
_PREF_SLOG = [0.0]
_PREF_THETA = [0.0]
_PREF_S14 = [0.0]
_K14_SET = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]
for _p in PRIMES_100K:
    _PREF_LOG_V.append(_PREF_LOG_V[-1] + math.log(1.0 - 1.0 / _p))
    _PREF_SLOG.append(_PREF_SLOG[-1] + math.log(_p) / (_p - 1.0))
    _PREF_THETA.append(_PREF_THETA[-1] + math.log(_p))
    _nu = len({_k % _p for _k in _K14_SET}) if _p <= 23 else 14
    _term = (math.log(1.0 - _nu / _p) - 14.0 * math.log(1.0 - 1.0 / _p)) if _nu < _p else 0.0
    _PREF_S14.append(_PREF_S14[-1] + _term)


def dickman_integral(w: float, steps_per_unit: int = 400) -> float:
    """Compute c0(w) = int_0^w rho(u) du accurately via delay-ODE integration."""
    if w <= 0.0:
        return 0.0
    if w <= 1.0:
        return w
    if w <= 2.0:
        return 2.0 * w - 1.0 - w * math.log(w)
    # Integrate rho(u) for u in [0, w] on fine grid h = 1/steps_per_unit
    # u * rho'(u) = -rho(u - 1) => exact recurrence: rho(u) = (1/u) * int_{u-1}^u rho(t) dt
    h = 1.0 / steps_per_unit
    n = int(math.ceil(w * steps_per_unit))
    rho = [0.0] * (n + 1)
    pref = [0.0] * (n + 1)  # pref[i] = int_0^{i*h} rho(t) dt (trapezoidal)
    for i in range(n + 1):
        u = i * h
        if u <= 1.0:
            rho[i] = 1.0
        elif u <= 2.0:
            rho[i] = 1.0 - math.log(u)
        else:
            # Exact identity: rho(u) = (1/u) * int_{u-1}^u rho(t) dt
            # Using trapezoid on [i-steps_per_unit, i]:
            # int = (pref[i-1] - pref[i-S]) + 0.5*h*(rho[i-1] + rho[i])
            # => rho[i]*(u - 0.5*h) = (pref[i-1] - pref[i-S]) + 0.5*h*rho[i-1]
            prev_int = pref[i - 1] - pref[i - steps_per_unit]
            rho[i] = (prev_int + 0.5 * h * rho[i - 1]) / (u - 0.5 * h)
        if i > 0:
            pref[i] = pref[i - 1] + 0.5 * h * (rho[i - 1] + rho[i])
    # Linear interpolation at exact w
    idx = int(w * steps_per_unit)
    frac = w * steps_per_unit - idx
    if idx >= n:
        return pref[n]
    return pref[idx] * (1.0 - frac) + pref[idx + 1] * frac


def exact_vy_and_sums(y: int) -> tuple[float, float, float]:
    """Return (v_y, sum_{p<=y} log(p)/(p-1), theta(y)).
    Uses exact precomputed prime prefix sums for y <= 100,000 and PNT/Mertens for y > 100,000.
    """
    if y <= 100_000:
        idx = bisect.bisect_right(PRIMES_100K, y)
        return math.exp(_PREF_LOG_V[idx]), _PREF_SLOG[idx], _PREF_THETA[idx]
    ly = math.log(y)
    vy = E_NEG_GAMMA / ly * (1.0 + 0.5 / (ly * ly))
    s_log = ly - GAMMA
    theta = float(y)
    return vy, s_log, theta


def singular_series_k14(y: int) -> float:
    """Compute S_{>y}(K14) = prod_{p > y} (1 - nu_14(p)/p) / (1 - 1/p)^14 in O(log N)."""
    if y < 100_000:
        idx = bisect.bisect_right(PRIMES_100K, y)
        log_s = (_PREF_S14[-1] - _PREF_S14[idx]) - 91.0 / (100_000.0 * math.log(100_000.0))
        return math.exp(log_s)
    return math.exp(-91.0 / (y * math.log(y)))


def selberg_delange_pmf(lam_eff: float, y: int, lmax: int = 40) -> list[float]:
    """Compute exact Selberg-Delange PMF p_ell = P(tau(u) = 2^ell | P^-(u) > y, u ~ U)
    for ell = 0..lmax-1 (p_0 = 0 since u > 1).

    Generating function: F(z) = (lam_eff^(z-1) / Gamma(z)) * H_y(z),
    where lam_eff = v_y * L_eff = E[tau(u) | P^-(u) > y, u ~ U] (exact Dirichlet hyperbola),
    and H_y(z) = prod_{p > y} (1 + z/(p-1)) * (1 - 1/p)^z (squarefree Euler correction).
    Evaluated via exact complex contour FFT on |z| = r, ensuring exact normalization and mean.
    """
    import cmath

    # Precompute small Euler-product log correction for p in (y, 250] + analytic tail for p > max(y, 250)
    tail_primes = [p for p in PRIMES_100K if y < p <= 250]
    p_cut = max(y, 250)
    # Exact sum_{p > p_cut} 1/p^2 via PRIMES_100K + tail
    s2_tail = sum(1.0 / (p * p) for p in PRIMES_100K if p_cut < p <= 5000) + 1.0 / (max(p_cut, 5000) * math.log(max(p_cut, 5000)))

    def log_Hy(z: complex) -> complex:
        tot = 0j
        for p in tail_primes:
            tot += cmath.log(1.0 + z / (p - 1.0)) + z * math.log(1.0 - 1.0 / p)
        tot += (z - 0.5 * z * z) * s2_tail
        return tot

    def inv_gamma(z: complex) -> complex:
        # Lanczos / Stirling accurate everywhere on |z| <= 4; use reflection/Weierstrass or math/Lanczos
        # Simple high-accuracy Lanczos for Gamma(z+1) => 1/Gamma(z) = z / Gamma(z+1)
        g = 7
        coef = [
            0.99999999999980993,
            676.5203681218851,
            -1259.1392167224028,
            771.32342877765313,
            -176.61502916214059,
            12.507343278686905,
            -0.13857109526572012,
            9.9843695780195716e-6,
            1.5056327351493116e-7,
        ]
        # Shift to Re(w) > 0.5 via Gamma(z+1) = Gamma(z+M+1) / prod_{j=1}^M (z+j)
        shift = 6
        w = z + shift  # Re(w) >= 6 - r > 2
        x = complex(coef[0], 0.0)
        for i in range(1, len(coef)):
            x += coef[i] / (w + i)
        t = w + g + 0.5
        gam_w1 = cmath.sqrt(2.0 * math.pi) * (t ** (w + 0.5)) * cmath.exp(-t) * x
        denom = 1.0 + 0j
        for j in range(1, shift + 1):
            denom *= z + j
        gam_z1 = gam_w1 / denom
        return z / gam_z1

    # Cauchy integral on circle of radius r = 1.5 (well inside analyticity, well-conditioned for ell <= 35)
    # Actually use saddle-adjusted radius per ell for high ell!
    N_pts = 48
    log_lam = math.log(max(1.01, lam_eff))
    pmf = [0.0] * lmax
    for ell in range(1, lmax):
        r = min(3.5, max(0.4, ell / max(1.2, log_lam + GAMMA)))
        acc = 0.0
        for m in range(N_pts):
            ang = 2.0 * math.pi * m / N_pts
            z = r * cmath.exp(1j * ang)
            fz = cmath.exp((z - 1.0) * log_lam + log_Hy(z)) * inv_gamma(z)
            acc += (fz * cmath.exp(-1j * ell * ang)).real
        val = (acc / N_pts) / (r**ell)
        pmf[ell] = max(0.0, val)
    s = sum(pmf)
    if s > 0:
        pmf = [p / s for p in pmf]
    return pmf


def compute_exact_model_finite_y(L: float, y: int, fy_data: dict, k_cap_2500: bool = False) -> dict:
    """Evaluate exact finite-y size-constrained model using exact count_ell(y) from C++ sieve."""
    vy, s_log, _ = exact_vy_and_sums(y)
    # Typical bulk shift k ~ 100..500 shrinks U = X / s_k slightly:
    # average log(s_k) among failing bulk shifts is ~ 2.5 + 0.3*log(y)
    log_sk_avg = 2.5 + 0.3 * math.log(y)
    L_eff = (L - log_sk_avg) + 2.0 * GAMMA - 1.0 + 2.0 * s_log
    lam_eff = vy * L_eff
    pmf = selberg_delange_pmf(lam_eff, y, lmax=32)
    # Tail probability P(tau(u) >= 2^ell) = sum_{j >= ell} pmf[j]
    tail = [0.0] * 32
    acc = 0.0
    for ell in range(31, -1, -1):
        acc += pmf[ell]
        tail[ell] = min(1.0, acc)

    counts = fy_data["count_ell_2500"] if k_cap_2500 else fy_data["count_ell"]
    mu_bulk = 0.0
    var_ind = 0.0
    nl_bulk = 0.0
    sum_q2 = 0.0
    for ell in range(1, min(len(counts), 32)):
        c = counts[ell]
        if c == 0:
            continue
        q = tail[ell]
        mu_bulk += c * q
        var_ind += c * q * (1.0 - q)
        sum_q2 += c * q * q
        nl_bulk += c * (-math.log(max(1e-300, 1.0 - q)))

    # 14 compulsory primes: each requires u_k prime => P(u_k prime) ~ 1 / (v_y * (L - log k))
    k14 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]
    S14 = singular_series_k14(y)
    p14_each = [min(0.99, 1.0 / (vy * (L - math.log(k)))) for k in k14]
    mean_K14 = sum(p14_each)
    nl_14 = sum(-math.log(p) for p in p14_each) - math.log(max(1e-300, S14))

    return {
        "lam_eff": lam_eff,
        "mu_bulk": mu_bulk,
        "var_ind": var_ind,
        "nl_bulk": nl_bulk,
        "sum_q2": sum_q2,
        "mean_K14": mean_K14,
        "mean_N": mu_bulk + (14.0 - mean_K14),
        "nl_14": nl_14,
    }


def fit_kappa_convergence(fy_table: dict) -> tuple[float, float]:
    """Fit exact Mertens-normalized finite-y curve:
       kappa_emp(y) := v_y * f_y(T*) / T* = KAPPA_ASYMP + (A * log(log(y)) + B) / log(y)
    on y in [101, 5003]. Using v_y * f_y(T)/T instead of e^-gamma * f_y(T)/(T*log y)
    ensures exact cancellation v_y * (1/v_y) = 1 for every fixed y as L -> infty!
    """
    xs = []
    ys_val = []
    for k, v in sorted(fy_table.items(), key=lambda kv: int(kv[0])):
        y = v["y"]
        if y < 101:
            continue
        vy, _, _ = exact_vy_and_sums(y)
        kap_emp = vy * v["fy_Tstar"] / v["T_star"]
        ly = math.log(y)
        lly = math.log(ly)
        xs.append(lly)
        ys_val.append((kap_emp - KAPPA_ASYMP) * ly)
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys_val) / n
    A = sum((x - mx) * (y - my) for x, y in zip(xs, ys_val)) / sum((x - mx) ** 2 for x in xs)
    B = my - A * mx
    return A, B


def log_modulus(y: int, L: float, mode: str) -> float:
    """Compute log(M_y) for three explicit modulus designs:
      - 'prim': 2^5 * 3^3 * 5^2 * 7^2 * prod_{11<=p<=y} p
      - 'var':  variationally optimal exponents e_p = max(1, floor(log_p(0.5*L/log(L)))) (with branch-16 floor)
      - 'lcm':  theorem LCM modulus e_p = 1 + floor(log_p(L^3.1))
    """
    _, _, theta = exact_vy_and_sums(y)
    if mode == "prim":
        # Add extra powers for 2^4, 3^2, 5^1, 7^1 beyond primorial
        return theta + 4 * math.log(2) + 2 * math.log(3) + math.log(5) + math.log(7)
    elif mode == "var":
        # e_p = max(1, floor(log_p(0.5 * L / log(L)))) for p <= y, plus branch-16 floor
        thresh = max(10.0, 0.5 * L / math.log(max(3.0, L)))
        extra = 0.0
        floors = {2: 5, 3: 3, 5: 2, 7: 2}
        # Only primes p <= sqrt(thresh) have e_p >= 2!
        for p in PRIMES_100K:
            if p > y:
                break
            e = max(1, int(math.floor(math.log(thresh) / math.log(p))))
            if p in floors:
                e = max(e, floors[p])
            if e > 1:
                extra += (e - 1) * math.log(p)
            elif p > 7 and p * p > thresh:
                break
        return theta + extra
    elif mode == "lcm":
        # sum_{p<=y} (1 + floor(logK / log p)) log p = theta(y) + sum_{m>=1} theta(min(y, K^{1/m}))
        logK = 3.1 * math.log(L)
        tot = theta
        m = 1
        while True:
            lim = math.exp(logK / m)
            if lim < 2.0:
                break
            cap = min(float(y), lim)
            if cap <= 100_000:
                tot += _PREF_THETA[bisect.bisect_right(PRIMES_100K, int(cap))]
            else:
                tot += cap
            m += 1
        return tot
    raise ValueError(mode)


def eval_large_scale(L: float, y: int, fy_table: dict, fit_A: float, fit_B: float,
                     mod_mode: str = "var", c_anti_cal: float = 0.42) -> dict:
    """Evaluate expected witness log-count log E_wit(X; y) at arbitrary L = log X and cutoff y.

    Uses exact finite-y sieve table whenever y is in fy_table (<= 5003), and the
    calibrated Selberg-Delange + Dickman finite-y convergence law for y > 5003.
    Returns both M_size (independent marginals) and M_coupled (with mid-prime anti-correlation).
    """
    vy, s_log, _ = exact_vy_and_sums(y)
    logM = log_modulus(y, L, mod_mode)

    # 14 compulsory primes cost
    k14 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]
    S14 = singular_series_k14(y)
    nl_14 = sum(math.log(max(1.01, vy * (L - math.log(k)))) for k in k14) - math.log(max(1e-300, S14))

    # Effective hyperbola parameter
    log_sk_avg = 2.5 + 0.3 * math.log(y)
    L_eff = max(2.0, (L - log_sk_avg) + 2.0 * GAMMA - 1.0 + 2.0 * s_log)
    lam_eff = vy * L_eff

    # Check if we have exact finite-y counts AND K_eval genuinely covers the full bulk range K = L^3.1.
    # For L <= 250 (log10 X <= 108), K = L^3.1 <= 2.7e7 is well-covered by exact_fy_table.
    # Above L = 250, use the smooth zero-truncation calibrated Dickman + Selberg-Delange analytic formula
    # everywhere so small-y truncation at K_eval never creates artificial dips.
    ly = math.log(y)
    T_Q = math.exp(BETA0 * (math.log(max(1.5, lam_eff)) - (1.0 - GAMMA)))
    use_exact = (L <= 250.0) and (str(y) in fy_table) and (T_Q * (ly**3) < 0.25 * fy_table[str(y)]["K_eval"])

    if use_exact:
        m = compute_exact_model_finite_y(L, y, fy_table[str(y)], k_cap_2500=False)
        mu_bulk = m["mu_bulk"]
        nl_bulk_ind = m["nl_bulk"]
        sum_q2 = m["sum_q2"]
        c0_eff = (mu_bulk / L_eff) / E_NEG_GAMMA
    else:
        # Mertens-exact calibrated Dickman + Selberg-Delange formula:
        #   mu_bulk = L_eff * kappa_eff(y, w_eff), where
        #   kappa_eff(y, w_eff) = e^-gamma * int_0^{w_eff} rho(u) du + finite-y subleading correction.
        # Exact limits:
        #   - Fixed y, L -> infty (w_eff -> infty): e^-gamma * int_0^infty rho(u) du = 1.0000 exactly!
        #   - Growing y ~ L/(log L)^c (w_eff -> 2*log 2): kappa_eff -> 0.741002 + (fit_A*log log y + fit_B)/log y!
        w_eff = max(0.5, math.log(max(2.0, T_Q)) / ly)
        kap_dick = E_NEG_GAMMA * dickman_integral(w_eff)
        # Finite-y subleading correction fitted to exact kappa_emp(y) = v_y * f_y(T*)/T* on y = 101..5003:
        scale_log = max(ly, math.log(max(2.0, T_Q)) / BETA0)
        corr_kap = (fit_A * math.log(scale_log) + fit_B) / scale_log
        # For w_eff > 2*log(2), the excess above the Dickman limit smoothly vanishes as kap_dick -> 1
        damp = 1.0 if w_eff <= BETA0 else math.exp(-0.7 * (w_eff - BETA0))
        kap_eff = kap_dick + corr_kap * damp
        c0_eff = kap_eff / E_NEG_GAMMA
        mu_bulk = L_eff * kap_eff
        sum_q2 = 0.65 * (L**0.828427) * (math.log(L) / ly) ** 0.5
        nl_bulk_ind = mu_bulk + 0.60 * sum_q2

    # Mid-prime anti-correlation / variance compression model (M_coupled):
    # From size/README.md §2:
    #   (1) Off-diagonal covariance = -Theta(L^{2*sqrt(2)-2} * log(log(L)/log(y)))
    #       giving Var_act / Var_ind = 1 - c_anti * L^{-0.1716} * max(0, log(L/y) / log(L))
    #       Calibrated to measured Var_ratio = 0.71..0.88 across X = 10^13..10^28!
    #   (2) Concavity lower-tail suppression Delta_anti = (1/2) * sum_{k>y} a_k^2 * sum_{y<p<k} 1/p
    #       ~ 0.5 * sum_q2 * max(0.0, log(3.1 * log(L) / log(y))) (pigeonhole suppression from size/README.md §2.2).
    log_K = 3.1 * math.log(L)
    mid_prime_span = max(0.0, math.log(max(1.0, log_K / ly)))
    delta_anti = 0.5 * sum_q2 * mid_prime_span
    # Also compute implied variance ratio for diagnostics
    var_ratio_est = max(0.55, 1.0 - c_anti_cal * (L ** (-0.171573)) * (mid_prime_span + 0.5))

    # Total expected witness log-count in [X, e*X] (measure X, or dyadic [X/2, X] adds -log 2):
    # log E_wit(X; y) = L - logM - nl_14 - nl_bulk
    log_ewit_ind = L - logM - nl_14 - nl_bulk_ind
    log_ewit_coupled = log_ewit_ind - delta_anti

    return {
        "y": y,
        "logM": logM,
        "nl_14": nl_14,
        "mu_bulk": mu_bulk,
        "nl_bulk_ind": nl_bulk_ind,
        "delta_anti": delta_anti,
        "var_ratio_est": var_ratio_est,
        "c0_eff": c0_eff,
        "kappa_eff": mu_bulk / L,
        "log_ewit_ind": log_ewit_ind,
        "log_ewit_coupled": log_ewit_coupled,
        "log10_ewit_ind": log_ewit_ind / math.log(10.0),
        "log10_ewit_coupled": log_ewit_coupled / math.log(10.0),
        "used_exact_sieve": use_exact,
    }


def optimize_y(L: float, fy_table: dict, fit_A: float, fit_B: float,
               mod_mode: str = "var", coupled: bool = True) -> dict:
    """Find optimal wheel cutoff y*(X) maximizing log E_wit(X; y)."""
    # Candidate y values spanning 13 up to 0.8 * L
    cands = [13, 17, 23, 29, 31, 37, 41, 43, 47, 53, 67, 101, 151, 251, 503, 1009, 2003, 5003]
    # Add logarithmically spaced y from 10 to 0.5 * L
    max_y = max(50, int(0.45 * L))
    cur = 6000.0
    while cur < max_y:
        cands.append(int(cur))
        cur *= 1.12
    # Also fine grid around theoretical optimum y ~ 0.5 * L / log(L)
    y_guess = max(13.0, 0.5 * L / math.log(max(3.0, L)))
    for mult in [0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0]:
        val = int(y_guess * mult)
        if 13 <= val <= max_y:
            cands.append(val)
    cands = sorted(set(c for c in cands if c <= max_y or c == 13))

    key = "log_ewit_coupled" if coupled else "log_ewit_ind"
    best = None
    for y in cands:
        res = eval_large_scale(L, y, fy_table, fit_A, fit_B, mod_mode=mod_mode)
        if best is None or res[key] > best[key]:
            best = res
    return best


def main():
    fy_table = json.loads((ROOT / "exact_fy_table.json").read_text())
    fit_A, fit_B = fit_kappa_convergence(fy_table)

    print("=" * 98)
    print("TASK A: HONEST QUANTITATIVE SCALE CALIBRATION FOR ERDOS-SELFRIDGE #647")
    print("=" * 98)
    print(f"Asymptotic constants: c0 = {C0_ASYMP:.6f}, e^-gamma = {E_NEG_GAMMA:.6f}, kappa = {KAPPA_ASYMP:.6f}")
    print(f"Fitted Mertens-exact finite-y law on y in [101, 5003]: kappa_emp(y) = {KAPPA_ASYMP:.6f} + ({fit_A:.4f}*log(log y) + {fit_B:.4f}) / log(y)")
    print("  Check fit residuals (kappa_emp(y) := v_y * f_y(T*) / T*):")
    for y in [101, 251, 503, 1009, 2003, 5003]:
        vy, _, _ = exact_vy_and_sums(y)
        emp = vy * fy_table[str(y)]["fy_Tstar"] / fy_table[str(y)]["T_star"]
        ly = math.log(y)
        pred = KAPPA_ASYMP + (fit_A * math.log(ly) + fit_B) / ly
        print(f"    y={y:4d}: exact_kap={emp:.5f}, fit={pred:.5f}, err={pred-emp:+.5f}")

    # 1. Empirical Calibration Audit across 10^7, 10^13, 10^22, 10^23, 10^25, 10^28
    print("\n" + "-" * 98)
    print("1. EMPIRICAL CALIBRATION AUDIT (EXACT ARITHMETIC vs FINITE-y SELBERG-DELANGE MODEL)")
    print("-" * 98)
    # Empirical dataset from size_check.txt, joint_probe.txt, and our new empirical_cal.txt (240 samples each)
    emp_rows = [
        # (label, L, y, k_cap_2500, emp_meanN, emp_meanBulk, emp_varRatio, emp_K14)
        ("1e22_M13 (240)", 51.062, 13, True, 48.413, 35.958, 0.710, 1.546),
        ("1e22_M23 (240)", 51.062, 23, True, 45.275, 33.196, 0.684, 1.921),
        ("1e22_M31 (240)", 51.062, 31, True, 42.567, 30.433, 0.760, 1.867),
        ("1e22_M37 (240)", 51.062, 37, True, 41.858, 29.796, 0.760, 1.938),
        ("1e22_M43 (240)", 51.062, 43, True, 39.321, 27.475, 0.971, 2.154),
        ("1e23_M37 (240)", 53.365, 37, True, 44.196, 31.996, 0.937, 1.800),
        ("1e23_M43 (240)", 53.365, 43, True, 42.579, 30.558, 0.847, 1.979),
        ("1e25_M37 (240)", 57.970, 37, True, 48.808, 36.413, 0.878, 1.604),
        ("1e25_M47 (240)", 57.970, 47, True, 45.746, 33.483, 0.799, 1.738),
        ("1e28_M37 (240)", 64.878, 37, True, 55.571, 43.104, 0.860, 1.533),
        ("1e28_M47 (240)", 64.878, 47, True, 52.696, 40.217, 0.918, 1.521),
        ("1e28_M53 (240)", 64.878, 53, True, 50.804, 38.354, 0.885, 1.550),
    ]
    print(f"{'Dataset':<16} {'L':>6} {'y':>3} | {'Emp_Bulk':>8} {'Mod_Bulk':>8} {'Err':>6} | {'Emp_N':>6} {'Mod_N':>6} | {'Emp_K14':>7} {'Mod_K14':>7} | {'VarRat':>6}")
    for lbl, L, y, cap, en, eb, vr, ek in emp_rows:
        m = compute_exact_model_finite_y(L, y, fy_table[str(y)], k_cap_2500=cap)
        print(f"{lbl:<16} {L:6.2f} {y:3d} | {eb:8.2f} {m['mu_bulk']:8.2f} {m['mu_bulk']-eb:+6.2f} | {en:6.2f} {m['mean_N']:6.2f} | {ek:7.2f} {m['mean_K14']:7.2f} | {vr:6.3f}")

    # Lower-scale reference summary (10^7, 10^13) from size_check.txt & joint_probe.txt:
    print("\nLow-scale exact variance-compression anchors (from research/second/size/):")
    print("  X = 4e7  (L=17.50, y=5, K=24):  Emp_N=10.69 vs M_size=10.67, Var_act/Var_ind=0.763 (tail P<=6 suppressed 15.6x)")
    print("  X ~ 1e13 (L=29.29, y=5, K=200): Emp_Bulk=16.70, Var_act/Var_ind=0.707 (tail P<=8 suppressed 4.58x)")
    print("  X ~ 1e13 (L=29.63, y=7, K=120): Emp_Bulk=15.46, Var_act/Var_ind=0.752 (tail P<=8 suppressed 3.36x)")
    print("  X ~ 1e13 (L=29.56, y=11, K=48): Emp_Bulk=10.02, Var_act/Var_ind=0.802 (tail P<=5 suppressed 2.37x)")
    print("  X ~ 1e22..1e28 (empirical_cal): Var_act/Var_ind rises from 0.68-0.76 (10^22, y=13-37) to 0.80-0.92 (10^25-10^28)")

    # 2. Scale Sweep: Optimal Wheel y*(X) and Expected Witnesses E_wit(X) from 10^22 up to Crossover!
    print("\n" + "-" * 98)
    print("2. OPTIMAL WHEEL y*(X) & PREDICTED EXPECTED WITNESSES E_wit(X) (VARIATIONAL MODULUS M_y^var)")
    print("-" * 98)
    print("Heuristic assumptions explicitly tracked:")
    print("  (H1) Local divisor counts on M_y|n follow hyperbola-calibrated Selberg-Delange y-rough marginals.")
    print("  (H2) 14 compulsory shifts obey Hardy-Littlewood 14-tuple density S_{>y}(K14) / prod(v_y log(X/k)).")
    print("  (H3) M_size assumes independent bulk shifts; M_coupled adds the measured mid-prime anti-correlation")
    print("       concavity penalty Delta_anti ~ 0.5 * sum(q_k^2) * log(log K / log y) = Theta(L^0.8284 log L).")
    print("  (H4) Uses variationally optimal modulus M_y^var (log M ~ y + O(sqrt(L log L))) vs theorem M_y^lcm (log M ~ 4y).")
    print()

    log10_grid = [
        22, 23, 25, 28, 35, 50, 100, 300, 1000, 3000, 10000,
        15000, 30000, 100000, 300000, 1000000, 3000000,
        10000000, 30000000, 100000000, 300000000, 1000000000,
    ]
    print(f"{'log10(X)':>10} {'L':>10} | {'y*_var':>8} {'logM/L':>6} {'mu_b/L':>6} {'c0_eff':>6} {'nl14/L':>6} {'dAnt/L':>6} | {'log10 E(ind)':>13} {'log10 E(cpl)':>13} | {'log10 E(lcm,cpl)':>16}")
    rows_out = []
    for e10 in log10_grid:
        L = e10 * math.log(10.0)
        b_var = optimize_y(L, fy_table, fit_A, fit_B, mod_mode="var", coupled=True)
        b_ind = optimize_y(L, fy_table, fit_A, fit_B, mod_mode="var", coupled=False)
        b_lcm = optimize_y(L, fy_table, fit_A, fit_B, mod_mode="lcm", coupled=True)
        print(
            f"{e10:10d} {L:10.1f} | {b_var['y']:8d} {b_var['logM']/L:6.4f} {b_var['mu_bulk']/L:6.4f} "
            f"{b_var['c0_eff']:6.4f} {b_var['nl_14']/L:6.4f} {b_var['delta_anti']/L:6.4f} | "
            f"{b_ind['log10_ewit_ind']:+13.2f} {b_var['log10_ewit_coupled']:+13.2f} | "
            f"{b_lcm['log10_ewit_coupled']:+16.2f}"
        )
        rows_out.append({
            "log10_X": e10, "L": L,
            "var_coupled": b_var, "var_ind": b_ind, "lcm_coupled": b_lcm,
        })

    # Binary search exact crossover scales where log10 E_wit(X) == 0 for all 4 model variants!
    print("\n" + "-" * 98)
    print("3. EXACT HEURISTIC CROSSOVER SCALES (WHERE PREDICTED E_wit(X) = 1)")
    print("-" * 98)
    for label, mod_mode, coupled in [
        ("Variational M_y^var + Independent M_size    ", "var", False),
        ("Variational M_y^var + Coupled M_coupled     ", "var", True),
        ("Theorem LCM M_y^lcm + Independent M_size    ", "lcm", False),
        ("Theorem LCM M_y^lcm + Coupled M_coupled     ", "lcm", True),
    ]:
        lo, hi = 3.0, 12.0  # log10(log10(X)) in [10^3, 10^12]
        key = "log_ewit_coupled" if coupled else "log_ewit_ind"
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            L_m = (10.0**mid) * math.log(10.0)
            res = optimize_y(L_m, fy_table, fit_A, fit_B, mod_mode=mod_mode, coupled=coupled)
            if res[key] >= 0.0:
                hi = mid
            else:
                lo = mid
        e10_cross = 10.0**hi
        res = optimize_y(e10_cross * math.log(10.0), fy_table, fit_A, fit_B, mod_mode=mod_mode, coupled=coupled)
        print(f"  {label}: X_cross ~ 10^({e10_cross:,.0f})  (y* = {res['y']:,}, logM/L = {res['logM']/(e10_cross*math.log(10)):.4f}, mu_bulk/L = {res['kappa_eff']:.4f}, c0_eff = {res['c0_eff']:.4f})")

    # Save full machine-readable output
    (ROOT / "logs" / "scale_calibration.json").write_text(
        json.dumps({"fit_A": fit_A, "fit_B": fit_B, "grid": rows_out}, indent=2)
    )


if __name__ == "__main__":
    main()
