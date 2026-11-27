#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <gmp.h>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using u64 = uint64_t;
using u32 = uint32_t;
using u16 = uint16_t;
using u8  = uint8_t;
using u128 = __uint128_t;

// Strictly single-threaded (1 CPU core, no GPU) bulk-first descent engine.
static std::vector<int> all_primes;

static void init_primes(int limit) {
    std::vector<u8> comp(limit + 1, 0);
    for (int i = 2; i <= limit; ++i) {
        if (!comp[i]) {
            all_primes.push_back(i);
            if ((int64_t)i * i <= limit)
                for (int j = i * i; j <= limit; j += i) comp[j] = 1;
        }
    }
}

static inline u64 mul_mod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }

static u64 pow_mod(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) {
        if (e & 1) r = mul_mod(r, a, m);
        a = mul_mod(a, a, m);
        e >>= 1;
    }
    return r;
}

static bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    static const u64 sm[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (u64 p : sm) { if (n == p) return true; if (n % p == 0) return false; }
    u64 d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool c = true;
        for (int r = 1; r < s; ++r) {
            x = mul_mod(x, x, n);
            if (x == n - 1) { c = false; break; }
        }
        if (c) return false;
    }
    return true;
}

static u64 pollard_u64(u64 n) {
    if ((n & 1) == 0) return 2;
    for (u64 c = 1; c < 128; ++c) {
        u64 x = 2, y = 2, d = 1;
        while (d == 1) {
            x = (mul_mod(x, x, n) + c) % n;
            y = (mul_mod(y, y, n) + c) % n;
            y = (mul_mod(y, y, n) + c) % n;
            u64 diff = x > y ? x - y : y - x;
            d = std::gcd(diff, n);
        }
        if (d != n) return d;
    }
    return 1;
}

static void factor_u64(u64 n, std::vector<u64> &out) {
    if (n <= 1) return;
    if (is_prime_u64(n)) { out.push_back(n); return; }
    u64 d = pollard_u64(n);
    if (d <= 1 || d == n) { out.push_back(n); return; }
    factor_u64(d, out);
    factor_u64(n / d, out);
}

static void pollard_mpz(mpz_t res, const mpz_t n) {
    if (mpz_even_p(n)) { mpz_set_ui(res, 2); return; }
    mpz_t x, y, d, q, ys, tmp;
    mpz_inits(x, y, d, q, ys, tmp, nullptr);
    for (unsigned long c = 1; c < 64; ++c) {
        mpz_set_ui(x, 2); mpz_set_ui(y, 2); mpz_set_ui(d, 1);
        unsigned long m = 128, r = 1;
        while (mpz_cmp_ui(d, 1) == 0) {
            mpz_set(x, y);
            for (unsigned long i = 0; i < r; ++i) {
                mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            }
            unsigned long k = 0;
            while (k < r && mpz_cmp_ui(d, 1) == 0) {
                mpz_set(ys, y); mpz_set_ui(q, 1);
                unsigned long lim = std::min(m, r - k);
                for (unsigned long i = 0; i < lim; ++i) {
                    mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
                    mpz_sub(tmp, x, y); mpz_abs(tmp, tmp);
                    mpz_mul(q, q, tmp); mpz_mod(q, q, n);
                }
                mpz_gcd(d, q, n);
                k += m;
            }
            r <<= 1;
        }
        if (mpz_cmp(d, n) == 0) {
            do {
                mpz_mul(ys, ys, ys); mpz_add_ui(ys, ys, c); mpz_mod(ys, ys, n);
                mpz_sub(tmp, x, ys); mpz_abs(tmp, tmp);
                mpz_gcd(d, tmp, n);
            } while (mpz_cmp_ui(d, 1) == 0);
        }
        if (mpz_cmp(d, n) != 0) {
            mpz_set(res, d);
            mpz_clears(x, y, d, q, ys, tmp, nullptr);
            return;
        }
    }
    mpz_set_ui(res, 1);
    mpz_clears(x, y, d, q, ys, tmp, nullptr);
}

static int tau_cofactor_mpz(const mpz_t m_in) {
    if (mpz_cmp_ui(m_in, 1) == 0) return 1;
    if (mpz_fits_ulong_p(m_in)) {
        u64 val = mpz_get_ui(m_in);
        if (is_prime_u64(val)) return 2;
        std::vector<u64> f;
        factor_u64(val, f);
        std::sort(f.begin(), f.end());
        int t = 1;
        for (size_t i = 0; i < f.size(); ) {
            size_t j = i;
            while (j < f.size() && f[j] == f[i]) ++j;
            t *= (int)(j - i + 1);
            i = j;
        }
        return t;
    }
    if (mpz_probab_prime_p(m_in, 15) > 0) return 2;
    std::vector<std::string> primes_str;
    std::vector<mpz_t*> stk;
    mpz_t *root = new mpz_t[1];
    mpz_init_set(*root, m_in);
    stk.push_back(root);
    while (!stk.empty()) {
        mpz_t *cur = stk.back(); stk.pop_back();
        if (mpz_cmp_ui(*cur, 1) == 0) { mpz_clear(*cur); delete[] cur; continue; }
        if (mpz_fits_ulong_p(*cur)) {
            std::vector<u64> f;
            factor_u64(mpz_get_ui(*cur), f);
            for (u64 x : f) primes_str.push_back(std::to_string(x));
            mpz_clear(*cur); delete[] cur;
            continue;
        }
        if (mpz_probab_prime_p(*cur, 15) > 0) {
            char *s = mpz_get_str(nullptr, 10, *cur);
            primes_str.emplace_back(s); free(s);
            mpz_clear(*cur); delete[] cur;
            continue;
        }
        mpz_t *d = new mpz_t[1]; mpz_init(*d);
        pollard_mpz(*d, *cur);
        mpz_t *q = new mpz_t[1]; mpz_init(*q);
        mpz_divexact(*q, *cur, *d);
        mpz_clear(*cur); delete[] cur;
        stk.push_back(d); stk.push_back(q);
    }
    std::sort(primes_str.begin(), primes_str.end());
    int t = 1;
    for (size_t i = 0; i < primes_str.size(); ) {
        size_t j = i;
        while (j < primes_str.size() && primes_str[j] == primes_str[i]) ++j;
        t *= (int)(j - i + 1);
        i = j;
    }
    return t;
}

struct ExactResult {
    int N_tot = 999;
    int N_bulk = 999;
    int K14_pass = 0;
    int E_max = 999999;
    int max_fail_k = 0;
    bool aborted = false;
};

// Ultra-fast Stage 2/3 evaluator:
// Uses 65521 sieve + MR + square test to avoid factoring guaranteed-fail or guaranteed-pass shifts
// unless the candidate is promising (within abort_N or abort_bulk or high K14)!
struct FastEvaluator {
    int K_eval;
    int B_sieve;
    double logB;
    mpz_t *rem;
    std::vector<int> tau_sm;
    std::vector<int> k14_list;
    std::vector<u8> is_k14;

    FastEvaluator(int K_eval_, int B_sieve_, const std::vector<int> &k14_)
        : K_eval(K_eval_), B_sieve(B_sieve_), logB(std::log((double)B_sieve_)),
          tau_sm(K_eval_ + 1), k14_list(k14_), is_k14(K_eval_ + 1, 0) {
        rem = new mpz_t[K_eval + 1];
        for (int k = 0; k <= K_eval; ++k) mpz_init(rem[k]);
        for (int k : k14_list) if (k <= K_eval) is_k14[k] = 1;
    }
    ~FastEvaluator() {
        for (int k = 0; k <= K_eval; ++k) mpz_clear(rem[k]);
        delete[] rem;
    }

    // Fast lower-bound + exact check: aborts early if guaranteed failures exceed thresholds
    // unless force_exact is true!
    ExactResult evaluate(const mpz_t n, int max_N_keep, int max_bulk_keep, int min_k14_keep, bool force_exact = false) {
        ExactResult res;
        res.N_tot = 0; res.N_bulk = 0; res.K14_pass = 0; res.E_max = -999; res.max_fail_k = 0;

        for (int k = 1; k <= K_eval; ++k) {
            tau_sm[k] = 1;
            mpz_sub_ui(rem[k], n, k);
        }
        // Sieve primes <= B_sieve: super fast because for p > K_eval, ~98% skip immediately!
        for (int p : all_primes) {
            if (p > B_sieve) break;
            int r = (int)mpz_fdiv_ui(n, p);
            int k0 = (r == 0) ? p : r;
            if (k0 > K_eval) continue;
            for (int k = k0; k <= K_eval; k += p) {
                int e = 0;
                while (mpz_divisible_ui_p(rem[k], p)) {
                    mpz_divexact_ui(rem[k], rem[k], p);
                    ++e;
                }
                if (e) tau_sm[k] *= (e + 1);
            }
        }

        // Pass 1: quick MR & guaranteed bounds (ZERO Pollard-rho!)
        int guar_tot = 0, guar_bulk = 0, poss_k14 = 0;
        std::vector<int> need_factor;
        need_factor.reserve(40);
        std::vector<int> guar_fail_shifts;
        guar_fail_shifts.reserve(40);

        for (int k = 1; k <= K_eval; ++k) {
            bool k14 = is_k14[k];
            if (mpz_cmp_ui(rem[k], 1) == 0) {
                int ft = tau_sm[k];
                if (ft > k + 2) {
                    guar_tot++;
                    if (!k14) guar_bulk++;
                    if (ft - k > res.E_max) res.E_max = ft - k;
                    if (k > res.max_fail_k) res.max_fail_k = k;
                } else if (k14) {
                    poss_k14++;
                }
                continue;
            }
            double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
            int max_w = (int)std::floor(log_r / logB);
            if (max_w < 1) max_w = 1;
            int up_tau = tau_sm[k] * (1 << std::min(max_w, 20));
            if (up_tau <= k + 2 && !k14) continue; // 100% guaranteed pass!

            // Check if tau_sm[k] * 2 already fails (even if prime!)
            if (tau_sm[k] * 2 > k + 2) {
                guar_tot++;
                if (!k14) guar_bulk++;
                guar_fail_shifts.push_back(k);
                continue;
            }

            // Fast primality test
            bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 10) > 0);
            if (is_p) {
                // tau = 2 * tau_sm[k] <= k + 2 => PASS!
                if (k14) poss_k14++;
                continue;
            }
            // Composite with all prime factors > B_sieve!
            // If 4 * tau_sm[k] > k + 2 and not a perfect square => GUARANTEED FAIL!
            if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
                guar_tot++;
                if (!k14) guar_bulk++;
                guar_fail_shifts.push_back(k);
                continue;
            }
            // Ambiguous: need factorization!
            need_factor.push_back(k);
            if (k14) poss_k14++; // could only happen if perfect square and 3*tau_sm <= k+2
        }

        if (!force_exact) {
            bool keep = (guar_tot <= max_N_keep) ||
                        (guar_bulk <= max_bulk_keep) ||
                        (poss_k14 >= min_k14_keep && guar_bulk <= max_bulk_keep + 14);
            if (!keep) {
                res.N_tot = guar_tot;
                res.N_bulk = guar_bulk;
                res.K14_pass = poss_k14;
                res.aborted = true;
                return res;
            }
        }

        // Pass 2: factor ambiguous shifts
        res.N_tot = guar_tot;
        res.N_bulk = guar_bulk;
        res.K14_pass = 0;
        // Recompute exact K14_pass cleanly
        for (int k : k14_list) {
            if (k > K_eval) continue;
            // handled below if in need_factor; check if already decided
        }
        int exact_k14 = poss_k14;
        for (int k : need_factor) {
            int tc = tau_cofactor_mpz(rem[k]);
            int ft = tau_sm[k] * tc;
            if (ft > k + 2) {
                res.N_tot++;
                if (!is_k14[k]) res.N_bulk++;
                else exact_k14--;
                if (ft - k > res.E_max) res.E_max = ft - k;
                if (k > res.max_fail_k) res.max_fail_k = k;
            }
        }
        res.K14_pass = exact_k14;

        // If genuinely interesting, also factor guar_fail_shifts to get exact E_max and max_fail_k!
        if (force_exact || res.N_tot <= max_N_keep || res.N_bulk <= max_bulk_keep ||
            (res.K14_pass >= min_k14_keep && res.N_bulk <= max_bulk_keep + 12)) {
            for (int k : guar_fail_shifts) {
                int tc = tau_cofactor_mpz(rem[k]);
                int ft = tau_sm[k] * tc;
                if (ft - k > res.E_max) res.E_max = ft - k;
                if (k > res.max_fail_k) res.max_fail_k = k;
            }
        }
        return res;
    }
};

struct HitEntry {
    int p;
    u32 offset;     // current t-offset within segment
    u8 kind;        // 0 = K14 bit, 1 = Group1 (32 tier-2 bulk) bit, 2 = Group2 weight
    u8 idx_or_w;    // bit index (0..13 or 0..31) or weight (1..255)
};

// Better memory layout for fast L1/L2 sieving:
// Group hits by prime p! For each prime p in (y, P_sieve] coprime to M:
// We store the prime p and a compact list of (t_rem_mod_p, kind, param)
// Actually, even faster: flatten into three tiny lists (K14, G1, G2),
// or per-entry (p, next_pos, mask/weight)!
struct SieveOp14 { int p; u32 pos; u16 mask; };
struct SieveOpG1 { int p; u32 pos; u32 mask; };
struct SieveOpG2 { int p; u32 pos; u16 weight; };

struct LatticeSpec {
    std::string name;
    std::string R_str;
    std::string M_str;
    int y_max;
    bool is_120_branch;
    u64 t_start;
    u64 num_t;
    int P_sieve_k14;
    int P_sieve_bulk;
};

static int v_p_u64(u64 x, int p) {
    if (x == 0) return 99;
    int c = 0;
    while (x % p == 0) { x /= p; ++c; }
    return c;
}

static void run_lattice(const LatticeSpec &spec, std::ofstream &log_out) {
    auto t0_wall = std::chrono::steady_clock::now();
    mpz_t R, M, cand;
    mpz_inits(R, M, cand, nullptr);
    mpz_set_str(R, spec.R_str.c_str(), 10);
    mpz_set_str(M, spec.M_str.c_str(), 10);

    std::vector<int> k14 = spec.is_120_branch
        ? std::vector<int>{1,2,3,4,5,6,8,9,10,12,18,20,24,120}
        : std::vector<int>{1,2,3,4,5,6,8,9,10,12,16,18,20,24};
    std::vector<u8> in_k14(801, 0);
    for (int k : k14) in_k14[k] = 1;

    // Estimate local smooth tau_M(k) for k in [1, 700] to classify Group 1 (top 32 bulk) and Group 2 (next ~180 bulk)
    mpz_t gtmp; mpz_init(gtmp);
    struct ShiftInfo { int k; double h; int tauM; double delta_p; };
    std::vector<ShiftInfo> bulk_shifts;

    // Approximate L for weighting
    mpz_mul_ui(cand, M, spec.t_start + spec.num_t / 2);
    mpz_add(cand, cand, R);
    double L_est = mpz_sizeinbase(cand, 2) * std::log(2.0);
    double mu_rough = std::log((L_est / std::log((double)spec.y_max)) * 0.56146);

    for (int k = 1; k <= 700; ++k) {
        if (in_k14[k]) continue;
        // Exact smooth divisor part guaranteed by M | (n - R): gcd(R - k, M)
        mpz_sub_ui(gtmp, R, k);
        mpz_gcd(gtmp, gtmp, M);
        u64 g_val = mpz_get_ui(gtmp);
        int tM = 1;
        for (int p : all_primes) {
            if (p > spec.y_max + 20) break;
            if (g_val % p == 0) {
                int e = 0;
                while (g_val % p == 0) { g_val /= p; ++e; }
                tM *= (e + 1);
            }
        }
        double h = std::log2((double)(k + 2) / (double)tM);
        // Poisson failure probability delta when tau doubles (w_need drops by 1):
        // w_need = floor(h) + 1. P(1 + Pois(mu) >= w_need) - P(1 + Pois(mu) >= w_need + 1) ~ P(Pois(mu) == w_need - 1)
        int w_need = (int)std::floor(h) + 1;
        // Rough approximation of P(omega_rough >= w_need) jump when a prime divides u_k:
        double p_hit = std::exp(-mu_rough) * std::pow(mu_rough, std::max(0, w_need - 2)) / std::tgamma((double)std::max(1, w_need - 1));
        bulk_shifts.push_back({k, h, tM, p_hit});
    }
    mpz_clear(gtmp);

    // Sort bulk shifts by headroom h ascending (tightest first!)
    std::sort(bulk_shifts.begin(), bulk_shifts.end(), [](const ShiftInfo &a, const ShiftInfo &b) {
        return a.h < b.h;
    });

    std::vector<int> g1_shifts; // top 32 tightest bulk shifts -> exact 2-hit bitmasks!
    std::vector<std::pair<int, u16>> g2_shifts; // next ~160 bulk shifts -> weighted linear score
    for (size_t i = 0; i < bulk_shifts.size(); ++i) {
        if (i < 32) {
            g1_shifts.push_back(bulk_shifts[i].k);
        } else if (bulk_shifts[i].h <= 5.2 && g2_shifts.size() < 160) {
            int w = (int)std::round(100.0 * bulk_shifts[i].delta_p);
            if (w < 3) w = 3;
            if (w > 60) w = 60;
            g2_shifts.push_back({bulk_shifts[i].k, (u16)w});
        }
    }

    // Build incremental sieve operations for all primes p <= max(P_sieve_k14, P_sieve_bulk) not dividing M!
    std::vector<SieveOp14> ops14;
    std::vector<SieveOpG1> opsG1;
    std::vector<SieveOpG2> opsG2;
    int P_max = std::max(spec.P_sieve_k14, spec.P_sieve_bulk);

    for (int p : all_primes) {
        if (p > P_max) break;
        u64 Mp = mpz_fdiv_ui(M, p);
        if (Mp == 0) continue; // p divides M, already handled locally!
        u64 Rp = mpz_fdiv_ui(R, p);
        u64 invM = pow_mod(Mp, p - 2, p);
        u64 t0p = spec.t_start % p;

        // Deduplicate hits at the SAME residue mod p by combining masks/weights!
        if (p <= spec.P_sieve_k14) {
            std::vector<std::pair<u32, u16>> tmp14;
            for (int j = 0; j < (int)k14.size(); ++j) {
                int k = k14[j];
                u64 rhs = ((u64)(k % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmp14.push_back({off, (u16)(1u << j)});
            }
            std::sort(tmp14.begin(), tmp14.end());
            for (auto &[off, mask] : tmp14) {
                if (!ops14.empty() && ops14.back().p == p && ops14.back().pos == off)
                    ops14.back().mask |= mask;
                else
                    ops14.push_back({p, off, mask});
            }
        }
        if (p <= spec.P_sieve_bulk) {
            std::vector<std::pair<u32, u32>> tmpG1;
            for (int j = 0; j < (int)g1_shifts.size(); ++j) {
                int k = g1_shifts[j];
                u64 rhs = ((u64)(k % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmpG1.push_back({off, (u32)(1u << j)});
            }
            std::sort(tmpG1.begin(), tmpG1.end());
            for (auto &[off, mask] : tmpG1) {
                if (!opsG1.empty() && opsG1.back().p == p && opsG1.back().pos == off)
                    opsG1.back().mask |= mask;
                else
                    opsG1.push_back({p, off, mask});
            }

            std::vector<std::pair<u32, u16>> tmpG2;
            for (auto &[k, w] : g2_shifts) {
                u64 rhs = ((u64)(k % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmpG2.push_back({off, w});
            }
            std::sort(tmpG2.begin(), tmpG2.end());
            for (auto &[off, w] : tmpG2) {
                if (!opsG2.empty() && opsG2.back().p == p && opsG2.back().pos == off)
                    opsG2.back().weight += w;
                else
                    opsG2.push_back({p, off, w});
            }
        }
    }

    static constexpr u32 SEG = 131072; // 128K -> arrays fit completely in L2 cache (~1.5 MB total)!
    std::vector<u16> k14_mask(SEG);
    std::vector<u32> g1_seen(SEG), g1_dead(SEG);
    std::vector<u16> g2_score(SEG);

    FastEvaluator eval(1500, 65521, k14);

    // Track 4 Pareto frontiers!
    int best_N = 999, best_E = 999999, best_bulk = 999, best_k14 = 0;
    int best_bridge_N = 999; // best N with K14 >= 8
    int best_k14_at_lowN = 0;
    u64 screened = 0, exact_evals = 0, d14_zero_cnt = 0;

    // Adaptive thresholds (auto-calibrated after segment 0!)
    int thr_tot = 1500, thr_bulk = 1200, thr_bridge = 1600;
    bool calibrated = false;

    std::cout << "\n======================================================================\n";
    std::cout << "LATTICE: " << spec.name << " | num_t=" << spec.num_t
              << " | L~" << std::fixed << std::setprecision(2) << L_est
              << " | ops14=" << ops14.size() << " opsG1=" << opsG1.size() << " opsG2=" << opsG2.size() << "\n";
    std::cout << "======================================================================\n" << std::flush;
    log_out << "\n=== LATTICE: " << spec.name << " (num_t=" << spec.num_t << ", L~" << L_est << ") ===\n";

    for (u64 seg_off = 0; seg_off < spec.num_t; seg_off += SEG) {
        u32 len = (u32)std::min<u64>(SEG, spec.num_t - seg_off);
        std::fill(k14_mask.begin(), k14_mask.begin() + len, 0);
        std::fill(g1_seen.begin(),  g1_seen.begin()  + len, 0);
        std::fill(g1_dead.begin(),  g1_dead.begin()  + len, 0);
        std::fill(g2_score.begin(), g2_score.begin() + len, 0);

        for (auto &op : ops14) {
            u32 pos = op.pos;
            int p = op.p;
            u16 m = op.mask;
            while (pos < len) {
                k14_mask[pos] |= m;
                pos += p;
            }
            op.pos = pos - len;
        }
        for (auto &op : opsG1) {
            u32 pos = op.pos;
            int p = op.p;
            u32 m = op.mask;
            while (pos < len) {
                g1_dead[pos] |= (g1_seen[pos] & m);
                g1_seen[pos] |= m;
                pos += p;
            }
            op.pos = pos - len;
        }
        for (auto &op : opsG2) {
            u32 pos = op.pos;
            int p = op.p;
            u16 w = op.weight;
            while (pos < len) {
                g2_score[pos] += w;
                pos += p;
            }
            op.pos = pos - len;
        }

        // Calibrate thresholds on segment 0 to select top ~0.008% (~10 candidates per 131K segment => ~8000 per 10^8!)
        if (!calibrated) {
            std::vector<int> v_tot(len), v_bulk(len), v_br;
            v_br.reserve(len / 20);
            for (u32 i = 0; i < len; ++i) {
                int d14 = __builtin_popcount((unsigned)k14_mask[i]);
                int d2  = __builtin_popcount(g1_dead[i]);
                int s1  = __builtin_popcount(g1_seen[i] & ~g1_dead[i]);
                int sb  = 92 * d2 + 42 * s1 + (int)g2_score[i];
                int st  = 32 * d14 + sb;
                v_tot[i] = st;
                v_bulk[i] = sb;
                if (d14 <= 2) v_br.push_back(sb);
            }
            std::sort(v_tot.begin(), v_tot.end());
            std::sort(v_bulk.begin(), v_bulk.end());
            std::sort(v_br.begin(), v_br.end());
            thr_tot  = v_tot[std::max<size_t>(1, len / 15000)];  // ~8 per segment
            thr_bulk = v_bulk[std::max<size_t>(1, len / 25000)]; // ~5 per segment
            thr_bridge = v_br.empty() ? 0 : v_br[std::min(v_br.size() - 1, std::max<size_t>(1, v_br.size() / 400))];
            calibrated = true;
            std::cout << "  Calibrated thresholds: thr_tot=" << thr_tot
                      << ", thr_bulk=" << thr_bulk
                      << ", thr_bridge(d14<=2)=" << thr_bridge
                      << " (seg0 d14<=2 count=" << v_br.size() << ")\n" << std::flush;
        }

        for (u32 i = 0; i < len; ++i) {
            int d14 = __builtin_popcount((unsigned)k14_mask[i]);
            int d2  = __builtin_popcount(g1_dead[i]);
            int s1  = __builtin_popcount(g1_seen[i] & ~g1_dead[i]);
            int sb  = 92 * d2 + 42 * s1 + (int)g2_score[i];
            int st  = 32 * d14 + sb;

            bool take_tot = (st <= thr_tot);
            bool take_bulk = (sb <= thr_bulk);
            bool take_bridge = (d14 <= 2 && sb <= thr_bridge);
            bool take_d14_0 = (d14 == 0);
            if (take_d14_0) d14_zero_cnt++;

            if (!(take_tot || take_bulk || take_bridge || take_d14_0)) continue;

            screened++;
            u64 t_val = spec.t_start + seg_off + i;
            mpz_mul_ui(cand, M, t_val);
            mpz_add(cand, cand, R);

            int max_N_k = std::min(24, best_N + 2);
            int max_B_k = std::min(14, best_bulk + 2);
            int min_K_k = std::max(8, best_k14 - 1);
            auto r = eval.evaluate(cand, max_N_k, max_B_k, min_K_k, take_d14_0);
            if (!r.aborted) exact_evals++;

            bool is_record = false;
            std::string tag;
            if (!r.aborted) {
                if (r.N_tot == 0) { is_record = true; tag += " ***WITNESS***"; }
                if (r.N_tot < best_N) { best_N = r.N_tot; is_record = true; tag += " NEW_N"; }
                if (r.N_bulk < best_bulk) { best_bulk = r.N_bulk; is_record = true; tag += " NEW_BULK"; }
                if (r.E_max < best_E && r.E_max > 0) { best_E = r.E_max; is_record = true; tag += " NEW_E"; }
                if (r.K14_pass > best_k14) { best_k14 = r.K14_pass; is_record = true; tag += " NEW_K14"; }
                if (r.K14_pass >= 8 && r.N_tot < best_bridge_N) {
                    best_bridge_N = r.N_tot; is_record = true; tag += " NEW_BRIDGE";
                }
                if (r.N_tot <= 21 || r.N_bulk <= 10 || (r.K14_pass >= 9 && r.N_tot <= 28) || (r.K14_pass >= 11)) {
                    is_record = true;
                }
            }
            if (is_record) {
                char *ns = mpz_get_str(nullptr, 10, cand);
                std::cout << "  HIT t=" << t_val << " n=" << ns
                          << " | N=" << r.N_tot << " bulk=" << r.N_bulk
                          << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                          << " max_k=" << r.max_fail_k
                          << " [d14=" << d14 << " sb=" << sb << "]" << tag << "\n" << std::flush;
                log_out << "HIT t=" << t_val << " n=" << ns
                        << " N=" << r.N_tot << " bulk=" << r.N_bulk
                        << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                        << " max_k=" << r.max_fail_k
                        << " d14=" << d14 << " sb=" << sb << tag << "\n";
                log_out.flush();
                free(ns);
            }
        }
    }

    auto t1_wall = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1_wall - t0_wall).count();
    std::cout << "  DONE " << spec.name << " in " << std::setprecision(1) << sec << "s"
              << " (" << (spec.num_t / 1e6 / sec) << "M t/s)"
              << " | screened=" << screened << " exact=" << exact_evals << " d14==0:" << d14_zero_cnt
              << " | BEST: N=" << best_N << " bulk=" << best_bulk
              << " K14=" << best_k14 << "/14 E=" << best_E << " bridge(K14>=8)N=" << best_bridge_N << "\n" << std::flush;
    log_out << "DONE " << spec.name << " sec=" << sec
            << " screened=" << screened << " exact=" << exact_evals << " d14_0=" << d14_zero_cnt
            << " best_N=" << best_N << " best_bulk=" << best_bulk
            << " best_K14=" << best_k14 << " best_E=" << best_E << " best_bridge_N=" << best_bridge_N << "\n";
    log_out.flush();
    mpz_clears(R, M, cand, nullptr);
}

int main() {
    init_primes(65536);

    // Build 120-branch lift through 37
    mpz_t M120, R120;
    mpz_inits(M120, R120, nullptr);
    mpz_set_ui(R120, 658377720ULL);
    mpz_set_ui(M120, 864864000ULL);
    u64 extra_facs[] = {7, 17, 19, 23, 29, 31, 37};
    for (u64 q : extra_facs) {
        if (q == 7) {
            u64 r7 = mpz_fdiv_ui(R120, 49) / 7, m7 = mpz_fdiv_ui(M120, 49) / 7;
            u64 k = ((7 - r7) % 7) * pow_mod(m7, 5, 7) % 7;
            mpz_addmul_ui(R120, M120, k); mpz_mul_ui(M120, M120, 7);
        } else {
            u64 rq = mpz_fdiv_ui(R120, q), mq = mpz_fdiv_ui(M120, q);
            u64 k = ((q - rq) % q) * pow_mod(mq, q - 2, q) % q;
            mpz_addmul_ui(R120, M120, k); mpz_mul_ui(M120, M120, q);
        }
    }
    char *r120_s = mpz_get_str(nullptr, 10, R120);
    char *m120_s = mpz_get_str(nullptr, 10, M120);

    // Local-repair CRT around n*: lift M37_64 by 41*47*61 (killing 3 of n*'s worst bulk primes!)
    // M_rep = 74801040398884800 * 41 * 47 * 61 = 8,792,637,895,767,711,585,600 (~8.79e21)
    mpz_t Mrep; mpz_init_set_str(Mrep, "74801040398884800", 10);
    mpz_mul_ui(Mrep, Mrep, 41ULL * 47ULL * 61ULL);
    char *mrep_s = mpz_get_str(nullptr, 10, Mrep);

    std::ofstream log_out("research/second/descent/bulk_descent_run1.log");

    // 6 distinct regions > 10^22, strictly 1 CPU thread, total runtime ~2-3 minutes!
    std::vector<LatticeSpec> specs = {
        // 1. M37_64 in [1e22, 1.5e24] (20M points, optimal 2^6 alignment, lowest L!)
        {"M37_64 [1e22, 1.5e24]",    "0", "74801040398884800",     37, false, 133688ULL,  20000000ULL, 4096, 2048},
        // 2. M37_32 in [1e22, 1.1e24] (30M points, exact lattice of n* extended 15x!)
        {"M37_32 [1e22, 1.1e24]",    "0", "37400520199442400",     37, false, 267376ULL,  30000000ULL, 4096, 2048},
        // 3. M31_64 in [1e22, 5.0e22] (20M points ALL below 5e22 — ultra-low log n!)
        {"M31_64 [1e22, 5.0e22]",    "0", "2021649740510400",      31, false, 4946455ULL, 20000000ULL, 4096, 2048},
        // 4. M41_64 in [1e22, 4.6e25] (15M points, 41 aligned at 0!)
        {"M41_64 [1e22, 4.6e25]",    "0", "3066842656354276800",   41, false, 3261ULL,    15000000ULL, 4096, 2048},
        // 5. 120-br lift37 in [1e22, 2.2e24] (15M points, testing 120-branch under bulk-first!)
        {"120-br_37 [1e22, 2.2e24]", r120_s, m120_s,               37, true,  66838ULL,   15000000ULL, 4096, 2048},
        // 6. Local-repair CRT around n* (M37_64 * 41 * 47 * 61, 5M points in [1.7e22, 4.4e28])
        {"Repair_n* (64*41*47*61)",  "0", mrep_s,                  37, false, 2ULL,       5000000ULL,  4096, 2048},
    };

    for (const auto &sp : specs) run_lattice(sp, log_out);

    free(r120_s); free(m120_s); free(mrep_s);
    mpz_clears(M120, R120, Mrep, nullptr);
    return 0;
}
