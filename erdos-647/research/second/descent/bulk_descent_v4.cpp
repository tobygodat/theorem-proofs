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

// Strictly single-threaded (1 CPU core, no GPU) precision bulk-first descent engine (v4).
// Focuses 120M points strictly in the lowest-log(n) zone [1e22, 3e23] across:
//   - All 8 zero-penalty 16-branch CRT templates: r2 in {0,16} mod 32, r5 in {0,20} mod 25, r7 in {0,35} mod 49
//     (keeping 0 mod 27 and 0 mod 11*13*17*19*23*29*31*37),
//   - Top 24 lowest-risk non-zero (r31, r37) templates (with r2 in {0,16}) strictly inside [1e22, 1e23],
// using Two-Phase Stage 2 (ultra-fast K=300/B=16384 pre-filter -> full K=2000/B=65521 exact evaluation).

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
    bool exact_E = false;
    bool aborted = false;
};

struct TwoPhaseEvaluator {
    int K_fast, B_fast;
    int K_full, B_full;
    double logB_fast, logB_full;
    mpz_t *rem;
    std::vector<int> tau_sm;
    std::vector<int> k14_list;
    std::vector<u8> is_k14;

    TwoPhaseEvaluator(int Kf, int Bf, int Kfull, int Bfull, const std::vector<int> &k14_)
        : K_fast(Kf), B_fast(Bf), K_full(Kfull), B_full(Bfull),
          logB_fast(std::log((double)Bf)), logB_full(std::log((double)Bfull)),
          tau_sm(Kfull + 1), k14_list(k14_), is_k14(Kfull + 1, 0) {
        rem = new mpz_t[Kfull + 1];
        for (int k = 0; k <= Kfull; ++k) mpz_init(rem[k]);
        for (int k : k14_list) if (k <= Kfull) is_k14[k] = 1;
    }
    ~TwoPhaseEvaluator() {
        for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
        delete[] rem;
    }

    ExactResult evaluate(const mpz_t n, int max_N_keep, int max_bulk_keep, int min_k14_keep, bool force_exact = false) {
        ExactResult res;
        res.N_tot = 0; res.N_bulk = 0; res.K14_pass = 0; res.E_max = -999; res.max_fail_k = 0;

        // PHASE A: Ultra-fast K_fast=300, B_fast=16384 guaranteed-failure filter (~30 us!)
        if (!force_exact) {
            for (int k = 1; k <= K_fast; ++k) {
                tau_sm[k] = 1;
                mpz_sub_ui(rem[k], n, k);
            }
            for (int p : all_primes) {
                if (p > B_fast) break;
                int r = (int)mpz_fdiv_ui(n, p);
                int k0 = (r == 0) ? p : r;
                if (k0 > K_fast) continue;
                for (int k = k0; k <= K_fast; k += p) {
                    int e = 0;
                    while (mpz_divisible_ui_p(rem[k], p)) {
                        mpz_divexact_ui(rem[k], rem[k], p);
                        ++e;
                    }
                    if (e) tau_sm[k] *= (e + 1);
                }
            }
            int gt = 0, gb = 0, pk14 = 0;
            for (int k = 1; k <= K_fast; ++k) {
                bool k14 = is_k14[k];
                if (mpz_cmp_ui(rem[k], 1) == 0) {
                    if (tau_sm[k] > k + 2) { gt++; if (!k14) gb++; }
                    else if (k14) pk14++;
                    continue;
                }
                if (tau_sm[k] * 2 > k + 2) { gt++; if (!k14) gb++; continue; }
                // Quick check: if 4*tau_sm <= k+2 and not k14, skip MR in Phase A!
                if (tau_sm[k] * 4 <= k + 2 && !k14) continue;
                bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 6) > 0);
                if (is_p) { if (k14) pk14++; continue; }
                if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) { gt++; if (!k14) gb++; continue; }
                if (k14) pk14++;
            }
            bool keep = (gt <= max_N_keep) ||
                        (gb <= max_bulk_keep) ||
                        (pk14 >= min_k14_keep && gt <= max_N_keep + 10);
            if (!keep) {
                res.N_tot = gt; res.N_bulk = gb; res.K14_pass = pk14; res.aborted = true;
                return res;
            }
        }

        // PHASE B: Full exact K_full=2000, B_full=65521 evaluation!
        for (int k = 1; k <= K_full; ++k) {
            tau_sm[k] = 1;
            mpz_sub_ui(rem[k], n, k);
        }
        for (int p : all_primes) {
            if (p > B_full) break;
            int r = (int)mpz_fdiv_ui(n, p);
            int k0 = (r == 0) ? p : r;
            if (k0 > K_full) continue;
            for (int k = k0; k <= K_full; k += p) {
                int e = 0;
                while (mpz_divisible_ui_p(rem[k], p)) {
                    mpz_divexact_ui(rem[k], rem[k], p);
                    ++e;
                }
                if (e) tau_sm[k] *= (e + 1);
            }
        }

        int guar_tot = 0, guar_bulk = 0, poss_k14 = 0;
        std::vector<int> need_factor, guar_fail_shifts;
        need_factor.reserve(40); guar_fail_shifts.reserve(40);

        for (int k = 1; k <= K_full; ++k) {
            bool k14 = is_k14[k];
            if (mpz_cmp_ui(rem[k], 1) == 0) {
                int ft = tau_sm[k];
                if (ft > k + 2) {
                    guar_tot++; if (!k14) guar_bulk++;
                    if (ft - k > res.E_max) res.E_max = ft - k;
                    if (k > res.max_fail_k) res.max_fail_k = k;
                } else if (k14) poss_k14++;
                continue;
            }
            double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
            int max_w = std::max(1, (int)std::floor(log_r / logB_full));
            int up_tau = tau_sm[k] * (1 << std::min(max_w, 20));
            if (up_tau <= k + 2 && !k14) continue;

            if (tau_sm[k] * 2 > k + 2) {
                guar_tot++; if (!k14) guar_bulk++;
                guar_fail_shifts.push_back(k);
                continue;
            }
            bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 10) > 0);
            if (is_p) { if (k14) poss_k14++; continue; }
            if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
                guar_tot++; if (!k14) guar_bulk++;
                guar_fail_shifts.push_back(k);
                continue;
            }
            need_factor.push_back(k);
            if (k14) poss_k14++;
        }

        if (!force_exact) {
            bool keep = (guar_tot <= max_N_keep) ||
                        (guar_bulk <= max_bulk_keep) ||
                        (poss_k14 >= min_k14_keep && guar_tot <= max_N_keep + 10);
            if (!keep) {
                res.N_tot = guar_tot; res.N_bulk = guar_bulk; res.K14_pass = poss_k14; res.aborted = true;
                return res;
            }
        }

        res.N_tot = guar_tot;
        res.N_bulk = guar_bulk;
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

        for (int k : guar_fail_shifts) {
            int tc = tau_cofactor_mpz(rem[k]);
            int ft = tau_sm[k] * tc;
            if (ft - k > res.E_max) res.E_max = ft - k;
            if (k > res.max_fail_k) res.max_fail_k = k;
        }
        res.exact_E = true;
        return res;
    }
};

struct SieveOp14 { int p; u32 pos; u16 mask; };
struct SieveOpT2 { int p; u32 pos; u32 mask; };
struct SieveOpT3 { int p; u32 pos; u32 mask; };
struct SieveOpG3 { int p; u32 pos; u8  weight; };

struct LatticeSpec {
    std::string name;
    std::string R_str;
    std::string M_str;
    int y_max;
    u64 t_start;
    u64 num_t;
    int screen_inv_rate;
};

struct GlobalBest {
    int best_N = 22;
    int best_bulk = 12;
    int best_E = 64;
    int best_k14 = 10;
    int best_br8_N = 25;
    int best_br10_N = 32;
};

// Build exact CRT R mod M37_32 = 2^5 * 3^3 * 5^2 * 7^2 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37
static std::string build_crt_M37(u64 r2, u64 r5, u64 r7, u64 r31, u64 r37) {
    // Pairwise coprime moduli: 32, 27, 25, 49, 11*13*17*19*23*29, 31, 37
    std::vector<std::pair<u64, u64>> congs = {
        {r2 % 32, 32},
        {0, 27},
        {r5 % 25, 25},
        {r7 % 49, 49},
        {0, 11ULL * 13 * 17 * 19 * 23 * 29},
        {r31 % 31, 31},
        {r37 % 37, 37},
    };
    mpz_t R, M, tmp, inv, m2z;
    mpz_inits(R, M, tmp, inv, m2z, nullptr);
    mpz_set_ui(R, 0);
    mpz_set_ui(M, 1);
    for (auto [r2i, m2i] : congs) {
        mpz_set_ui(m2z, m2i);
        mpz_invert(inv, M, m2z);
        u64 cur = mpz_fdiv_ui(R, m2i);
        u64 diff = (r2i + m2i - cur) % m2i;
        u64 k = mul_mod(diff, mpz_get_ui(inv), m2i);
        mpz_addmul_ui(R, M, k);
        mpz_mul_ui(M, M, m2i);
    }
    char *s = mpz_get_str(nullptr, 10, R);
    std::string out(s);
    free(s);
    mpz_clears(R, M, tmp, inv, m2z, nullptr);
    return out;
}

static void run_lattice(const LatticeSpec &spec, GlobalBest &gb, std::ofstream &log_out) {
    auto t0_wall = std::chrono::steady_clock::now();
    mpz_t R, M, cand, gtmp;
    mpz_inits(R, M, cand, gtmp, nullptr);
    mpz_set_str(R, spec.R_str.c_str(), 10);
    mpz_set_str(M, spec.M_str.c_str(), 10);

    std::vector<int> k14 = {1,2,3,4,5,6,8,9,10,12,16,18,20,24};
    std::vector<u8> in_k14(801, 0);
    for (int k : k14) in_k14[k] = 1;

    mpz_mul_ui(cand, M, spec.t_start + spec.num_t / 2);
    mpz_add(cand, cand, R);
    double L_est = mpz_sizeinbase(cand, 2) * std::log(2.0);
    double mu_rough = std::log((L_est / std::log((double)spec.y_max)) * 0.56146);

    struct ShiftInfo { int k; double h; int tauM; double p_hit; };
    std::vector<ShiftInfo> bulk_shifts;
    for (int k = 1; k <= 600; ++k) {
        if (in_k14[k]) continue;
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
        int w_need = (int)std::floor(h) + 1;
        double p_hit = std::exp(-mu_rough) * std::pow(mu_rough, std::max(0, w_need - 2)) / std::tgamma((double)std::max(1, w_need - 1));
        bulk_shifts.push_back({k, h, tM, p_hit});
    }
    std::sort(bulk_shifts.begin(), bulk_shifts.end(), [](const ShiftInfo &a, const ShiftInfo &b) {
        return a.h < b.h;
    });

    std::vector<int> t2_shifts, t3_shifts;
    std::vector<std::pair<int, u8>> g3_shifts;
    for (size_t i = 0; i < bulk_shifts.size(); ++i) {
        if (i < 32) t2_shifts.push_back(bulk_shifts[i].k);
        else if (i < 64) t3_shifts.push_back(bulk_shifts[i].k);
        else if (i < 112) {
            int w = (int)std::round(25.0 * bulk_shifts[i].p_hit);
            if (w >= 1) g3_shifts.push_back({bulk_shifts[i].k, (u8)std::min(20, w)});
        }
    }

    static constexpr int P_K14 = 8192, P_T2 = 8192, P_T3 = 4096, P_G3 = 1024;
    std::vector<SieveOp14> ops14;
    std::vector<SieveOpT2> opsT2;
    std::vector<SieveOpT3> opsT3;
    std::vector<SieveOpG3> opsG3;

    for (int p : all_primes) {
        if (p > P_K14) break;
        u64 Mp = mpz_fdiv_ui(M, p);
        if (Mp == 0) continue;
        u64 Rp = mpz_fdiv_ui(R, p);
        u64 invM = pow_mod(Mp, p - 2, p);
        u64 t0p = spec.t_start % p;

        {
            std::vector<std::pair<u32, u16>> tmp;
            for (int j = 0; j < (int)k14.size(); ++j) {
                u64 rhs = ((u64)(k14[j] % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmp.push_back({off, (u16)(1u << j)});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!ops14.empty() && ops14.back().p == p && ops14.back().pos == off) ops14.back().mask |= mask;
                else ops14.push_back({p, off, mask});
            }
        }
        if (p <= P_T2) {
            std::vector<std::pair<u32, u32>> tmp;
            for (int j = 0; j < (int)t2_shifts.size(); ++j) {
                u64 rhs = ((u64)(t2_shifts[j] % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmp.push_back({off, (u32)(1u << j)});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!opsT2.empty() && opsT2.back().p == p && opsT2.back().pos == off) opsT2.back().mask |= mask;
                else opsT2.push_back({p, off, mask});
            }
        }
        if (p <= P_T3) {
            std::vector<std::pair<u32, u32>> tmp;
            for (int j = 0; j < (int)t3_shifts.size(); ++j) {
                u64 rhs = ((u64)(t3_shifts[j] % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmp.push_back({off, (u32)(1u << j)});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!opsT3.empty() && opsT3.back().p == p && opsT3.back().pos == off) opsT3.back().mask |= mask;
                else opsT3.push_back({p, off, mask});
            }
        }
        if (p <= P_G3) {
            std::vector<std::pair<u32, u16>> tmp;
            for (auto &[k, w] : g3_shifts) {
                u64 rhs = ((u64)(k % p) + p - Rp) % p;
                u64 t_hit = (rhs * invM) % p;
                u32 off = (u32)((t_hit >= t0p) ? (t_hit - t0p) : (t_hit + p - t0p));
                tmp.push_back({off, w});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, w] : tmp) {
                if (!opsG3.empty() && opsG3.back().p == p && opsG3.back().pos == off)
                    opsG3.back().weight = (u8)std::min(255, (int)opsG3.back().weight + w);
                else opsG3.push_back({p, off, (u8)w});
            }
        }
    }

    static constexpr u32 SEG = 131072;
    std::vector<u16> k14_mask(SEG);
    std::vector<u32> t2_s1(SEG), t2_s2(SEG);
    std::vector<u32> t3_s1(SEG), t3_s2(SEG), t3_s3(SEG);
    std::vector<u16> g3_sc(SEG);

    TwoPhaseEvaluator eval(300, 16384, 2000, 65521, k14);

    int loc_N = 999, loc_E = 999999, loc_bulk = 999, loc_k14 = 0, loc_br8 = 999;
    u64 screened = 0, exact_evals = 0, d14_zero_cnt = 0;
    int thr_tot = 0, thr_bulk = 0, thr_br = 0;
    bool calibrated = false;

    for (u64 seg_off = 0; seg_off < spec.num_t; seg_off += SEG) {
        u32 len = (u32)std::min<u64>(SEG, spec.num_t - seg_off);
        std::fill(k14_mask.begin(), k14_mask.begin() + len, 0);
        std::fill(t2_s1.begin(), t2_s1.begin() + len, 0);
        std::fill(t2_s2.begin(), t2_s2.begin() + len, 0);
        std::fill(t3_s1.begin(), t3_s1.begin() + len, 0);
        std::fill(t3_s2.begin(), t3_s2.begin() + len, 0);
        std::fill(t3_s3.begin(), t3_s3.begin() + len, 0);
        std::fill(g3_sc.begin(), g3_sc.begin() + len, 0);

        for (auto &op : ops14) {
            u32 pos = op.pos; int p = op.p; u16 m = op.mask;
            while (pos < len) { k14_mask[pos] |= m; pos += p; }
            op.pos = pos - len;
        }
        for (auto &op : opsT2) {
            u32 pos = op.pos; int p = op.p; u32 m = op.mask;
            while (pos < len) { t2_s2[pos] |= (t2_s1[pos] & m); t2_s1[pos] |= m; pos += p; }
            op.pos = pos - len;
        }
        for (auto &op : opsT3) {
            u32 pos = op.pos; int p = op.p; u32 m = op.mask;
            while (pos < len) {
                t3_s3[pos] |= (t3_s2[pos] & m);
                t3_s2[pos] |= (t3_s1[pos] & m);
                t3_s1[pos] |= m;
                pos += p;
            }
            op.pos = pos - len;
        }
        for (auto &op : opsG3) {
            u32 pos = op.pos; int p = op.p; u8 w = op.weight;
            while (pos < len) { g3_sc[pos] += w; pos += p; }
            op.pos = pos - len;
        }

        auto calc_scores = [&](u32 i, int &d14, int &sb, int &st) {
            d14 = __builtin_popcount((unsigned)k14_mask[i]);
            int t2_2 = __builtin_popcount(t2_s2[i]);
            int t2_1 = __builtin_popcount(t2_s1[i] & ~t2_s2[i]);
            int t3_3 = __builtin_popcount(t3_s3[i]);
            int t3_2 = __builtin_popcount(t3_s2[i] & ~t3_s3[i]);
            int t3_1 = __builtin_popcount(t3_s1[i] & ~t3_s2[i]);
            sb = 95 * t2_2 + 38 * t2_1 + 90 * t3_3 + 42 * t3_2 + 12 * t3_1 + (int)g3_sc[i];
            st = 36 * d14 + sb;
        };

        if (!calibrated) {
            std::vector<int> v_tot(len), v_bulk(len), v_br;
            v_br.reserve(len / 50);
            for (u32 i = 0; i < len; ++i) {
                int d14, sb, st;
                calc_scores(i, d14, sb, st);
                v_tot[i] = st; v_bulk[i] = sb;
                if (d14 <= 2) v_br.push_back(sb);
            }
            std::sort(v_tot.begin(), v_tot.end());
            std::sort(v_bulk.begin(), v_bulk.end());
            std::sort(v_br.begin(), v_br.end());
            thr_tot  = v_tot[std::max<size_t>(1, len / spec.screen_inv_rate)];
            thr_bulk = v_bulk[std::max<size_t>(1, len / (spec.screen_inv_rate * 2))];
            thr_br   = v_br.empty() ? 0 : v_br[std::min(v_br.size() - 1, std::max<size_t>(1, v_br.size() / 3))];
            calibrated = true;
        }

        for (u32 i = 0; i < len; ++i) {
            int d14, sb, st;
            calc_scores(i, d14, sb, st);

            bool take_tot = (st <= thr_tot);
            bool take_bulk = (sb <= thr_bulk);
            bool take_br = (d14 <= 2 && sb <= thr_br);
            bool take_d14_0 = (d14 == 0);
            if (take_d14_0) d14_zero_cnt++;

            if (!(take_tot || take_bulk || take_br || take_d14_0)) continue;

            screened++;
            u64 t_val = spec.t_start + seg_off + i;
            mpz_mul_ui(cand, M, t_val);
            mpz_add(cand, cand, R);

            int max_N_k = std::min(21, gb.best_N);
            int max_B_k = std::min(11, gb.best_bulk);
            int min_K_k = std::max(8, gb.best_k14 - 2);
            auto r = eval.evaluate(cand, max_N_k, max_B_k, min_K_k, take_d14_0);
            if (!r.aborted) exact_evals++;

            if (!r.aborted && r.exact_E) {
                std::string tag;
                if (r.N_tot == 0) tag += " ***WITNESS***";
                if (r.N_tot < gb.best_N) { gb.best_N = r.N_tot; tag += " GLOBAL_N"; }
                if (r.N_bulk < gb.best_bulk) { gb.best_bulk = r.N_bulk; tag += " GLOBAL_BULK"; }
                if (r.E_max < gb.best_E && r.E_max > 0) { gb.best_E = r.E_max; tag += " GLOBAL_E"; }
                if (r.K14_pass > gb.best_k14) { gb.best_k14 = r.K14_pass; tag += " GLOBAL_K14"; }
                if (r.K14_pass >= 8 && r.N_tot < gb.best_br8_N) { gb.best_br8_N = r.N_tot; tag += " GLOBAL_BR8"; }
                if (r.K14_pass >= 10 && r.N_tot < gb.best_br10_N) { gb.best_br10_N = r.N_tot; tag += " GLOBAL_BR10"; }

                loc_N = std::min(loc_N, r.N_tot);
                loc_bulk = std::min(loc_bulk, r.N_bulk);
                if (r.E_max > 0) loc_E = std::min(loc_E, r.E_max);
                loc_k14 = std::max(loc_k14, r.K14_pass);
                if (r.K14_pass >= 8) loc_br8 = std::min(loc_br8, r.N_tot);

                bool interesting = !tag.empty() || r.N_tot <= 21 || r.N_bulk <= 10 ||
                                   (r.E_max > 0 && r.E_max <= 60) ||
                                   (r.K14_pass >= 8 && r.N_tot <= 25) ||
                                   (r.K14_pass >= 10 && r.N_tot <= 35) ||
                                   (r.K14_pass >= 11);
                if (interesting) {
                    char *ns = mpz_get_str(nullptr, 10, cand);
                    std::cout << "  HIT [" << spec.name << "] t=" << t_val << " n=" << ns
                              << " | N=" << r.N_tot << " bulk=" << r.N_bulk
                              << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                              << " max_k=" << r.max_fail_k
                              << " [d14=" << d14 << " sb=" << sb << "]" << tag << "\n" << std::flush;
                    log_out << "HIT [" << spec.name << "] t=" << t_val << " n=" << ns
                            << " N=" << r.N_tot << " bulk=" << r.N_bulk
                            << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                            << " max_k=" << r.max_fail_k
                            << " d14=" << d14 << " sb=" << sb << tag << "\n";
                    log_out.flush();
                    free(ns);
                }
            }
        }
    }

    auto t1_wall = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1_wall - t0_wall).count();
    std::cout << "DONE " << std::setw(26) << std::left << spec.name << std::right
              << " " << std::fixed << std::setprecision(1) << std::setw(4) << sec << "s"
              << " | scr=" << std::setw(6) << screened << " ex=" << std::setw(3) << exact_evals
              << " d14=0:" << std::setw(2) << d14_zero_cnt
              << " | N=" << std::setw(2) << loc_N << " b=" << std::setw(2) << loc_bulk
              << " K14=" << std::setw(2) << loc_k14 << " E=" << std::setw(3) << loc_E
              << " br8=" << loc_br8 << "\n" << std::flush;
    log_out << "DONE " << spec.name << " sec=" << sec << " scr=" << screened << " ex=" << exact_evals
            << " loc_N=" << loc_N << " loc_b=" << loc_bulk << " loc_K14=" << loc_k14
            << " loc_E=" << loc_E << " loc_br8=" << loc_br8 << "\n";
    log_out.flush();
    mpz_clears(R, M, cand, gtmp, nullptr);
}

int main() {
    init_primes(65536);
    std::ofstream log_out("research/second/descent/bulk_descent_v4.log");
    GlobalBest gb;
    const std::string M37 = "37400520199442400";
    std::vector<LatticeSpec> specs;

    // GROUP A: All 7 NEW zero-penalty 16-branch templates (r2 in {0,16}, r5 in {0,20}, r7 in {0,35})
    // excluding (0,0,0) already deeply scanned in v3, scanned across [1e22, 3e23] (7.75M pts each = 54.3M pts!)
    for (u64 r2 : {0ULL, 16ULL}) {
        for (u64 r5 : {0ULL, 20ULL}) {
            for (u64 r7 : {0ULL, 35ULL}) {
                if (r2 == 0 && r5 == 0 && r7 == 0) continue;
                std::string R_s = build_crt_M37(r2, r5, r7, 0, 0);
                std::string nm = "B16(" + std::to_string(r2) + "," + std::to_string(r5) + "," + std::to_string(r7) + ")[1e22,3e23]";
                specs.push_back({nm, R_s, M37, 37, 267376ULL, 7753904ULL, 300});
            }
        }
    }

    // GROUP B: Top 20 lowest-risk non-zero (r31, r37) pairs on BOTH r2=0 and r2=16, strictly in [1e22, 1e23]!
    // 20 * 2.4M = 48M points ALL below 1e23!
    std::vector<std::tuple<u64, u64, u64>> crt_list = {
        {16, 0, 34}, {16, 0, 29}, {16, 0, 33}, {16, 0, 32}, {16, 0, 35}, {16, 0, 36},
        {16, 19, 0}, {16, 17, 0}, {16, 22, 0}, {16, 25, 0},
        {0, 22, 0},  {0, 25, 0},  {0, 27, 0},  {0, 28, 0},  {0, 21, 0},
        {0, 0, 28},  {0, 0, 27},  {0, 0, 26},  {0, 0, 25},  {0, 0, 23},
    };
    for (auto [r2, r31, r37] : crt_list) {
        std::string R_s = build_crt_M37(r2, 0, 0, r31, r37);
        std::string nm = "C(" + std::to_string(r2) + ";31:" + std::to_string(r31) + ",37:" + std::to_string(r37) + ")";
        specs.push_back({nm, R_s, M37, 37, 267376ULL, 2406384ULL, 250});
    }

    // GROUP C: Also scan (0,0,0) right in [1e22, 3e23] with deeper 1/150 screening on [1e23, 3e23] (5.35M pts)
    specs.push_back({"B16(0,0,0)[1e23,3e23]", "0", M37, 37, 2673760ULL, 5347520ULL, 150});

    for (const auto &sp : specs) run_lattice(sp, gb, log_out);

    std::cout << "\n======================================================================\n";
    std::cout << "GLOBAL SUMMARY v4: best_N=" << gb.best_N << " best_bulk=" << gb.best_bulk
              << " best_E=" << gb.best_E << " best_K14=" << gb.best_k14 << "/14"
              << " br8_N=" << gb.best_br8_N << " br10_N=" << gb.best_br10_N << "\n";
    std::cout << "======================================================================\n";
    return 0;
}
