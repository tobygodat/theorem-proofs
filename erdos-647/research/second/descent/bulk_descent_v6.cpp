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
#include <tuple>
#include <vector>

using u64 = uint64_t;
using u32 = uint32_t;
using u16 = uint16_t;
using u8  = uint8_t;
using u128 = __uint128_t;

// Strictly single-threaded (1 CPU core, no GPU) Precision Exact-Tiered Strict-CRT Bulk Descent (v6).
// Key upgrade over v5:
//   - Exact threshold tiering: ONLY true h < 3.0 (8*tau_M > k+2, 2-rough-prime failure) shifts go into t2;
//     the next 64 shifts (3.0 <= h < 4.0, 3-rough-prime failure up to K=2000) go into 64-bit t3;
//     eliminates the +1000 false-alarm noise that diluted v5's sb score.
//   - Exhaustive strict zero-extra-forced CRT coverage strictly inside [1e22, 1e23]:
//       * Phase 1: M43 (8,400 strict templates x 1,365 pts = 11.47M pts, all with 43-safe/cleared!)
//       * Phase 2: M41 (ALL 1,680 strict templates x 58,692 pts = 98.60M pts, all strictly in [1e22, 1e23]!)
//       * Phase 3: M37 deep 1/100 pass on all 8 B16(r2,r5,r7) templates + 4 top safe templates (28.9M pts)
//   - Total ~139M ultra-clean [1e22, 1e23] points in ~2.5 min on 1 CPU core.

static std::vector<int> all_primes;
static const std::vector<int> K14_VEC = {1,2,3,4,5,6,8,9,10,12,16,18,20,24};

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

struct GlobalBest {
    int best_N = 21;
    int best_bulk = 11;
    int best_E = 64;
    int best_k14 = 11;
    int best_br8_N = 22;
    int best_br10_N = 27;
};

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
    double logB_full;
    mpz_t *rem;
    std::vector<int> tau_sm;
    std::vector<u8> is_k14;

    TwoPhaseEvaluator(int Kf, int Bf, int Kfull, int Bfull)
        : K_fast(Kf), B_fast(Bf), K_full(Kfull), B_full(Bfull),
          logB_full(std::log((double)Bfull)), tau_sm(Kfull + 1), is_k14(Kfull + 1, 0) {
        rem = new mpz_t[Kfull + 1];
        for (int k = 0; k <= Kfull; ++k) mpz_init(rem[k]);
        for (int k : K14_VEC) if (k <= Kfull) is_k14[k] = 1;
    }
    ~TwoPhaseEvaluator() {
        for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
        delete[] rem;
    }

    inline bool should_keep(int gt, int gb, int ge, int pk14, const GlobalBest &best) const {
        if (gt <= std::min(21, best.best_N)) return true;
        if (gb <= std::min(11, best.best_bulk)) return true;
        if (ge <= std::min(62, best.best_E) && gt <= 32) return true;
        if (pk14 >= 8 && gt <= std::min(23, best.best_br8_N + 1)) return true;
        if (pk14 >= 10 && gt <= std::min(29, best.best_br10_N + 2)) return true;
        if (pk14 >= 11 && gt <= 42) return true;
        return false;
    }

    ExactResult evaluate(const mpz_t n, const GlobalBest &best, bool force_exact = false) {
        ExactResult res;
        res.N_tot = 0; res.N_bulk = 0; res.K14_pass = 0; res.E_max = -999; res.max_fail_k = 0;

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
            int gt = 0, gb = 0, pk14 = 0, ge = 0;
            for (int k = 1; k <= K_fast; ++k) {
                bool k14 = is_k14[k];
                if (mpz_cmp_ui(rem[k], 1) == 0) {
                    if (tau_sm[k] > k + 2) {
                        gt++; if (!k14) gb++;
                        if (tau_sm[k] - k > ge) ge = tau_sm[k] - k;
                    } else if (k14) pk14++;
                    continue;
                }
                if (tau_sm[k] * 2 > k + 2) {
                    gt++; if (!k14) gb++;
                    if (tau_sm[k] * 2 - k > ge) ge = tau_sm[k] * 2 - k;
                    continue;
                }
                if (tau_sm[k] * 4 <= k + 2 && !k14) continue;
                bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 6) > 0);
                if (is_p) { if (k14) pk14++; continue; }
                if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
                    gt++; if (!k14) gb++;
                    if (tau_sm[k] * 4 - k > ge) ge = tau_sm[k] * 4 - k;
                    continue;
                }
                if (k14) pk14++;
            }
            if (!should_keep(gt, gb, ge, pk14, best)) {
                res.N_tot = gt; res.N_bulk = gb; res.K14_pass = pk14; res.aborted = true;
                return res;
            }
        }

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

        int guar_tot = 0, guar_bulk = 0, poss_k14 = 0, guar_E = 0;
        std::vector<int> need_factor, guar_fail_shifts;
        need_factor.reserve(48); guar_fail_shifts.reserve(48);

        for (int k = 1; k <= K_full; ++k) {
            bool k14 = is_k14[k];
            if (mpz_cmp_ui(rem[k], 1) == 0) {
                int ft = tau_sm[k];
                if (ft > k + 2) {
                    guar_tot++; if (!k14) guar_bulk++;
                    if (ft - k > res.E_max) res.E_max = ft - k;
                    if (ft - k > guar_E) guar_E = ft - k;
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
                if (tau_sm[k] * 2 - k > guar_E) guar_E = tau_sm[k] * 2 - k;
                guar_fail_shifts.push_back(k);
                continue;
            }
            bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 10) > 0);
            if (is_p) { if (k14) poss_k14++; continue; }
            if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
                guar_tot++; if (!k14) guar_bulk++;
                if (tau_sm[k] * 4 - k > guar_E) guar_E = tau_sm[k] * 4 - k;
                guar_fail_shifts.push_back(k);
                continue;
            }
            need_factor.push_back(k);
            if (k14) poss_k14++;
        }

        if (!force_exact && !should_keep(guar_tot, guar_bulk, guar_E, poss_k14, best)) {
            res.N_tot = guar_tot; res.N_bulk = guar_bulk; res.K14_pass = poss_k14; res.aborted = true;
            return res;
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

static void build_crt_mpz(mpz_t R_out, mpz_t M_out, const std::vector<std::pair<u64, u64>> &congs) {
    mpz_t inv, m2z;
    mpz_inits(inv, m2z, nullptr);
    mpz_set_ui(R_out, 0);
    mpz_set_ui(M_out, 1);
    for (auto [r2i, m2i] : congs) {
        r2i %= m2i;
        mpz_set_ui(m2z, m2i);
        mpz_invert(inv, M_out, m2z);
        u64 cur = mpz_fdiv_ui(R_out, m2i);
        u64 diff = (r2i + m2i - cur) % m2i;
        u64 k = mul_mod(diff, mpz_get_ui(inv), m2i);
        mpz_addmul_ui(R_out, M_out, k);
        mpz_mul_ui(M_out, M_out, m2i);
    }
    mpz_clears(inv, m2z, nullptr);
}

// EXACT threshold tiering:
//   t2: ONLY shifts with 8*tau_M > k+2 (h < 3.0, true 2-rough-prime failure; ~30-35 shifts!)
//   t3: next 64 shifts with h >= 3.0 (true 3-rough-prime failure up to K=2000!)
//   g3: next 48 shifts with light weights
struct ShiftTiers {
    bool strict_ok = true;
    std::vector<int> t2;
    std::vector<int> t3;
    std::vector<std::pair<int, u8>> g3;
};

static ShiftTiers analyze_template_exact(const mpz_t R, const mpz_t M, int y_max, double L_est) {
    ShiftTiers st;
    static u8 in_k14[2001] = {0};
    static bool init = false;
    if (!init) { for (int k : K14_VEC) in_k14[k] = 1; init = true; }

    double mu = std::log((L_est / std::log((double)y_max)) * 0.56146);
    mpz_t gtmp;
    mpz_init(gtmp);

    struct SI { int k; double h; int tM; double p_hit; };
    std::vector<SI> bs;
    bs.reserve(1986);
    for (int k = 1; k <= 2000; ++k) {
        if (in_k14[k]) continue;
        mpz_sub_ui(gtmp, R, k);
        mpz_gcd(gtmp, gtmp, M);
        int tM = 1;
        for (int p : all_primes) {
            if (p > y_max) break;
            if (mpz_divisible_ui_p(gtmp, p)) {
                int e = 0;
                while (mpz_divisible_ui_p(gtmp, p)) { mpz_divexact_ui(gtmp, gtmp, p); ++e; }
                tM *= (e + 1);
            }
        }
        if (4 * tM > k + 2) { st.strict_ok = false; mpz_clear(gtmp); return st; }
        double h = std::log2((double)(k + 2) / (double)tM);
        int wn = (int)std::floor(h) + 1;
        double ph = std::exp(-mu) * std::pow(mu, std::max(0, wn - 2)) / std::tgamma((double)std::max(1, wn - 1));
        bs.push_back({k, h, tM, ph});
    }
    mpz_clear(gtmp);

    std::sort(bs.begin(), bs.end(), [](const SI &a, const SI &b) { return a.h < b.h; });
    for (const auto &s : bs) {
        if (s.h < 3.000001 && st.t2.size() < 64) {
            st.t2.push_back(s.k);
        } else if (st.t3.size() < 64) {
            st.t3.push_back(s.k);
        } else if (st.g3.size() < 48) {
            int w = (int)std::round(18.0 * s.p_hit);
            if (w >= 1) st.g3.push_back({s.k, (u8)std::min(14, w)});
        }
    }
    return st;
}

static void record_hit(const std::string &tag_name, const mpz_t cand, u64 t_val,
                       const ExactResult &r, int d14, int sb, GlobalBest &gb, std::ofstream &log_out) {
    if (r.aborted || !r.exact_E) return;
    std::string tag;
    if (r.N_tot == 0) tag += " ***WITNESS***";
    if (r.N_tot < gb.best_N) { gb.best_N = r.N_tot; tag += " GLOBAL_N"; }
    if (r.N_bulk < gb.best_bulk) { gb.best_bulk = r.N_bulk; tag += " GLOBAL_BULK"; }
    if (r.E_max > 0 && r.E_max < gb.best_E) { gb.best_E = r.E_max; tag += " GLOBAL_E"; }
    if (r.K14_pass > gb.best_k14) { gb.best_k14 = r.K14_pass; tag += " GLOBAL_K14"; }
    if (r.K14_pass >= 8 && r.N_tot < gb.best_br8_N) { gb.best_br8_N = r.N_tot; tag += " GLOBAL_BR8"; }
    if (r.K14_pass >= 10 && r.N_tot < gb.best_br10_N) { gb.best_br10_N = r.N_tot; tag += " GLOBAL_BR10"; }

    bool interesting = !tag.empty() || r.N_tot <= 21 || r.N_bulk <= 10 ||
                       (r.E_max > 0 && r.E_max <= 64) ||
                       (r.K14_pass >= 8 && r.N_tot <= 22) ||
                       (r.K14_pass >= 10 && r.N_tot <= 29) ||
                       (r.K14_pass >= 11);
    if (interesting) {
        char *ns = mpz_get_str(nullptr, 10, cand);
        std::cout << "  HIT [" << tag_name << "] t=" << t_val << " n=" << ns
                  << " | N=" << r.N_tot << " bulk=" << r.N_bulk
                  << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                  << " max_k=" << r.max_fail_k
                  << " [d14=" << d14 << " sb=" << sb << "]" << tag << "\n" << std::flush;
        log_out << "HIT [" << tag_name << "] t=" << t_val << " n=" << ns
                << " N=" << r.N_tot << " bulk=" << r.N_bulk
                << " K14=" << r.K14_pass << "/14 E=" << r.E_max
                << " max_k=" << r.max_fail_k
                << " d14=" << d14 << " sb=" << sb << tag << "\n";
        log_out.flush();
        free(ns);
    }
}

struct BatchModulusRunner {
    mpz_t M;
    int y_max;
    u64 t_start, len;
    int P_14, P_t2, P_t3;
    std::vector<int> t2_shifts, t3_shifts;
    struct PrimeData {
        int p;
        u32 invM;
        u32 t0p;
        u32 k14_base[14];
        u32 t2_base[64];
        u32 t3_base[64];
        int nt2, nt3;
    };
    std::vector<PrimeData> pdata;
    std::vector<u16> k14_mask;
    std::vector<u64> t2_s1, t2_s2, t3_s1, t3_s2, t3_s3;

    BatchModulusRunner(const mpz_t M_in, int ym, u64 ts, u64 L_len, int P14, int Pt2, int Pt3)
        : y_max(ym), t_start(ts), len(L_len), P_14(P14), P_t2(Pt2), P_t3(Pt3),
          k14_mask(L_len), t2_s1(L_len), t2_s2(L_len), t3_s1(L_len), t3_s2(L_len), t3_s3(L_len) {
        mpz_init_set(M, M_in);
        mpz_t zero; mpz_init_set_ui(zero, 0);
        auto tiers = analyze_template_exact(zero, M, y_max, 51.8);
        mpz_clear(zero);
        t2_shifts = tiers.t2;
        t3_shifts = tiers.t3;
        std::cout << "  [Init M" << y_max << " len=" << len << "] exact tiers: t2=" << t2_shifts.size()
                  << " (h<3.0), t3=" << t3_shifts.size() << "\n" << std::flush;
        for (int p : all_primes) {
            if (p > P_14) break;
            u64 Mp = mpz_fdiv_ui(M, p);
            if (Mp == 0) continue;
            PrimeData pd;
            pd.p = p;
            pd.invM = (u32)pow_mod(Mp, p - 2, p);
            pd.t0p = (u32)(t_start % p);
            pd.nt2 = (p <= P_t2) ? (int)t2_shifts.size() : 0;
            pd.nt3 = (p <= P_t3) ? (int)t3_shifts.size() : 0;
            for (int j = 0; j < 14; ++j)
                pd.k14_base[j] = (u32)(((u64)(K14_VEC[j] % p) * pd.invM) % p);
            for (int j = 0; j < pd.nt2; ++j)
                pd.t2_base[j] = (u32)(((u64)(t2_shifts[j] % p) * pd.invM) % p);
            for (int j = 0; j < pd.nt3; ++j)
                pd.t3_base[j] = (u32)(((u64)(t3_shifts[j] % p) * pd.invM) % p);
            pdata.push_back(pd);
        }
    }
    ~BatchModulusRunner() { mpz_clear(M); }

    void run_one(const std::string &name, const mpz_t R, int inv_rate,
                 TwoPhaseEvaluator &eval, GlobalBest &gb, std::ofstream &log_out,
                 u64 &tot_pts, u64 &tot_scr, u64 &tot_ex, u64 &tot_d14_0) {
        std::fill(k14_mask.begin(), k14_mask.end(), 0);
        std::fill(t2_s1.begin(), t2_s1.end(), 0);
        std::fill(t2_s2.begin(), t2_s2.end(), 0);
        std::fill(t3_s1.begin(), t3_s1.end(), 0);
        std::fill(t3_s2.begin(), t3_s2.end(), 0);
        std::fill(t3_s3.begin(), t3_s3.end(), 0);

        u32 L = (u32)len;
        for (const auto &pd : pdata) {
            u32 p = (u32)pd.p;
            u32 Rp = (u32)mpz_fdiv_ui(R, p);
            u32 shift = (u32)(((u64)Rp * pd.invM + pd.t0p) % p);
            for (int j = 0; j < 14; ++j) {
                u32 b = pd.k14_base[j];
                u32 pos = (b >= shift) ? (b - shift) : (b + p - shift);
                u16 m = (u16)(1u << j);
                while (pos < L) { k14_mask[pos] |= m; pos += p; }
            }
            for (int j = 0; j < pd.nt2; ++j) {
                u32 b = pd.t2_base[j];
                u32 pos = (b >= shift) ? (b - shift) : (b + p - shift);
                u64 m = 1ULL << j;
                while (pos < L) { t2_s2[pos] |= (t2_s1[pos] & m); t2_s1[pos] |= m; pos += p; }
            }
            for (int j = 0; j < pd.nt3; ++j) {
                u32 b = pd.t3_base[j];
                u32 pos = (b >= shift) ? (b - shift) : (b + p - shift);
                u64 m = 1ULL << j;
                while (pos < L) {
                    t3_s3[pos] |= (t3_s2[pos] & m);
                    t3_s2[pos] |= (t3_s1[pos] & m);
                    t3_s1[pos] |= m;
                    pos += p;
                }
            }
        }

        auto calc = [&](u32 i, int &d14, int &sb, int &st) {
            d14 = __builtin_popcount((unsigned)k14_mask[i]);
            int t2_2 = __builtin_popcountll(t2_s2[i]);
            int t2_1 = __builtin_popcountll(t2_s1[i] & ~t2_s2[i]);
            int t3_3 = __builtin_popcountll(t3_s3[i]);
            int t3_2 = __builtin_popcountll(t3_s2[i] & ~t3_s3[i]);
            int t3_1 = __builtin_popcountll(t3_s1[i] & ~t3_s2[i]);
            sb = 95 * t2_2 + 38 * t2_1 + 92 * t3_3 + 42 * t3_2 + 10 * t3_1;
            st = 36 * d14 + sb;
        };

        std::vector<int> v_tot(L), v_bulk(L);
        for (u32 i = 0; i < L; ++i) {
            int d14, sb, st; calc(i, d14, sb, st);
            v_tot[i] = st; v_bulk[i] = sb;
        }
        size_t idx_t = std::max<size_t>(1, L / inv_rate);
        size_t idx_b = std::max<size_t>(1, L / (inv_rate * 2));
        size_t idx_p = std::max<size_t>(1, L / 100);
        size_t idx_q = std::max<size_t>(1, L / 10);
        size_t idx_m = L / 2;
        std::nth_element(v_tot.begin(), v_tot.begin() + idx_t, v_tot.end());
        int thr_tot = v_tot[idx_t];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_b, v_bulk.end());
        int thr_bulk = v_bulk[idx_b];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_p, v_bulk.end());
        int p01_bulk = v_bulk[idx_p];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_q, v_bulk.end());
        int q10_bulk = v_bulk[idx_q];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_m, v_bulk.end());
        int med_bulk = v_bulk[idx_m];

        mpz_t cand; mpz_init(cand);
        for (u32 i = 0; i < L; ++i) {
            int d14, sb, st; calc(i, d14, sb, st);
            bool d0 = (d14 == 0);
            if (d0) tot_d14_0++;
            bool take = (st <= thr_tot) || (sb <= thr_bulk) || d0 ||
                        (d14 == 1 && sb <= med_bulk) ||
                        (d14 == 2 && sb <= q10_bulk) ||
                        (d14 <= 4 && sb <= p01_bulk);
            if (!take) continue;
            tot_scr++;
            u64 tv = t_start + i;
            mpz_mul_ui(cand, M, tv);
            mpz_add(cand, cand, R);
            auto r = eval.evaluate(cand, gb, d0 && sb <= med_bulk);
            if (!r.aborted) tot_ex++;
            record_hit(name, cand, tv, r, d14, sb, gb, log_out);
        }
        mpz_clear(cand);
        tot_pts += L;
    }
};

struct SieveOp14 { int p; u32 pos; u16 mask; };
struct SieveOp64 { int p; u32 pos; u64 mask; };
struct SieveOpG3 { int p; u32 pos; u8  weight; };

static void run_m37_template(const std::string &name, const mpz_t R, const mpz_t M,
                             u64 t_start, u64 num_t, int inv_rate,
                             TwoPhaseEvaluator &eval, GlobalBest &gb, std::ofstream &log_out) {
    auto t0 = std::chrono::steady_clock::now();
    auto tiers = analyze_template_exact(R, M, 37, 52.3);
    if (!tiers.strict_ok) return;

    static constexpr int P_K14 = 8192, P_T2 = 8192, P_T3 = 4096, P_G3 = 1024;
    std::vector<SieveOp14> ops14;
    std::vector<SieveOp64> opsT2, opsT3;
    std::vector<SieveOpG3> opsG3;

    for (int p : all_primes) {
        if (p > P_K14) break;
        u64 Mp = mpz_fdiv_ui(M, p);
        if (Mp == 0) continue;
        u64 Rp = mpz_fdiv_ui(R, p);
        u64 invM = pow_mod(Mp, p - 2, p);
        u64 t0p = t_start % p;

        {
            std::vector<std::pair<u32, u16>> tmp;
            for (int j = 0; j < 14; ++j) {
                u64 rhs = ((u64)(K14_VEC[j] % p) + p - Rp) % p;
                u64 th = (rhs * invM) % p;
                u32 off = (u32)((th >= t0p) ? (th - t0p) : (th + p - t0p));
                tmp.push_back({off, (u16)(1u << j)});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!ops14.empty() && ops14.back().p == p && ops14.back().pos == off) ops14.back().mask |= mask;
                else ops14.push_back({p, off, mask});
            }
        }
        if (p <= P_T2) {
            std::vector<std::pair<u32, u64>> tmp;
            for (int j = 0; j < (int)tiers.t2.size(); ++j) {
                u64 rhs = ((u64)(tiers.t2[j] % p) + p - Rp) % p;
                u64 th = (rhs * invM) % p;
                u32 off = (u32)((th >= t0p) ? (th - t0p) : (th + p - t0p));
                tmp.push_back({off, 1ULL << j});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!opsT2.empty() && opsT2.back().p == p && opsT2.back().pos == off) opsT2.back().mask |= mask;
                else opsT2.push_back({p, off, mask});
            }
        }
        if (p <= P_T3) {
            std::vector<std::pair<u32, u64>> tmp;
            for (int j = 0; j < (int)tiers.t3.size(); ++j) {
                u64 rhs = ((u64)(tiers.t3[j] % p) + p - Rp) % p;
                u64 th = (rhs * invM) % p;
                u32 off = (u32)((th >= t0p) ? (th - t0p) : (th + p - t0p));
                tmp.push_back({off, 1ULL << j});
            }
            std::sort(tmp.begin(), tmp.end());
            for (auto &[off, mask] : tmp) {
                if (!opsT3.empty() && opsT3.back().p == p && opsT3.back().pos == off) opsT3.back().mask |= mask;
                else opsT3.push_back({p, off, mask});
            }
        }
        if (p <= P_G3) {
            std::vector<std::pair<u32, u16>> tmp;
            for (auto &[k, w] : tiers.g3) {
                u64 rhs = ((u64)(k % p) + p - Rp) % p;
                u64 th = (rhs * invM) % p;
                u32 off = (u32)((th >= t0p) ? (th - t0p) : (th + p - t0p));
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
    std::vector<u64> t2_s1(SEG), t2_s2(SEG);
    std::vector<u64> t3_s1(SEG), t3_s2(SEG), t3_s3(SEG);
    std::vector<u16> g3_sc(SEG);

    int thr_tot = 0, thr_bulk = 0, med_bulk = 0, q15_bulk = 0, p01_bulk = 0;
    bool calibrated = false;
    u64 scr = 0, ex = 0, d0c = 0;
    mpz_t cand; mpz_init(cand);

    for (u64 seg_off = 0; seg_off < num_t; seg_off += SEG) {
        u32 len = (u32)std::min<u64>(SEG, num_t - seg_off);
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
            u32 pos = op.pos; int p = op.p; u64 m = op.mask;
            while (pos < len) { t2_s2[pos] |= (t2_s1[pos] & m); t2_s1[pos] |= m; pos += p; }
            op.pos = pos - len;
        }
        for (auto &op : opsT3) {
            u32 pos = op.pos; int p = op.p; u64 m = op.mask;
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

        auto calc = [&](u32 i, int &d14, int &sb, int &st) {
            d14 = __builtin_popcount((unsigned)k14_mask[i]);
            int t2_2 = __builtin_popcountll(t2_s2[i]);
            int t2_1 = __builtin_popcountll(t2_s1[i] & ~t2_s2[i]);
            int t3_3 = __builtin_popcountll(t3_s3[i]);
            int t3_2 = __builtin_popcountll(t3_s2[i] & ~t3_s3[i]);
            int t3_1 = __builtin_popcountll(t3_s1[i] & ~t3_s2[i]);
            sb = 95 * t2_2 + 38 * t2_1 + 92 * t3_3 + 42 * t3_2 + 10 * t3_1 + (int)g3_sc[i];
            st = 36 * d14 + sb;
        };

        if (!calibrated) {
            std::vector<int> vt(len), vb(len);
            for (u32 i = 0; i < len; ++i) { int d14, sb, st; calc(i, d14, sb, st); vt[i] = st; vb[i] = sb; }
            std::sort(vt.begin(), vt.end());
            std::sort(vb.begin(), vb.end());
            thr_tot  = vt[std::max<size_t>(1, len / inv_rate)];
            thr_bulk = vb[std::max<size_t>(1, len / (inv_rate * 2))];
            p01_bulk = vb[std::max<size_t>(1, len / 100)];
            q15_bulk = vb[std::max<size_t>(1, len / 7)];
            med_bulk = vb[len / 2];
            calibrated = true;
        }

        for (u32 i = 0; i < len; ++i) {
            int d14, sb, st; calc(i, d14, sb, st);
            bool d0 = (d14 == 0);
            if (d0) d0c++;
            bool take = (st <= thr_tot) || (sb <= thr_bulk) || d0 ||
                        (d14 == 1 && sb <= med_bulk) ||
                        (d14 == 2 && sb <= q15_bulk) ||
                        (d14 <= 4 && sb <= p01_bulk);
            if (!take) continue;
            scr++;
            u64 tv = t_start + seg_off + i;
            mpz_mul_ui(cand, M, tv);
            mpz_add(cand, cand, R);
            auto r = eval.evaluate(cand, gb, d0 && sb <= med_bulk);
            if (!r.aborted) ex++;
            record_hit(name, cand, tv, r, d14, sb, gb, log_out);
        }
    }
    mpz_clear(cand);
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "DONE M37 " << std::setw(24) << std::left << name << std::right
              << " " << std::fixed << std::setprecision(1) << std::setw(4) << sec << "s"
              << " | scr=" << std::setw(6) << scr << " ex=" << std::setw(3) << ex
              << " | best: N=" << gb.best_N << " b=" << gb.best_bulk << " E=" << gb.best_E
              << " K14=" << gb.best_k14 << " br8=" << gb.best_br8_N << " br10=" << gb.best_br10_N << "\n" << std::flush;
    log_out << "DONE M37 " << name << " sec=" << sec << " scr=" << scr << " ex=" << ex << "\n";
    log_out.flush();
}

int main() {
    init_primes(65536);
    std::ofstream log_out("research/second/descent/bulk_descent_v6.log");
    GlobalBest gb;
    TwoPhaseEvaluator eval(300, 16384, 2500, 65521);

    const std::vector<u64> R2  = {0, 16};
    const std::vector<u64> R5  = {0, 20};
    const std::vector<u64> R7  = {0, 35};
    const std::vector<u64> R29 = {0, 23, 17};
    const std::vector<u64> R31 = {0, 19};
    const std::vector<u64> R37 = {0, 31, 29, 25, 34};
    const std::vector<u64> R41 = {0, 37, 33, 34, 17, 25, 23};
    const std::vector<u64> R43 = {0, 31, 38, 39, 19};

    const u64 M11_23 = 11ULL * 13 * 17 * 19 * 23;
    mpz_t R, M;
    mpz_inits(R, M, nullptr);

    // =========================================================================
    // PHASE 1: M43 (8,400 strict templates x 1,365 pts = 11.47M pts in [1e22, 1e23]!)
    // =========================================================================
    {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<std::pair<u64, u64>> base = {
            {0, 32}, {0, 27}, {0, 25}, {0, 49}, {0, M11_23},
            {0, 29}, {0, 31}, {0, 37}, {0, 41}, {0, 43}
        };
        build_crt_mpz(R, M, base);
        BatchModulusRunner runner(M, 43, 152, 1365, 8192, 4096, 2048);

        std::vector<u64> mods = {32, 25, 49, 29, 31, 37, 41, 43};
        mpz_t basis[8], qm, inv;
        mpz_inits(qm, inv, nullptr);
        for (int i = 0; i < 8; ++i) {
            mpz_init(basis[i]);
            mpz_divexact_ui(qm, M, mods[i]);
            mpz_t mz; mpz_init_set_ui(mz, mods[i]);
            mpz_invert(inv, qm, mz);
            mpz_mul(basis[i], qm, inv);
            mpz_mod(basis[i], basis[i], M);
            mpz_clear(mz);
        }
        mpz_clears(qm, inv, nullptr);

        u64 pts = 0, scr = 0, ex = 0, d0c = 0;
        mpz_t a0, a1, a2, a3, a4, a5, a6, a7;
        mpz_inits(a0, a1, a2, a3, a4, a5, a6, a7, nullptr);
        for (u64 r43 : R43) {
            mpz_mul_ui(a0, basis[7], r43);
            for (u64 r2 : R2) {
                mpz_set(a1, a0); mpz_addmul_ui(a1, basis[0], r2);
                for (u64 r5 : R5) {
                    mpz_set(a2, a1); mpz_addmul_ui(a2, basis[1], r5);
                    for (u64 r7 : R7) {
                        mpz_set(a3, a2); mpz_addmul_ui(a3, basis[2], r7);
                        for (u64 r29 : R29) {
                            mpz_set(a4, a3); mpz_addmul_ui(a4, basis[3], r29);
                            for (u64 r31 : R31) {
                                mpz_set(a5, a4); mpz_addmul_ui(a5, basis[4], r31);
                                for (u64 r37 : R37) {
                                    mpz_set(a6, a5); mpz_addmul_ui(a6, basis[5], r37);
                                    for (u64 r41 : R41) {
                                        mpz_set(a7, a6); mpz_addmul_ui(a7, basis[6], r41);
                                        mpz_mod(R, a7, M);
                                        std::string nm = "M43(" + std::to_string(r2) + "," + std::to_string(r5) + "," +
                                                         std::to_string(r7) + ";" + std::to_string(r37) + "," +
                                                         std::to_string(r41) + "," + std::to_string(r43) + ")";
                                        runner.run_one(nm, R, 80, eval, gb, log_out, pts, scr, ex, d0c);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        for (int i = 0; i < 8; ++i) mpz_clear(basis[i]);
        mpz_clears(a0, a1, a2, a3, a4, a5, a6, a7, nullptr);
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "=== PHASE 1 DONE M43: " << pts << " pts in " << std::fixed << std::setprecision(1) << sec
                  << "s | scr=" << scr << " ex=" << ex << " d0=" << d0c
                  << " | best: N=" << gb.best_N << " b=" << gb.best_bulk << " E=" << gb.best_E
                  << " K14=" << gb.best_k14 << " br8=" << gb.best_br8_N << " br10=" << gb.best_br10_N << " ===\n" << std::flush;
        log_out << "PHASE1 M43 pts=" << pts << " sec=" << sec << " scr=" << scr << " ex=" << ex << "\n";
        log_out.flush();
    }

    // =========================================================================
    // PHASE 2: M41 (ALL 1,680 strict templates x 58,692 pts = 98.60M pts strictly in [1e22, 1e23]!)
    // =========================================================================
    {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<std::pair<u64, u64>> base = {
            {0, 32}, {0, 27}, {0, 25}, {0, 49}, {0, M11_23},
            {0, 29}, {0, 31}, {0, 37}, {0, 41}
        };
        build_crt_mpz(R, M, base);
        BatchModulusRunner runner(M, 41, 6522, 58692, 8192, 4096, 2048);

        std::vector<u64> mods = {32, 25, 49, 29, 31, 37, 41};
        mpz_t basis[7], qm, inv;
        mpz_inits(qm, inv, nullptr);
        for (int i = 0; i < 7; ++i) {
            mpz_init(basis[i]);
            mpz_divexact_ui(qm, M, mods[i]);
            mpz_t mz; mpz_init_set_ui(mz, mods[i]);
            mpz_invert(inv, qm, mz);
            mpz_mul(basis[i], qm, inv);
            mpz_mod(basis[i], basis[i], M);
            mpz_clear(mz);
        }
        mpz_clears(qm, inv, nullptr);

        u64 pts = 0, scr = 0, ex = 0, d0c = 0;
        mpz_t a0, a1, a2, a3, a4, a5, a6;
        mpz_inits(a0, a1, a2, a3, a4, a5, a6, nullptr);
        for (u64 r41 : R41) {
            mpz_mul_ui(a0, basis[6], r41);
            for (u64 r2 : R2) {
                mpz_set(a1, a0); mpz_addmul_ui(a1, basis[0], r2);
                for (u64 r5 : R5) {
                    mpz_set(a2, a1); mpz_addmul_ui(a2, basis[1], r5);
                    for (u64 r7 : R7) {
                        mpz_set(a3, a2); mpz_addmul_ui(a3, basis[2], r7);
                        for (u64 r29 : R29) {
                            mpz_set(a4, a3); mpz_addmul_ui(a4, basis[3], r29);
                            for (u64 r31 : R31) {
                                mpz_set(a5, a4); mpz_addmul_ui(a5, basis[4], r31);
                                for (u64 r37 : R37) {
                                    mpz_set(a6, a5); mpz_addmul_ui(a6, basis[5], r37);
                                    mpz_mod(R, a6, M);
                                    std::string nm = "M41(" + std::to_string(r2) + "," + std::to_string(r5) + "," +
                                                     std::to_string(r7) + ";" + std::to_string(r29) + "," +
                                                     std::to_string(r31) + "," + std::to_string(r37) + "," + std::to_string(r41) + ")";
                                    runner.run_one(nm, R, 150, eval, gb, log_out, pts, scr, ex, d0c);
                                }
                            }
                        }
                    }
                }
            }
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "  [M41 progress r41=" << r41 << " done @ " << std::fixed << std::setprecision(1) << el
                      << "s | pts=" << pts << " ex=" << ex << " | N=" << gb.best_N << " b=" << gb.best_bulk
                      << " E=" << gb.best_E << " K14=" << gb.best_k14 << " br8=" << gb.best_br8_N
                      << " br10=" << gb.best_br10_N << "]\n" << std::flush;
        }
        for (int i = 0; i < 7; ++i) mpz_clear(basis[i]);
        mpz_clears(a0, a1, a2, a3, a4, a5, a6, nullptr);
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "=== PHASE 2 DONE M41: " << pts << " pts in " << std::fixed << std::setprecision(1) << sec
                  << "s | scr=" << scr << " ex=" << ex << " d0=" << d0c
                  << " | best: N=" << gb.best_N << " b=" << gb.best_bulk << " E=" << gb.best_E
                  << " K14=" << gb.best_k14 << " br8=" << gb.best_br8_N << " br10=" << gb.best_br10_N << " ===\n" << std::flush;
        log_out << "PHASE2 M41 pts=" << pts << " sec=" << sec << " scr=" << scr << " ex=" << ex << "\n";
        log_out.flush();
    }

    // =========================================================================
    // PHASE 3: M37 Exact-Tiered Deep 1/100 Pass on ALL 8 zero-penalty B16(r2,r5,r7) + 4 top safe CRT in [1e22, 1e23]
    // =========================================================================
    {
        std::vector<std::tuple<u64,u64,u64,u64,u64,u64>> m37_list;
        for (u64 r2 : R2)
            for (u64 r5 : R5)
                for (u64 r7 : R7)
                    m37_list.push_back({r2, r5, r7, 0, 0, 0});
        m37_list.push_back({16, 20, 0, 0, 0, 34});
        m37_list.push_back({0, 20, 0, 0, 0, 34});
        m37_list.push_back({16, 0, 35, 0, 0, 34});
        m37_list.push_back({0, 20, 35, 0, 0, 34});

        for (auto [r2, r5, r7, r29, r31, r37] : m37_list) {
            std::vector<std::pair<u64, u64>> congs = {
                {r2, 32}, {0, 27}, {r5, 25}, {r7, 49}, {0, M11_23},
                {r29, 29}, {r31, 31}, {r37, 37}
            };
            build_crt_mpz(R, M, congs);
            std::string nm = "B(" + std::to_string(r2) + "," + std::to_string(r5) + "," + std::to_string(r7) +
                             ";" + std::to_string(r37) + ")";
            run_m37_template(nm, R, M, 267376ULL, 2406384ULL, 100, eval, gb, log_out);
        }
    }

    mpz_clears(R, M, nullptr);
    std::cout << "\n======================================================================\n";
    std::cout << "GLOBAL SUMMARY v6: best_N=" << gb.best_N << " best_bulk=" << gb.best_bulk
              << " best_E=" << gb.best_E << " best_K14=" << gb.best_k14 << "/14"
              << " br8_N=" << gb.best_br8_N << " br10_N=" << gb.best_br10_N << "\n";
    std::cout << "======================================================================\n";
    return 0;
}
