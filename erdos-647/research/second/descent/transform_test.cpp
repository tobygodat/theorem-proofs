#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <gmp.h>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using u64 = uint64_t;
using u128 = __uint128_t;

// Strictly single-threaded GMP + fast exact tau evaluator for n up to ~10^30.
static std::vector<int> small_primes;

static void init_primes(int limit) {
    std::vector<uint8_t> comp(limit + 1, 0);
    for (int i = 2; i <= limit; ++i) {
        if (!comp[i]) {
            small_primes.push_back(i);
            if ((int64_t)i * i <= limit)
                for (int j = i * i; j <= limit; j += i) comp[j] = 1;
        }
    }
}

static u64 mul_mod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }

static u64 pow_mod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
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
    for (u64 c = 1; c < 100; ++c) {
        u64 x = 2, y = 2, d = 1;
        auto f = [&](u64 v) { return (mul_mod(v, v, n) + c) % n; };
        while (d == 1) {
            x = f(x); y = f(f(y));
            u64 diff = x > y ? x - y : y - x;
            d = std::gcd(diff, n);
        }
        if (d != n) return d;
    }
    return 1;
}

static void factor_u64(u64 n, std::vector<u64> &out) {
    if (n == 1) return;
    if (is_prime_u64(n)) { out.push_back(n); return; }
    u64 d = pollard_u64(n);
    if (d == 1 || d == n) { out.push_back(n); return; }
    factor_u64(d, out);
    factor_u64(n / d, out);
}

// GMP Pollard-rho for numbers > 2^64
static void pollard_mpz(mpz_t res, const mpz_t n) {
    if (mpz_even_p(n)) { mpz_set_ui(res, 2); return; }
    mpz_t x, y, d, q, ys, tmp;
    mpz_inits(x, y, d, q, ys, tmp, nullptr);
    for (unsigned long c = 1; c < 64; ++c) {
        mpz_set_ui(x, 2);
        mpz_set_ui(y, 2);
        mpz_set_ui(d, 1);
        unsigned long m = 128, r = 1;
        while (mpz_cmp_ui(d, 1) == 0) {
            mpz_set(x, y);
            for (unsigned long i = 0; i < r; ++i) {
                mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            }
            unsigned long k = 0;
            while (k < r && mpz_cmp_ui(d, 1) == 0) {
                mpz_set(ys, y);
                mpz_set_ui(q, 1);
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
        std::vector<u64> f;
        factor_u64(mpz_get_ui(m_in), f);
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
    if (mpz_probab_prime_p(m_in, 20) > 0) return 2;
    // Stack factorization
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
        if (mpz_probab_prime_p(*cur, 20) > 0) {
            char *s = mpz_get_str(nullptr, 10, *cur);
            primes_str.emplace_back(s);
            free(s);
            mpz_clear(*cur); delete[] cur;
            continue;
        }
        mpz_t *d = new mpz_t[1]; mpz_init(*d);
        pollard_mpz(*d, *cur);
        mpz_t *q = new mpz_t[1]; mpz_init(*q);
        mpz_divexact(*q, *cur, *d);
        mpz_clear(*cur); delete[] cur;
        stk.push_back(d);
        stk.push_back(q);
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

struct EvalRes {
    int N_tot = 0;
    int N_bulk = 0;
    int K14_pass = 0;
    int E_max = -999;
    int max_fail_k = 0;
};

// Exact evaluation up to K_eval using fast modular sieve by primes <= B_sieve!
static EvalRes eval_candidate(const mpz_t n, int K_eval = 1500, int B_sieve = 16384) {
    static const int K14_16[14] = {1,2,3,4,5,6,8,9,10,12,16,18,20,24};
    static const int K14_120[14] = {1,2,3,4,5,6,8,9,10,12,18,20,24,120};
    bool is_16 = (mpz_fdiv_ui(n, 16) == 0);
    bool in_k14[200] = {};
    for (int i = 0; i < 14; ++i) in_k14[is_16 ? K14_16[i] : K14_120[i]] = true;

    std::vector<int> tau_sm(K_eval + 1, 1);
    mpz_t *rem = new mpz_t[K_eval + 1];
    for (int k = 1; k <= K_eval; ++k) {
        mpz_init(rem[k]);
        mpz_sub_ui(rem[k], n, k);
    }

    for (int p : small_primes) {
        if (p > B_sieve) break;
        int r = (int)mpz_fdiv_ui(n, p);
        int k0 = (r == 0) ? p : r;
        for (int k = k0; k <= K_eval; k += p) {
            int e = 0;
            while (mpz_divisible_ui_p(rem[k], p)) {
                mpz_divexact_ui(rem[k], rem[k], p);
                ++e;
            }
            if (e) tau_sm[k] *= (e + 1);
        }
    }

    EvalRes res;
    // Only need exact cofactor factorization when tau_sm[k] * 16 > k + 2 (or rem[k] > 1 and could fail!)
    // Actually for B_sieve=16384 and n <= 10^28, rem[k] <= 10^28 has at most 6 prime factors > 16384 (2^6=64).
    // Even safer: if 64 * tau_sm[k] <= k + 2 and rem[k] < 16384^7, can't fail!
    // Check rigorously: max_omega = floor(log(rem)/log(B_sieve)); if (1<<max_omega)*tau_sm[k] <= k+2, SKIP!
    double logB = std::log((double)B_sieve);
    double logN = mpz_sizeinbase(n, 2) * std::log(2.0);
    for (int k = 1; k <= K_eval; ++k) {
        double log_rem = mpz_sizeinbase(rem[k], 2) * std::log(2.0);
        int max_w = (mpz_cmp_ui(rem[k], 1) == 0) ? 0 : (int)std::floor(log_rem / logB);
        int upper_tau = tau_sm[k] * (1 << std::min(max_w, 20));
        if (upper_tau <= k + 2 && (!in_k14[k <= 199 ? k : 0])) continue;
        int tc = tau_cofactor_mpz(rem[k]);
        int full_tau = tau_sm[k] * tc;
        if (full_tau > k + 2) {
            res.N_tot++;
            if (!(k <= 199 && in_k14[k])) res.N_bulk++;
            if (full_tau - k > res.E_max) res.E_max = full_tau - k;
            if (k > res.max_fail_k) res.max_fail_k = k;
        } else {
            if (k <= 199 && in_k14[k]) res.K14_pass++;
        }
    }
    for (int k = 1; k <= K_eval; ++k) mpz_clear(rem[k]);
    delete[] rem;
    return res;
}

int main() {
    init_primes(65536);
    mpz_t n_star, cand;
    mpz_inits(n_star, cand, nullptr);
    mpz_set_str(n_star, "31622476433310344181600", 10);

    std::cout << "=== 1. SANITY CHECK ON n* ===\n";
    auto r0 = eval_candidate(n_star, 1500, 16384);
    std::cout << "n*: N_tot=" << r0.N_tot << " N_bulk=" << r0.N_bulk
              << " K14_pass=" << r0.K14_pass << "/14 E_max=" << r0.E_max
              << " max_fail_k=" << r0.max_fail_k << "\n";

    std::cout << "\n=== 2. TRANSFORM A: PRIME SCALING n' = p * n* (p in [17, 500]) ===\n";
    int best_N = 999, best_p = 0;
    double sum_N = 0; int cnt_p = 0;
    for (int p : small_primes) {
        if (p < 17) continue;
        if (p > 500) break;
        mpz_mul_ui(cand, n_star, p);
        auto r = eval_candidate(cand, 1500, 16384);
        sum_N += r.N_tot; cnt_p++;
        if (r.N_tot < best_N || p <= 61) {
            if (r.N_tot < best_N) { best_N = r.N_tot; best_p = p; }
            std::cout << "  p=" << std::setw(3) << p << ": N_tot=" << std::setw(2) << r.N_tot
                      << " N_bulk=" << std::setw(2) << r.N_bulk
                      << " K14=" << std::setw(2) << r.K14_pass << "/14"
                      << " E=" << std::setw(4) << r.E_max
                      << " max_k=" << r.max_fail_k << "\n";
        }
    }
    std::cout << "Transform A summary (p in [17, 500], " << cnt_p << " primes): mean N_tot="
              << (sum_N / cnt_p) << ", best N_tot=" << best_N << " at p=" << best_p << "\n";

    // 3. Baseline comparison of candidate base moduli (100 random multiples each around 10^22-10^25)
    std::cout << "\n=== 3. BASE LATTICE COMPARISON (100 samples each, exact up to K=1500) ===\n";
    struct Lattice {
        std::string name;
        std::string R_str;
        std::string M_str;
        u64 t_start;
    };
    // safe_prim31 = 2^6 * 3^3 * 5^2 * 7^2 * 11*13*17*19*23*29*31 = 2,021,649,740,510,400 (~2.02e15)
    // safe_prim37_2e6 = safe_prim31 * 37 = 74,801,040,398,884,800 (~7.48e16)
    // safe_prim41_2e6 = safe_prim37_2e6 * 41 = 3,066,842,656,354,276,800 (~3.07e18)
    // safe_prim43_2e6 = safe_prim41_2e6 * 43 = 131,874,234,223,233,902,400 (~1.32e20)
    // safe_prim47_2e6 = safe_prim43_2e6 * 47 = 6,198,089,008,491,993,412,800 (~6.20e21)
    // safe_prim53_2e6 = safe_prim47_2e6 * 53 = 328,498,717,450,075,650,878,400 (~3.28e23)
    // 120-branch mod 256*27*125*49*11*13*17*19*23*29*31*37:
    //   256*27*125*49 = 42,336,000; * (11..37) = 42336000 * 3534022995 = 149,616,397,516,320,000 (~1.50e17)
    //   Let's compute R for 120-branch: n = -8 mod 256, 0 mod 27, -30 mod 125, 0 mod 49*11..37
    mpz_t M120, R120, tmp1, tmp2;
    mpz_inits(M120, R120, tmp1, tmp2, nullptr);
    // Start with R = 658377720 mod 864864000 (from profiles.txt: -8 mod 256, 0 mod 27, -30 mod 125, 0 mod 7*11*13)
    // Lift to 0 mod 49*17*19*23*29*31*37!
    mpz_set_ui(R120, 658377720ULL);
    mpz_set_ui(M120, 864864000ULL);
    u64 extra_facs[] = {7, 17, 19, 23, 29, 31, 37};
    for (u64 q : extra_facs) {
        // want R120 + M120 * k == 0 mod q (if q=7, already 0 mod 7 so lift mod 49!)
        if (q == 7) {
            u64 rem49 = mpz_fdiv_ui(R120, 49);
            u64 m49 = mpz_fdiv_ui(M120, 49);
            // rem49/7 + (m49/7)*k == 0 mod 7
            u64 r7 = rem49 / 7, m7 = m49 / 7;
            u64 inv = pow_mod(m7, 5, 7);
            u64 k = ((7 - r7) % 7) * inv % 7;
            mpz_addmul_ui(R120, M120, k);
            mpz_mul_ui(M120, M120, 7);
        } else {
            u64 rq = mpz_fdiv_ui(R120, q);
            u64 mq = mpz_fdiv_ui(M120, q);
            u64 inv = pow_mod(mq, q - 2, q);
            u64 k = ((q - rq) % q) * inv % q;
            mpz_addmul_ui(R120, M120, k);
            mpz_mul_ui(M120, M120, q);
        }
    }
    char *r120_s = mpz_get_str(nullptr, 10, R120);
    char *m120_s = mpz_get_str(nullptr, 10, M120);

    std::vector<Lattice> lats = {
        {"16-br safe31 (2^6, n~2e20)", "0", "2021649740510400", 100001ULL},
        {"16-br safe37 (2^6, n~2e22)", "0", "74801040398884800", 270001ULL},
        {"16-br safe41 (2^6, n~2e22)", "0", "3066842656354276800", 6601ULL},
        {"16-br safe43 (2^6, n~2e22)", "0", "131874234223233902400", 155ULL},
        {"16-br safe47 (2^6, n~2e22)", "0", "6198089008491993412800", 4ULL},
        {"16-br safe53 (2^6, n~3e24)", "0", "328498717450075650878400", 10ULL},
        {"120-br lift37 (n~2e22)",     r120_s, m120_s, 135001ULL},
    };
    free(r120_s); free(m120_s);

    mpz_t R, M;
    mpz_inits(R, M, nullptr);
    for (const auto &lat : lats) {
        mpz_set_str(R, lat.R_str.c_str(), 10);
        mpz_set_str(M, lat.M_str.c_str(), 10);
        double sN = 0, sB = 0, sK = 0, sE = 0;
        int minN = 999, minB = 999, maxK = 0;
        for (int i = 0; i < 100; ++i) {
            mpz_mul_ui(cand, M, lat.t_start + (u64)i * 1009ULL);
            mpz_add(cand, cand, R);
            auto r = eval_candidate(cand, 1500, 16384);
            sN += r.N_tot; sB += r.N_bulk; sK += r.K14_pass; sE += r.E_max;
            minN = std::min(minN, r.N_tot);
            minB = std::min(minB, r.N_bulk);
            maxK = std::max(maxK, r.K14_pass);
        }
        std::cout << "  " << std::setw(28) << std::left << lat.name << std::right
                  << " | meanN=" << std::fixed << std::setprecision(2) << std::setw(5) << sN/100
                  << " meanBulk=" << std::setw(5) << sB/100
                  << " meanK14=" << std::setw(4) << sK/100
                  << " meanE=" << std::setw(6) << sE/100
                  << " | minN=" << std::setw(2) << minN
                  << " minBulk=" << std::setw(2) << minB
                  << " maxK14=" << maxK << "/14\n";
    }
    mpz_clears(n_star, cand, M120, R120, tmp1, tmp2, R, M, nullptr);
    return 0;
}
