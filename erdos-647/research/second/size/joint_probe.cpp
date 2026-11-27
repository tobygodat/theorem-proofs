#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

using u64 = uint64_t;
using u128 = __uint128_t;
using i64 = int64_t;

// Exact segmented sieve for tau(n - k) across n = M * t for t in [t_lo, t_lo + Nt)
// and k in [1, K], up to n <= 10^13 (sqrt(n) <= 3.17e6, super fast!).
static u64 mod_pow(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = (u128)r * a % m;
        a = (u128)a * a % m;
        e >>= 1;
    }
    return r;
}

static bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = mod_pow(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = (u128)x * x % n;
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

// Compute exact tau(x) given all primes <= B already divided out?
// Even simpler: sieve primes up to P_MAX = 3,200,000; any remaining cofactor <= 10^13
// has at most 1 prime factor (if > 1, it's prime since P_MAX^2 > 1.024e13)!
static constexpr int P_MAX = 3200000;

int main() {
    // 1. Sieve primes up to P_MAX
    std::vector<uint8_t> is_comp(P_MAX + 1, 0);
    std::vector<int> primes;
    primes.reserve(240000);
    for (int i = 2; i <= P_MAX; ++i) {
        if (!is_comp[i]) {
            primes.push_back(i);
            if ((i64)i * i <= P_MAX) {
                for (int j = i * i; j <= P_MAX; j += i) is_comp[j] = 1;
            }
        }
    }

    auto smooth_part = [&](int k, int y) -> int {
        int s = 1, x = k;
        for (int p : primes) {
            if (p > y) break;
            while (x % p == 0) { s *= p; x /= p; }
        }
        return s;
    };

    auto tau_small = [&](int x) -> int {
        int t = 1;
        for (int p : primes) {
            if (p * p > x) break;
            int e = 0;
            while (x % p == 0) { x /= p; ++e; }
            if (e) t *= (e + 1);
        }
        if (x > 1) t *= 2;
        return t;
    };

    struct ExpCfg {
        int y;
        int K;
        int H_split; // split tight (k <= H_split) vs bulk (k > H_split)
        u64 M;
        u64 t_lo;
        int Nt;
    };

    // Exact alignment M = prod_{p<=y} p^{floor(log_p K)+1}
    // Config 1: y=7,  K=120 -> 2^7*3^5*5^3*7^3 = 1,333,584,000 (~1.33e9). Nt=5000 -> n in [2e12, 8.67e12]
    // Config 2: y=11, K=48  -> 2^6*3^4*5^3*7^2*11^2 = 3,841,992,000 (~3.84e9). Nt=2000 -> n in [2e12, 9.68e12]
    // Config 3: y=11, K=80  -> 2^7*3^4*5^3*7^3*11^2 = 53,787,888,000 -> too few below 1e13;
    //   use K=48 for y=11, and y=13, K=24 -> 2^5*3^3*5^2*7^2*11^2*13^2 = 21,648,376,800 (~2.16e10) -> Nt=400!
    // Config 4: y=5,  K=200 -> 2^8*3^5*5^4 = 38,880,000 (~3.89e7). Nt=20000 -> n in [8e11, 1.56e12] (or [5e12, 5.78e12])!
    std::vector<ExpCfg> cfgs = {
        {5,  200, 12, 38880000ULL,      130000ULL, 10000}, // n in [5.05e12, 5.44e12]
        {7,  120, 12, 1333584000ULL,    3800ULL,   3500},  // n in [5.07e12, 9.73e12]
        {11, 48,  12, 3841992000ULL,    1000ULL,   1600},  // n in [3.84e12, 9.99e12]
        {13, 24,  12, 21648376800ULL,   100ULL,    360},   // n in [2.16e12, 9.96e12]
    };

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "=== JOINT FACTORIZATION & LOWER-TAIL PROBE AT X ~ 10^13 ===\n";

    for (const auto &cfg : cfgs) {
        int y = cfg.y, K = cfg.K, Nt = cfg.Nt;
        u64 M = cfg.M, t_lo = cfg.t_lo;
        // Verify M*t_hi <= P_MAX^2
        u64 n_hi = M * (t_lo + Nt - 1);
        if (n_hi > (u64)P_MAX * (u64)P_MAX) {
            std::cerr << "Error: n_hi exceeds P_MAX^2\n";
            return 1;
        }

        std::vector<int> s_k(K + 1), ty_k(K + 1);
        for (int k = 1; k <= K; ++k) {
            s_k[k] = smooth_part(k, y);
            ty_k[k] = tau_small(s_k[k]);
        }

        // For each (i, k), store remaining cofactor rem[i*K + (k-1)] and tau_rough[i*K + (k-1)]
        std::vector<u64> rem((size_t)Nt * K);
        std::vector<uint16_t> t_rough((size_t)Nt * K, 1);

        for (int i = 0; i < Nt; ++i) {
            u64 n = M * (t_lo + i);
            for (int k = 1; k <= K; ++k) {
                rem[(size_t)i * K + (k - 1)] = (n - k) / s_k[k];
            }
        }

        // Sieve all primes p > y up to P_MAX!
        // For each prime p > y (coprime to M), solve M * t === k (mod p)
        // Let invM = M^{-1} mod p. Then t === k * invM (mod p).
        for (int p : primes) {
            if (p <= y) continue;
            u64 Mp = M % p;
            if (Mp == 0) continue;
            u64 invM = mod_pow(Mp, p - 2, p);
            u64 t0p = t_lo % p;
            u64 cur = invM; // k * invM mod p for k = 1
            for (int k = 1; k <= K; ++k) {
                u64 offset = (cur >= t0p) ? (cur - t0p) : (cur + p - t0p);
                for (u64 i = offset; i < (u64)Nt; i += p) {
                    size_t idx = (size_t)i * K + (k - 1);
                    u64 v = rem[idx];
                    int e = 0;
                    while (v % p == 0) { v /= p; ++e; }
                    if (e) {
                        rem[idx] = v;
                        t_rough[idx] *= (e + 1);
                    }
                }
                cur += invM;
                if (cur >= (u64)p) cur -= p;
            }
        }

        // Finish remaining cofactor (> P_MAX => prime since <= P_MAX^2!)
        // Also compute exact indicators E_{i, k}
        std::vector<uint8_t> fail((size_t)Nt * K, 0);
        std::vector<int> NK_all(Nt, 0), NK_tight(Nt, 0), NK_bulk(Nt, 0);
        std::vector<double> A_k(K + 1, 0.0);
        std::vector<int> p1_prime(Nt, 0), p2_prime(Nt, 0);

        for (int i = 0; i < Nt; ++i) {
            for (int k = 1; k <= K; ++k) {
                size_t idx = (size_t)i * K + (k - 1);
                if (rem[idx] > 1) t_rough[idx] *= 2;
                int full_tau = ty_k[k] * (int)t_rough[idx];
                if (k == 1 && t_rough[idx] == 2) p1_prime[i] = 1;
                if (k == 2 && t_rough[idx] == 2) p2_prime[i] = 1;
                if (full_tau > k + 2) {
                    fail[idx] = 1;
                    A_k[k] += 1.0;
                    NK_all[i]++;
                    if (k <= cfg.H_split) NK_tight[i]++;
                    else NK_bulk[i]++;
                }
            }
        }
        for (int k = 1; k <= K; ++k) A_k[k] /= Nt;

        auto mean_var = [&](const std::vector<int> &v) -> std::pair<double, double> {
            double s = 0, s2 = 0;
            for (int x : v) { s += x; s2 += (double)x * x; }
            s /= v.size();
            return {s, s2 / v.size() - s * s};
        };

        auto [m_all, v_all] = mean_var(NK_all);
        auto [m_t, v_t] = mean_var(NK_tight);
        auto [m_b, v_b] = mean_var(NK_bulk);

        double iv_all = 0, iv_t = 0, iv_b = 0;
        for (int k = 1; k <= K; ++k) {
            double q = A_k[k] * (1.0 - A_k[k]);
            iv_all += q;
            if (k <= cfg.H_split) iv_t += q;
            else iv_b += q;
        }
        double cov_tb = 0.0;
        for (int i = 0; i < Nt; ++i) cov_tb += (NK_tight[i] - m_t) * (NK_bulk[i] - m_b);
        cov_tb /= Nt;

        // Pairwise covariance stratified by whether k2 - k1 has a prime factor > y!
        double cov_shared_prime = 0.0, cov_smooth_diff = 0.0;
        int cnt_shared = 0, cnt_smooth = 0;
        for (int k1 = 1; k1 <= K; ++k1) {
            for (int k2 = k1 + 1; k2 <= K; ++k2) {
                double joint = 0.0;
                for (int i = 0; i < Nt; ++i) {
                    if (fail[(size_t)i * K + (k1 - 1)] && fail[(size_t)i * K + (k2 - 1)]) joint += 1.0;
                }
                double c = joint / Nt - A_k[k1] * A_k[k2];
                int diff = k2 - k1;
                if (smooth_part(diff, y) < diff) {
                    cov_shared_prime += 2.0 * c;
                    cnt_shared++;
                } else {
                    cov_smooth_diff += 2.0 * c;
                    cnt_smooth++;
                }
            }
        }

        // Exact Poisson-binomial PMF from empirical marginals A_k (isolating PURE joint dependence!)
        std::vector<double> pmf_ind(K + 1, 0.0), pmf_act(K + 1, 0.0);
        pmf_ind[0] = 1.0;
        for (int k = 1; k <= K; ++k) {
            double q = A_k[k];
            for (int j = k; j >= 1; --j) pmf_ind[j] = pmf_ind[j] * (1.0 - q) + pmf_ind[j - 1] * q;
            pmf_ind[0] *= (1.0 - q);
        }
        for (int i = 0; i < Nt; ++i) pmf_act[NK_all[i]] += 1.0 / Nt;

        // Also bulk-only Poisson-binomial PMF vs actual bulk PMF
        std::vector<double> pmf_b_ind(K + 1, 0.0), pmf_b_act(K + 1, 0.0);
        pmf_b_ind[0] = 1.0;
        for (int k = cfg.H_split + 1; k <= K; ++k) {
            double q = A_k[k];
            for (int j = K; j >= 1; --j) pmf_b_ind[j] = pmf_b_ind[j] * (1.0 - q) + pmf_b_ind[j - 1] * q;
            pmf_b_ind[0] *= (1.0 - q);
        }
        for (int i = 0; i < Nt; ++i) pmf_b_act[NK_bulk[i]] += 1.0 / Nt;

        // Conditioned on n-1 prime (A_1) and on (n-1, (n-2)/2) both prime (A_2)
        int c1 = 0, c2 = 0;
        double m_b_given_p1 = 0, m_b_given_p2 = 0;
        for (int i = 0; i < Nt; ++i) {
            if (p1_prime[i]) { c1++; m_b_given_p1 += NK_bulk[i]; }
            if (p1_prime[i] && p2_prime[i]) { c2++; m_b_given_p2 += NK_bulk[i]; }
        }

        double L_mid = std::log((double)M * (t_lo + Nt / 2.0));
        std::cout << "\nConfig y=" << y << ", K=" << K << ", H_split=" << cfg.H_split
                  << ", M=" << M << ", Nt=" << Nt << ", L=" << L_mid << "\n";
        std::cout << "  ALL  (1.." << K << "): mean=" << m_all
                  << ", Var_act=" << v_all << " vs Var_ind=" << iv_all
                  << " (ratio=" << v_all / iv_all << ", net_cov=" << (v_all - iv_all) << ")\n";
        std::cout << "  TIGHT(1.." << cfg.H_split << "): mean=" << m_t
                  << ", Var_act=" << v_t << " vs Var_ind=" << iv_t
                  << " (ratio=" << v_t / iv_t << ", net_cov=" << (v_t - iv_t) << ")\n";
        std::cout << "  BULK (" << (cfg.H_split+1) << ".." << K << "): mean=" << m_b
                  << ", Var_act=" << v_b << " vs Var_ind=" << iv_b
                  << " (ratio=" << v_b / iv_b << ", net_cov=" << (v_b - iv_b) << ")\n";
        std::cout << "  Cross Cov(TIGHT, BULK) = " << cov_tb << "\n";
        std::cout << "  Pairwise cov breakdown: shared-prime pairs (" << cnt_shared << ") sum=" << cov_shared_prime
                  << "; smooth-diff pairs (" << cnt_smooth << ") sum=" << cov_smooth_diff << "\n";
        std::cout << "  Conditioned on A_1 (n-1 prime, n=" << c1 << "): E[N_bulk | A_1] = "
                  << (c1 ? m_b_given_p1 / c1 : 0.0) << " vs uncond " << m_b << "\n";
        std::cout << "  Conditioned on A_2 (SG pair,   n=" << c2 << "): E[N_bulk | A_2] = "
                  << (c2 ? m_b_given_p2 / c2 : 0.0) << " vs uncond " << m_b << "\n";

        std::cout << "  BULK-ONLY lower tail P(N_bulk <= m) [Actual vs Indep-Marginals]:\n";
        double ca = 0, ci = 0;
        for (int m = 0; m <= std::min(K, (int)m_b); ++m) {
            ca += pmf_b_act[m];
            ci += pmf_b_ind[m];
            if (ci >= 1e-3 || ca > 0) {
                std::cout << "    m=" << std::setw(2) << m
                          << ": act=" << std::setw(8) << ca
                          << "  ind=" << std::setw(8) << ci
                          << "  ratio=" << (ci > 0 ? ca / ci : 0.0) << "\n";
            }
        }
    }
    return 0;
}
