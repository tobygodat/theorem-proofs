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
using i64 = int64_t;

// Fast sieve for tau(n) and lpf(n) up to N_MAX.
// We want N_MAX = 40,000,000 (4e7) so it runs in ~1 second in RAM (~240 MB).
static constexpr int N_MAX = 40000000;

int main() {
    std::vector<uint16_t> tau(N_MAX + 1, 1);
    std::vector<uint8_t> exp_lpf(N_MAX + 1, 0);
    std::vector<int> lpf(N_MAX + 1, 0);

    for (int i = 2; i <= N_MAX; ++i) {
        if (lpf[i] == 0) {
            lpf[i] = i;
            tau[i] = 2;
            exp_lpf[i] = 1;
            if ((i64)i * i <= N_MAX) {
                for (int j = i * i; j <= N_MAX; j += i) {
                    if (lpf[j] == 0) lpf[j] = i;
                }
            }
        } else {
            int p = lpf[i];
            int prev = i / p;
            if (lpf[prev] == p) {
                exp_lpf[i] = exp_lpf[prev] + 1;
                tau[i] = (tau[prev] / (exp_lpf[prev] + 1)) * (exp_lpf[i] + 1);
            } else {
                exp_lpf[i] = 1;
                tau[i] = tau[prev] * 2;
            }
        }
    }

    auto is_y_rough = [&](int u, int y) -> bool {
        if (u <= 1) return true;
        return lpf[u] > y;
    };

    auto smooth_part = [&](int k, int y) -> int {
        int s = 1;
        int x = k;
        while (x > 1 && lpf[x] <= y) {
            s *= lpf[x];
            x /= lpf[x];
        }
        return s;
    };

    std::cout << std::fixed << std::setprecision(6);

    // =========================================================================
    // EXPERIMENT 1: Common-interval sandwich & Shiu tau-size-bias on genuine
    // y-rough integers vs Actual arithmetic on M | n (log-weighted on [X e^{-W}, X])
    // =========================================================================
    struct Config {
        int y;
        int K;
        u64 M;
        int X;
        double W;
    };

    // Build configs where M | n guarantees v_p(n-k) = v_p(k) for all p <= y, k <= K.
    // Config A: y=5, K=200, M = 2^8 * 3^5 * 5^4 = 256 * 243 * 625 = 38,880,000 (too big for 4e7).
    // Better: exact M = prod_{p<=y} p^{floor(log_p K)+1} with smaller K so X/M is huge!
    // Config 1: y=5, K=30 -> 2^5 * 3^4 * 5^3 = 32 * 81 * 125 = 324,000? Let's test K=25: 2^5*3^3*5^3 = 108,000
    // Config 2: y=7, K=48 -> 2^6 * 3^4 * 5^3 * 7^2 = 31,752,000 (too few multiples)
    // Wait: we can also test "safe" M where v_p(n-k)=v_p(k) holds on all k<=K, e.g.:
    //   y=3, K=120: 2^7 * 3^5 = 31,104 (1200+ multiples in [Xe^-W, X])
    //   y=5, K=60:  2^6 * 3^4 * 5^3 = 648,000 (actually 2^6=64>60, 3^4=81>60, 5^3=125>60; 60 multiples)
    //   y=5, K=24:  2^5 * 3^3 * 5^2 = 21,600 (1800+ multiples!)
    //   y=7, K=40:  2^6 * 3^4 * 5^3 * 7^2 -> too big for 4e7; what about y=7, K=15: 2^4*3^3*5^2*7^2 = 529,200
    //   y=5, K=120 with M = lcm(1..24) or exact p^{floor(log_p K)+1}:
    // Let's also run a HUGE-sample test with y=3, K=200 (M=2^8*3^5=62,208) and y=5, K=24 (M=21,600)
    // and y=7, K=24 (M=2^5*3^3*5^2*7^2 = 1,058,400, ~37 multiples, or K=6, M=2^3*3^2*5^2*7^2=88,200).
    // Even better: for y=5, K=50, M = 2^6 * 3^4 * 5^3 = 648,000, let's test X = 40,000,000, W = 3.0!
    // Wait: we want MANY multiples of M in [X e^{-W}, X] so sampling noise is tiny!
    // Let's check:
    //   (1) y=3, K=200, M = 2^8 * 3^5 = 62,208, X = 40,000,000, W = 5.0 (~638 multiples) -> Wait,
    //       with W=5.0, X e^{-W} = 269,518, only ~4 multiples near bottom, 643 total!
    //   (2) y=3, K=60,  M = 2^6 * 3^4 = 5,184,  X = 40,000,000, W = 5.0 (~7,664 multiples!)
    //   (3) y=5, K=24,  M = 2^5 * 3^3 * 5^2 = 21,600, X = 40,000,000, W = 4.0 (~1,818 multiples!)
    //   (4) y=5, K=15,  M = 2^4 * 3^3 * 5^2 = 10,800, X = 40,000,000, W = 4.5 (~3,662 multiples!)
    //   (5) y=7, K=15,  M = 2^4 * 3^3 * 5^2 * 7^2 = 529,200? Wait: for k<=15, 7^2=49>15, so M=529,200.
    //       Wait: for y=7, K=6, M = 2^3*3^2*5^2*7 = 12,600 (7^1 > 6!).
    //   (6) Also test larger K with M = lcm(1..y) * prod_{p<=y} p? No, stick strictly to EXACT alignment M = prod_{p<=y} p^{floor(log_p K)+1}!

    std::vector<Config> configs = {
        {3, 60,  5184,   N_MAX, 5.0},
        {3, 120, 31104,  N_MAX, 4.5},
        {5, 15,  10800,  N_MAX, 4.5},
        {5, 24,  21600,  N_MAX, 4.0},
        {5, 48,  162000, N_MAX, 3.0}, // 2^6*3^4*5^3 = 648000; wait 48: 2^6=64, 3^4=81, 5^3=125 -> 648000!
    };
    // Fix exact M for each config
    for (auto &c : configs) {
        u64 M = 1;
        for (int p = 2; p <= c.y; ++p) {
            if (lpf[p] != p) continue;
            u64 pe = p;
            while (pe <= (u64)c.K) pe *= p;
            M *= pe;
        }
        c.M = M;
    }

    std::cout << "=== TEST 1: GENUINE Y-ROUGH SIZE-CONSTRAINED MODEL vs ACTUAL ARITHMETIC (M | n) ===\n";
    for (const auto &c : configs) {
        int y = c.y, K = c.K, X = c.X;
        u64 M = c.M;
        double W = c.W;
        double A_n = X * std::exp(-W);
        int n_lo = std::max<int>((int)std::ceil(A_n), K + 1);
        int n_hi = X;

        // Precompute s_k, tau_y(k)
        std::vector<int> s_k(K + 1), ty_k(K + 1);
        for (int k = 1; k <= K; ++k) {
            s_k[k] = smooth_part(k, y);
            ty_k[k] = tau[s_k[k]];
        }

        // Exact f_y(T) table up to max tau in N_MAX
        int max_tau = 0;
        for (int i = 1; i <= N_MAX; ++i) if (tau[i] > max_tau) max_tau = tau[i];
        std::vector<int> fy(max_tau + 1, 0);
        for (int k = 1; k <= K; ++k) {
            // tau_y(k) * T > k + 2  <=>  T >= floor((k + 2) / tau_y(k)) + 1
            int T_min = (k + 2) / ty_k[k] + 1;
            if (T_min <= max_tau) fy[T_min]++;
        }
        for (int T = 1; T <= max_tau; ++T) fy[T] += fy[T - 1];

        // 1. Model M_size: exact q_k^{size} on I_k = [X e^{-W}/s_k, X/s_k]
        // Prefix sums for y-rough integers: Z(t) = sum_{u<=t, P-(u)>y} 1/u, F(t) = sum f_y(tau(u))/u
        // Compute q_k^{size} directly per unique s_k (there are very few unique y-smooth s_k <= K!)
        std::vector<int> uniq_s;
        for (int k = 1; k <= K; ++k) uniq_s.push_back(s_k[k]);
        std::sort(uniq_s.begin(), uniq_s.end());
        uniq_s.erase(std::unique(uniq_s.begin(), uniq_s.end()), uniq_s.end());

        // Actually compute q_k^{size} for every k by iterating u in I_cup once!
        int u_cup_lo = std::max(1, (int)std::ceil(A_n / K));
        int u_cup_hi = X;
        int u_cap_lo = std::max(1, (int)std::ceil(A_n));
        int u_cap_hi = X / K;

        // Precompute Z_k and num_k for each k=1..K
        std::vector<double> Z_k(K + 1, 0.0), num_k(K + 1, 0.0);
        std::vector<int> lo_k(K + 1), hi_k(K + 1), thresh_k(K + 1);
        for (int k = 1; k <= K; ++k) {
            lo_k[k] = std::max(1, (int)std::ceil((A_n - k) / s_k[k]));
            hi_k[k] = (X - k) / s_k[k];
            thresh_k[k] = (k + 2) / ty_k[k]; // fail iff tau(u) > thresh_k[k]
        }

        // Prefix sums of 1/u on y-rough integers
        std::vector<double> pref_inv(N_MAX + 1, 0.0);
        double Z_cap = 0.0, Z_cup = 0.0;
        double F_cap = 0.0, F_cup = 0.0;
        double S1_cap = 0.0, S1_cup = 0.0;
        double Q_logtau_sum = 0.0;

        for (int u = 1; u <= N_MAX; ++u) {
            double w = is_y_rough(u, y) ? (1.0 / u) : 0.0;
            pref_inv[u] = pref_inv[u - 1] + w;
            if (w > 0.0) {
                int tu = tau[u];
                if (u >= u_cap_lo && u <= u_cap_hi) {
                    Z_cap += w;
                    F_cap += w * fy[tu];
                    S1_cap += w * tu;
                    Q_logtau_sum += w * tu * std::log((double)tu);
                }
                if (u >= u_cup_lo && u <= u_cup_hi) {
                    Z_cup += w;
                    F_cup += w * fy[tu];
                    S1_cup += w * tu;
                }
            }
        }

        // Exact q_k^{size}: use a sweep over u for each k? K <= 120, so direct loop per unique s_k is super fast!
        // Group k by s_k
        for (int s : uniq_s) {
            std::vector<int> ks;
            int lo_min = N_MAX, hi_max = 0;
            for (int k = 1; k <= K; ++k) {
                if (s_k[k] == s) {
                    ks.push_back(k);
                    lo_min = std::min(lo_min, lo_k[k]);
                    hi_max = std::max(hi_max, hi_k[k]);
                }
            }
            for (int k : ks) Z_k[k] = pref_inv[hi_k[k]] - pref_inv[lo_k[k] - 1];
            for (int u = lo_min; u <= hi_max; ++u) {
                if (!is_y_rough(u, y)) continue;
                int tu = tau[u];
                double w = 1.0 / u;
                for (int k : ks) {
                    if (u >= lo_k[k] && u <= hi_k[k] && tu > thresh_k[k]) {
                        num_k[k] += w;
                    }
                }
            }
        }

        std::vector<double> q_size(K + 1, 0.0);
        double mean_size = 0.0, var_size = 0.0, log_surv_size = 0.0;
        for (int k = 1; k <= K; ++k) {
            q_size[k] = num_k[k] / Z_k[k];
            mean_size += q_size[k];
            var_size += q_size[k] * (1.0 - q_size[k]);
            log_surv_size += std::log(std::max(1e-300, 1.0 - q_size[k]));
        }

        // Compute exact Poisson-binomial PMF of N_K under M_size
        std::vector<double> pmf_size(K + 1, 0.0);
        pmf_size[0] = 1.0;
        for (int k = 1; k <= K; ++k) {
            double q = q_size[k];
            for (int j = k; j >= 1; --j) {
                pmf_size[j] = pmf_size[j] * (1.0 - q) + pmf_size[j - 1] * q;
            }
            pmf_size[0] *= (1.0 - q);
        }

        // 2. Actual arithmetic on M | n in [n_lo, n_hi], log-weighted by 1/n
        double W_arith = 0.0;
        double mean_arith = 0.0, m2_arith = 0.0;
        std::vector<double> A_k(K + 1, 0.0);
        std::vector<double> pmf_arith(K + 1, 0.0);
        int count_n = 0;

        // First multiple of M >= n_lo
        u64 first_n = ((n_lo + M - 1) / M) * M;
        for (u64 n = first_n; n <= (u64)n_hi; n += M) {
            double wn = 1.0 / (double)n;
            W_arith += wn;
            count_n++;
            int nk = 0;
            for (int k = 1; k <= K; ++k) {
                if (tau[n - k] > k + 2) {
                    nk++;
                    A_k[k] += wn;
                }
            }
            mean_arith += wn * nk;
            m2_arith += wn * nk * nk;
            pmf_arith[nk] += wn;
        }
        mean_arith /= W_arith;
        double var_arith = m2_arith / W_arith - mean_arith * mean_arith;
        for (int k = 1; k <= K; ++k) A_k[k] /= W_arith;
        for (int j = 0; j <= K; ++j) pmf_arith[j] /= W_arith;

        // Max marginal discrepancy |A_k - q_k^{size}|
        double max_marg_diff = 0.0, l1_marg_diff = 0.0;
        for (int k = 1; k <= K; ++k) {
            double d = std::abs(A_k[k] - q_size[k]);
            max_marg_diff = std::max(max_marg_diff, d);
            l1_marg_diff += d;
        }

        // Sandwich bounds using V(y)*W = Z_1
        double V_y = 1.0;
        for (int p = 2; p <= y; ++p) if (lpf[p] == p) V_y *= (1.0 - 1.0 / p);
        double sand_lo = F_cap / (V_y * W);
        double sand_hi = F_cup / (V_y * W);

        std::cout << "\nConfig y=" << y << ", K=" << K << ", M=" << M
                  << ", X=" << X << ", W=" << W << " (multiples=" << count_n << ")\n";
        std::cout << "  Sandwich [F_cap/(V*W), F_cup/(V*W)] = [" << sand_lo << ", " << sand_hi << "]\n";
        std::cout << "  Model M_size E[N_K] = " << mean_size << ", Var[N_K] = " << var_size << "\n";
        std::cout << "  ACTUAL arith E[N_K] = " << mean_arith << ", Var[N_K] = " << var_arith
                  << "  (ratio Var_arith/Var_size = " << (var_arith / var_size) << ")\n";
        std::cout << "  Net off-diag cov (Var_arith - sum A_k(1-A_k)): ";
        double indep_var_arith = 0.0;
        for (int k = 1; k <= K; ++k) indep_var_arith += A_k[k] * (1.0 - A_k[k]);
        std::cout << (var_arith - indep_var_arith) << "\n";
        std::cout << "  Marginal match: max|A_k - q_k| = " << max_marg_diff
                  << ", sum|A_k - q_k| = " << l1_marg_diff << "\n";
        std::cout << "  Q_cap E[log tau] / log(V*L) = "
                  << (Q_logtau_sum / S1_cap) / std::log(V_y * std::log((double)X))
                  << "  (asymptotic 2*log 2 = " << (2.0 * std::log(2.0)) << ")\n";

        // Compare lower tail CDF: P(N_K <= m)
        double cdf_a = 0.0, cdf_s = 0.0;
        std::cout << "  Lower tail P(N_K <= m)  [Actual vs M_size]:\n";
        for (int m = 0; m <= std::min(K, (int)mean_size + 2); ++m) {
            cdf_a += pmf_arith[m];
            cdf_s += pmf_size[m];
            if (cdf_s >= 1e-4 || cdf_a > 0) {
                std::cout << "    m=" << std::setw(2) << m
                          << ": actual=" << std::setw(9) << cdf_a
                          << "  model=" << std::setw(9) << cdf_s
                          << "  ratio=" << (cdf_s > 0 ? cdf_a / cdf_s : 0.0) << "\n";
            }
        }
    }

    // =========================================================================
    // EXPERIMENT 2: Conditioned on M | n AND n - 1 prime (Theorem B test!)
    // Check both tail k > K AND prefix N_K on n = M*t with n - 1 prime.
    // =========================================================================
    std::cout << "\n=== TEST 2: ACTUAL INTEGERS WITH M | n AND n - 1 PRIME (THEOREM B CHECK) ===\n";
    for (int idx = 0; idx < 4; ++idx) {
        const auto &c = configs[idx];
        u64 M = c.M;
        int K = c.K;
        int n_lo = N_MAX / 2;
        int n_hi = N_MAX;
        u64 first_n = ((n_lo + M - 1) / M) * M;

        int total_all = 0, total_p1 = 0;
        int tail_fail_all = 0, tail_fail_p1 = 0;
        double sum_NK_all = 0, sum_NK_p1 = 0;
        double sum_NK_no1_all = 0, sum_NK_no1_p1 = 0;

        for (u64 n = first_n; n <= (u64)n_hi; n += M) {
            total_all++;
            bool p1 = (lpf[n - 1] == (int)(n - 1));
            if (p1) total_p1++;

            int nk = 0, nk_no1 = 0;
            for (int k = 1; k <= K; ++k) {
                if (tau[n - k] > k + 2) {
                    nk++;
                    if (k > 1) nk_no1++;
                }
            }
            // Check tail k > K up to max_tau (for N_MAX=4e7, max tau <= 1024)
            bool tfail = false;
            for (int k = K + 1; k <= 1200 && k < (int)n; ++k) {
                if (tau[n - k] > k + 2) { tfail = true; break; }
            }
            if (tfail) tail_fail_all++;
            sum_NK_all += nk;
            sum_NK_no1_all += nk_no1;
            if (p1) {
                if (tfail) tail_fail_p1++;
                sum_NK_p1 += nk;
                sum_NK_no1_p1 += nk_no1;
            }
        }
        std::cout << "y=" << c.y << ", K=" << K << ", M=" << M
                  << " on (2e7, 4e7]: all=" << total_all << " (p1=" << total_p1 << ")\n";
        std::cout << "  Tail failure rate (k>K): all=" << (double)tail_fail_all / total_all
                  << ", conditioned on n-1 prime=" << (total_p1 ? (double)tail_fail_p1 / total_p1 : 0.0) << "\n";
        std::cout << "  Mean N_{2..K}:           all=" << sum_NK_no1_all / total_all
                  << ", conditioned on n-1 prime=" << (total_p1 ? sum_NK_no1_p1 / total_p1 : 0.0) << "\n";
    }

    return 0;
}
