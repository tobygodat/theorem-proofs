// Single-threaded exact first-death analyzer for the strong complete sieve 2*B_d
// on dyadic physical intervals I = (X, 2X].
// Verifies the exact (d, t) forced-endpoint + tie-multiplicity identity against
// direct brute force on small intervals, then measures exact prime/prime-power/composite
// death budgets, hazard rates, tight-shift counts, (d, t) distributions, and ties.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>

static std::vector<uint8_t> classify_d(int D) {
    // 0 = 1, 1 = prime, 2 = prime power p^e (e>=2), 3 = composite non-prime-power
    std::vector<int> spf(D + 1, 0);
    for (int i = 2; i <= D; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= D) {
                for (int j = i * i; j <= D; j += i)
                    if (!spf[j]) spf[j] = i;
            }
        }
    }
    std::vector<uint8_t> kind(D + 1, 0);
    for (int d = 2; d <= D; ++d) {
        int p = spf[d];
        if (p == d) {
            kind[d] = 1;
        } else {
            int tmp = d;
            while (tmp % p == 0) tmp /= p;
            kind[d] = (tmp == 1) ? 2 : 3;
        }
    }
    return kind;
}

static void verify_bruteforce(int X, int D) {
    // Compare incremental (d, t) first-death sweep against direct definition of S^str(d)
    int m_lo = std::max(1, X - 2 * D - 5);
    int m_hi = 2 * X;
    int m_len = m_hi - m_lo + 1;
    std::vector<uint16_t> B(m_len, 0);
    std::vector<int> death_d(X + 1, 0);     // index i = n - X (1..X)
    std::vector<int> death_mult(X + 1, 0);

    for (int d = 1; d <= D; ++d) {
        int first_m = ((m_lo + d - 1) / d) * d;
        for (int m = first_m; m <= m_hi; m += d) {
            int b = B[m - m_lo]; // B_{d-1}(m)
            B[m - m_lo] = b + 1;
            for (int eps = 0; eps <= 1; ++eps) {
                int k = 2 * b - 2 + eps;
                if (k < 1) continue;
                int n = m + k;
                if (n > X && n <= 2 * X) {
                    int idx = n - X;
                    if (death_d[idx] == 0) {
                        death_d[idx] = d;
                        death_mult[idx] = 1;
                    } else if (death_d[idx] == d) {
                        death_mult[idx] += 1;
                    }
                }
            }
        }
    }

    // Brute force check for every n in (X, 2X]
    for (int n = X + 1; n <= 2 * X; ++n) {
        int bf_d = 0;
        int bf_mult = 0;
        for (int d = 1; d <= D; ++d) {
            int fails = 0;
            for (int k = 1; k < n && k <= 2 * d - 1; ++k) {
                int m = n - k;
                int cnt = 0;
                for (int j = 1; j <= d && j <= m; ++j)
                    if (m % j == 0) ++cnt;
                if (2 * cnt > k + 2) ++fails;
            }
            if (fails > 0) {
                bf_d = d;
                bf_mult = fails;
                break;
            }
        }
        int idx = n - X;
        if (death_d[idx] != bf_d || death_mult[idx] != bf_mult) {
            std::cerr << "MISMATCH at n=" << n << ": fast=(" << death_d[idx]
                      << "," << death_mult[idx] << ") bf=(" << bf_d << "," << bf_mult << ")\n";
            std::exit(1);
        }
    }
    std::cout << "[VERIFIED] Brute-force exact match on I=(" << X << ", " << 2 * X
              << "] through D=" << D << " (both first-death d and tie multiplicity W_d(n)).\n";
}

struct Stats {
    long long X;
    int D;
};

static void run_interval(long long X, int D_override = 0, bool print_detail = true) {
    int D = (D_override > 0) ? D_override : (int)std::floor(std::sqrt((double)(2 * X)));
    long long m_lo = std::max(1LL, X - 2LL * D - 10);
    long long m_hi = 2 * X;
    size_t m_len = (size_t)(m_hi - m_lo + 1);

    std::vector<uint16_t> B(m_len, 0);
    std::vector<int32_t> death_d((size_t)X + 1, 0);
    std::vector<uint16_t> death_mult((size_t)X + 1, 0);

    auto kind = classify_d(D);

    long long alive = X;
    long long deaths_kind[4] = {0, 0, 0, 0};
    double hazard_sum_kind[4] = {0.0, 0.0, 0.0, 0.0};
    double d_hazard_sum_kind[4] = {0.0, 0.0, 0.0, 0.0};
    long long count_d_kind[4] = {0, 0, 0, 0};
    long long total_ties_ge2 = 0;
    int max_tie_d = 0;
    int max_W = 0;
    long long total_odd_k_deaths = 0;
    long long total_even_k_deaths = 0;
    long long total_k1_deaths = 0;
    long long max_death_k = 0;

    // Dyadic buckets in d: [2^j, 2^{j+1})
    const int MAXB = 25;
    long long b_deaths[MAXB][4] = {{0}};
    double b_haz[MAXB][4] = {{0}};
    long long b_alive_start[MAXB] = {0};
    long long b_alive_end[MAXB] = {0};
    long long b_ties[MAXB] = {0};
    long long b_d_cnt[MAXB][4] = {{0}};
    double b_invd[MAXB][4] = {{0}};

    // Also track for d >= 16: deaths by B_{d-1}(dt) and by whether d <= sqrt(m) vs d > sqrt(m)
    long long deaths_d_gt_16 = 0;
    long long deaths_small_k_le_log2X = 0;
    long long deaths_p_k1 = 0; // prime d killing at k=1
    double log2X = std::log((double)(2 * X));

    std::vector<int> touched;
    touched.reserve(4096);

    for (int d = 1; d <= D; ++d) {
        int bkt = 0;
        {
            int tmp = d;
            while (tmp >>= 1) ++bkt;
        }
        if (bkt < MAXB && b_alive_start[bkt] == 0 && d == (1 << bkt)) {
            b_alive_start[bkt] = alive;
        }

        long long alive_before = alive;
        touched.clear();

        long long first_m = ((m_lo + d - 1) / d) * d;
        for (long long m = first_m; m <= m_hi; m += d) {
            int b = B[(size_t)(m - m_lo)];
            B[(size_t)(m - m_lo)] = (uint16_t)(b + 1);
            if (d >= 3) {
                // Only one parity can match even n!
                int eps = (int)(m & 1LL);
                int k = 2 * b - 2 + eps;
                if (k >= 1) {
                    long long n = m + k;
                    if (n > X && n <= 2 * X) {
                        size_t idx = (size_t)(n - X);
                        if (death_d[idx] == 0) {
                            death_d[idx] = d;
                            death_mult[idx] = 1;
                            touched.push_back((int)idx);
                            if (k & 1) ++total_odd_k_deaths; else ++total_even_k_deaths;
                            if (k == 1) {
                                ++total_k1_deaths;
                                if (kind[d] == 1) ++deaths_p_k1;
                            }
                            if (k > max_death_k) max_death_k = k;
                            if (d >= 16) {
                                ++deaths_d_gt_16;
                                if (k <= log2X * log2X) ++deaths_small_k_le_log2X;
                            }
                        } else if (death_d[idx] == d) {
                            death_mult[idx] += 1;
                        }
                    }
                }
            } else {
                for (int eps = 0; eps <= 1; ++eps) {
                    int k = 2 * b - 2 + eps;
                    if (k < 1) continue;
                    long long n = m + k;
                    if (n > X && n <= 2 * X) {
                        size_t idx = (size_t)(n - X);
                        if (death_d[idx] == 0) {
                            death_d[idx] = d;
                            death_mult[idx] = 1;
                            touched.push_back((int)idx);
                        } else if (death_d[idx] == d) {
                            death_mult[idx] += 1;
                        }
                    }
                }
            }
        }

        long long dead_now = (long long)touched.size();
        alive -= dead_now;
        int ties_now = 0;
        for (int idx : touched) {
            if (death_mult[idx] >= 2) {
                ++ties_now;
                ++total_ties_ge2;
                if (d > max_tie_d) max_tie_d = d;
                if (death_mult[idx] > max_W) max_W = death_mult[idx];
            }
        }

        int kd = kind[d];
        deaths_kind[kd] += dead_now;
        ++count_d_kind[kd];
        double lam = (alive_before > 0) ? ((double)dead_now / (double)alive_before) : 0.0;
        if (d >= 16) {
            hazard_sum_kind[kd] += lam;
            d_hazard_sum_kind[kd] += d * lam;
        }
        if (bkt < MAXB) {
            b_deaths[bkt][kd] += dead_now;
            b_haz[bkt][kd] += lam;
            b_ties[bkt] += ties_now;
            b_d_cnt[bkt][kd] += 1;
            b_invd[bkt][kd] += 1.0 / d;
            b_alive_end[bkt] = alive;
        }

        if (print_detail && d <= 40) {
            std::printf("  d=%2d (%c): alive_in=%10lld  dead=%9lld  ties=%4d  lam=%.6f  d*lam=%.4f  alive_out=%10lld\n",
                        d, "1PQC"[kd], alive_before, dead_now, ties_now, lam, d * lam, alive);
        }
    }

    std::printf("\n=== SUMMARY for I = (%lld, %lld], D = %d (sqrt(2X)=%.1f) ===\n",
                X, 2 * X, D, std::sqrt((double)(2 * X)));
    std::printf("Final survivors in I cap S^str(D): %lld\n", alive);
    std::printf("Total ties (W_d >= 2): %lld | max_tie_d = %d | max W_d = %d\n",
                total_ties_ge2, max_tie_d, max_W);
    std::printf("For d>=3 deaths: odd-k = %lld, even-k = %lld, k=1 total = %lld (at prime d: %lld), max_k = %lld\n",
                total_odd_k_deaths, total_even_k_deaths, total_k1_deaths, deaths_p_k1, max_death_k);
    std::printf("Sum of hazard lam_d for 16 <= d <= %d (log(D/16)=%.4f):\n", D, std::log((double)D / 16.0));
    double tot_haz = hazard_sum_kind[1] + hazard_sum_kind[2] + hazard_sum_kind[3];
    std::printf("  Primes (P):         sum(lam)=%.5f (%.1f%%)\n",
                hazard_sum_kind[1], 100.0 * hazard_sum_kind[1] / std::max(1e-12, tot_haz));
    std::printf("  Prime powers (Q):   sum(lam)=%.5f (%.1f%%)\n",
                hazard_sum_kind[2], 100.0 * hazard_sum_kind[2] / std::max(1e-12, tot_haz));
    std::printf("  Composites (C):     sum(lam)=%.5f (%.1f%%)\n",
                hazard_sum_kind[3], 100.0 * hazard_sum_kind[3] / std::max(1e-12, tot_haz));
    std::printf("  TOTAL:              sum(lam)=%.5f | sum(lam)/log(D/16) = %.5f (cf. 2*kappa = 1.48200)\n",
                tot_haz, tot_haz / std::max(1e-12, std::log((double)D / 16.0)));

    std::printf("\nDyadic d-buckets [2^j, 2^{j+1}):\n");
    std::printf("  %-11s %10s %10s %8s %8s %8s | %7s %7s %7s %7s | %6s %7s\n",
                "d-range", "alive_in", "alive_out", "dead_P", "dead_Q", "dead_C",
                "haz_P", "haz_Q", "haz_C", "haz_TOT", "ties", "eff_2k");
    for (int j = 2; j < MAXB; ++j) {
        int lo = 1 << j;
        if (lo > D) break;
        int hi = std::min(D, (1 << (j + 1)) - 1);
        double hp = b_haz[j][1], hq = b_haz[j][2], hc = b_haz[j][3], ht = hp + hq + hc;
        double logw = std::log((double)(hi + 1) / (double)lo);
        double eff2k = (logw > 0) ? (ht / logw) : 0.0;
        std::printf("  [%5d,%5d] %10lld %10lld %8lld %8lld %8lld | %7.4f %7.4f %7.4f %7.4f | %6lld %7.4f\n",
                    lo, hi, b_alive_start[j], b_alive_end[j],
                    b_deaths[j][1], b_deaths[j][2], b_deaths[j][3],
                    hp, hq, hc, ht, b_ties[j], eff2k);
    }

    // Check max d with alive > 0
    int max_surv_d = 0;
    long long best_n = 0;
    for (long long i = 1; i <= X; ++i) {
        int dd = death_d[(size_t)i];
        if (dd == 0) {
            max_surv_d = D + 1;
            best_n = X + i;
            break;
        }
        if (dd > max_surv_d) {
            max_surv_d = dd;
            best_n = X + i;
        }
    }
    std::printf("Max first-death cutoff in I: d=%d at n=%lld (sqrt(n)=%.2f, ratio d/sqrt(n)=%.4f)\n\n",
                max_surv_d, best_n, std::sqrt((double)best_n), max_surv_d / std::sqrt((double)best_n));
}

int main() {
    verify_bruteforce(2000, 100);
    run_interval(1000000LL, 0, true);
    run_interval(10000000LL, 0, false);
    run_interval(50000000LL, 0, false);
    return 0;
}
