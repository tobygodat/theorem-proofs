// Single-threaded exact measurement of:
// 1. Full-period S^str(d) for d = 1..17 (exact survival counts, prime/Q/composite hazards, ties W_d).
// 2. Conditioned physical-interval first-death scan on n = M * q in (X, 2X] for M = 360360
//    and M = 720720 * 17 * 19 * 23 (reaching d up to ~1000+ with genuine survivors),
//    measuring E[|T_{d-1}(n)|] (tight shift count), prime vs composite hazard, and k distribution.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

static std::vector<uint8_t> classify_d(int D) {
    std::vector<int> spf(D + 1, 0);
    for (int i = 2; i <= D; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= D)
                for (int j = i * i; j <= D; j += i)
                    if (!spf[j]) spf[j] = i;
        }
    }
    std::vector<uint8_t> kind(D + 1, 0);
    for (int d = 2; d <= D; ++d) {
        int p = spf[d];
        if (p == d) kind[d] = 1;
        else {
            int t = d;
            while (t % p == 0) t /= p;
            kind[d] = (t == 1) ? 2 : 3;
        }
    }
    return kind;
}

static void full_period_exact(int D_max) {
    std::cout << "=== 1. EXACT FULL-PERIOD S^str(d) FOR d = 1.." << D_max << " ===\n";
    // Compute P = lcm(1..D_max)
    long long P = 1;
    for (int d = 1; d <= D_max; ++d) P = std::lcm(P, (long long)d);
    std::cout << "Full period P_" << D_max << " = " << P << "\n";
    auto kind = classify_d(D_max);

    std::vector<uint8_t> B((size_t)P, 0);
    std::vector<int8_t> death_d((size_t)P, 0);
    std::vector<uint8_t> death_mult((size_t)P, 0);

    long long alive = P;
    for (int d = 1; d <= D_max; ++d) {
        long long alive_before = alive;
        long long dead_now = 0;
        long long ties_now = 0;
        int max_w = 0;
        for (long long m = 0; m < P; m += d) {
            int b = B[(size_t)m];
            B[(size_t)m] = (uint8_t)(b + 1);
            for (int eps = 0; eps <= 1; ++eps) {
                int k = 2 * b - 2 + eps;
                if (k < 1) continue;
                long long n = (m + k) % P;
                if (death_d[(size_t)n] == 0) {
                    death_d[(size_t)n] = (int8_t)d;
                    death_mult[(size_t)n] = 1;
                    ++dead_now;
                } else if (death_d[(size_t)n] == d) {
                    death_mult[(size_t)n] += 1;
                }
            }
        }
        // Count ties
        if (dead_now > 0) {
            for (long long n = 0; n < P; ++n) {
                if (death_d[(size_t)n] == d && death_mult[(size_t)n] >= 2) {
                    ++ties_now;
                    if (death_mult[(size_t)n] > max_w) max_w = death_mult[(size_t)n];
                }
            }
        }
        alive -= dead_now;
        double dens = (double)alive / (double)P;
        double lam = (alive_before > 0) ? (double)dead_now / (double)alive_before : 0.0;
        // Also compute exact mean tight shifts on survivors of S^str(d) for d <= 16
        double mean_tight = -1.0;
        if (d >= 2 && alive > 0 && alive <= 1000000) {
            long long tot_tight = 0;
            for (long long n = 0; n < P; ++n) {
                if (death_d[(size_t)n] == 0) {
                    int tcnt = 0;
                    for (int k = 1; k <= 2 * d - 2; ++k) {
                        long long m = (n - k + P) % P;
                        int v = 2 * (int)B[(size_t)m];
                        if (v == k + 1 || v == k + 2) ++tcnt;
                    }
                    tot_tight += tcnt;
                }
            }
            mean_tight = (double)tot_tight / (double)alive;
        }
        std::printf("  d=%2d (%c): dens=%.8e  alive/P=%10lld/%lld  lam=%.6f  d*lam=%.4f  ties=%lld (maxW=%d)",
                    d, "1PQC"[kind[d]], dens, alive, P, lam, d * lam, ties_now, max_w);
        if (mean_tight >= 0) std::printf("  E[|T_d|]=%.4f", mean_tight);
        std::printf("\n");
    }
    std::cout << "\n";
}

// Compute exact B_d(m) incrementally for a set of candidate n = M * q in (X, 2X]
// up to cutoff D_max by maintaining ONLY shifts k = 1..K_max around each surviving n!
// Wait: to be 100% exact for all k <= 2*D_max - 3, we just need to compute divisors <= D_max
// of n - k for k = 1..2*D_max - 3! Even better: for each n, factor/sieve n - k for k = 1..2*D_max - 3!
// For 20000 candidates and D_max = 1000, 2*D_max = 2000 shifts -> 4e7 operations total (~0.5s)!
static void progression_high_d_scan(long long M, long long q_start, int num_q, int D_max) {
    std::cout << "=== 2. HIGH-d PROGRESSION SCAN: n = " << M << " * q, q in ["
              << q_start << ", " << (q_start + num_q - 1) << "], D_max = " << D_max << " ===\n";
    auto kind = classify_d(D_max);
    int K_max = 2 * D_max;

    // First pre-filter candidates surviving through d = 30 quickly to keep memory tiny
    // Actually let's test ALL num_q candidates for d = 1..D_max directly one-by-one!
    // For each candidate n = M * q, find its exact first-death cutoff Delta(n) in 1..D_max
    // AND if it survives to dyadic checkpoints d_chk = 16, 32, 64, 128, 256, 512, 1024,
    // record its EXACT tight-shift count |T_{d_chk}(n)|!
    std::vector<int> checkpoints = {16, 32, 64, 128, 256, 512, 1024};

    std::vector<long long> dead_at(D_max + 2, 0);
    std::vector<long long> tie_at(D_max + 2, 0);
    std::vector<long long> death_k_sum(D_max + 2, 0);
    std::vector<long long> death_k_max(D_max + 2, 0);
    std::vector<long long> death_k1_at(D_max + 2, 0);
    std::vector<long long> chk_cnt(checkpoints.size(), 0);
    std::vector<long long> chk_tight_sum(checkpoints.size(), 0);
    std::vector<long long> chk_tight_small_sum(checkpoints.size(), 0); // k <= 12
    std::vector<long long> chk_tight_large_sum(checkpoints.size(), 0); // k > 12
    std::vector<long long> chk_tight_max(checkpoints.size(), 0);
    std::vector<long long> chk_viol_smooth_sum(checkpoints.size(), 0); // shifts with 2*tau((n-k)_{<=d}) > k+2 (approx via divisors <= K_max)

    std::vector<uint16_t> B(K_max + 1, 0);
    long long survived_all = 0;
    int max_delta = 0;
    long long best_n = 0;

    // First filter on d <= 31 fast, then full sweep up to D_max for survivors of d=31
    int D_pre = std::min(31, D_max);
    std::vector<long long> surv_pre;

    for (int qi = 0; qi < num_q; ++qi) {
        long long n = M * (q_start + qi);
        // Fast check d = 1..D_pre
        int K_pre = 2 * D_pre;
        std::fill(B.begin(), B.begin() + K_pre + 1, 0);
        int died = 0;
        int w_died = 0;
        for (int d = 1; d <= D_pre; ++d) {
            // Which k in [1, 2*d-1] have d | (n - k)? i.e. k == n mod d
            int r = (int)(n % d);
            int k0 = (r == 0) ? d : r;
            for (int k = k0; k <= K_pre; k += d) {
                B[k] += 1;
                if (2 * (int)B[k] > k + 2) {
                    if (died == 0) died = d;
                    if (died == d) ++w_died;
                }
            }
            if (died > 0) break;
            if (d == 16) {
                int tcnt = 0, ts = 0, tl = 0;
                for (int k = 1; k <= 2 * d; ++k) {
                    int v = 2 * (int)B[k];
                    if (v == k + 1 || v == k + 2) {
                        ++tcnt;
                        if (k <= 12) ++ts; else ++tl;
                    }
                }
                chk_cnt[0] += 1;
                chk_tight_sum[0] += tcnt;
                chk_tight_small_sum[0] += ts;
                chk_tight_large_sum[0] += tl;
                if (tcnt > chk_tight_max[0]) chk_tight_max[0] = tcnt;
            }
        }
        if (died > 0) {
            dead_at[died] += 1;
            if (w_died >= 2) tie_at[died] += 1;
            if (died > max_delta) { max_delta = died; best_n = n; }
        } else {
            surv_pre.push_back(n);
        }
    }

    std::cout << "Total candidates: " << num_q << ", survived d=" << D_pre << ": " << surv_pre.size() << "\n";

    // Now full exact sweep up to D_max for every survivor of D_pre!
    for (long long n : surv_pre) {
        std::fill(B.begin(), B.end(), 0);
        int died = 0;
        int w_died = 0;
        int died_k = 0;
        size_t next_chk = 1; // index 1 is d=32
        for (int d = 1; d <= D_max; ++d) {
            int r = (int)(n % d);
            int k0 = (r == 0) ? d : r;
            for (int k = k0; k <= K_max; k += d) {
                B[k] += 1;
                if (2 * (int)B[k] > k + 2) {
                    if (died == 0) { died = d; died_k = k; }
                    if (died == d) ++w_died;
                }
            }
            if (died > 0) break;
            if (next_chk < checkpoints.size() && d == checkpoints[next_chk]) {
                int tcnt = 0, ts = 0, tl = 0;
                for (int k = 1; k <= 2 * d; ++k) {
                    int v = 2 * (int)B[k];
                    if (v == k + 1 || v == k + 2) {
                        ++tcnt;
                        if (k <= 12) ++ts; else ++tl;
                    }
                }
                chk_cnt[next_chk] += 1;
                chk_tight_sum[next_chk] += tcnt;
                chk_tight_small_sum[next_chk] += ts;
                chk_tight_large_sum[next_chk] += tl;
                if (tcnt > chk_tight_max[next_chk]) chk_tight_max[next_chk] = tcnt;
                ++next_chk;
            }
        }
        if (died > 0) {
            dead_at[died] += 1;
            if (w_died >= 2) tie_at[died] += 1;
            death_k_sum[died] += died_k;
            if (died_k > death_k_max[died]) death_k_max[died] = died_k;
            if (died_k == 1) death_k1_at[died] += 1;
            if (died > max_delta) { max_delta = died; best_n = n; }
        } else {
            ++survived_all;
            max_delta = D_max + 1;
            best_n = n;
        }
    }

    std::cout << "Survived full D_max=" << D_max << ": " << survived_all
              << " | max_delta = " << max_delta << " at n = " << best_n << "\n";

    std::cout << "\nTight-shift counts |T_d(n)| on genuine survivors n in S^str(d):\n";
    for (size_t i = 0; i < checkpoints.size(); ++i) {
        if (chk_cnt[i] == 0) continue;
        std::printf("  d=%4d: surv=%8lld  E[|T_d|]=%.4f (k<=12: %.4f, k>12: %.4f)  max|T_d|=%lld\n",
                    checkpoints[i], chk_cnt[i],
                    (double)chk_tight_sum[i] / chk_cnt[i],
                    (double)chk_tight_small_sum[i] / chk_cnt[i],
                    (double)chk_tight_large_sum[i] / chk_cnt[i],
                    chk_tight_max[i]);
    }

    std::cout << "\nDyadic d-buckets on progression:\n";
    std::printf("  %-11s %9s %9s %7s %7s %7s | %7s %7s %7s %7s | %6s %7s %7s\n",
                "d-range", "alive_in", "alive_out", "dead_P", "dead_Q", "dead_C",
                "haz_P", "haz_Q", "haz_C", "haz_TOT", "ties", "eff_2k", "avg_k");
    long long alive = num_q;
    for (int j = 4; (1 << j) <= D_max; ++j) {
        int lo = 1 << j;
        int hi = std::min(D_max, (1 << (j + 1)) - 1);
        long long a_in = alive;
        long long dp = 0, dq = 0, dc = 0, ti = 0, ksum = 0, ktot = 0;
        double hp = 0, hq = 0, hc = 0;
        if (j == 4) {
            // subtract deaths for d < 16 first!
            for (int d = 1; d < 16; ++d) alive -= dead_at[d];
            a_in = alive;
        }
        for (int d = lo; d <= hi; ++d) {
            long long dn = dead_at[d];
            double lam = (alive > 0) ? (double)dn / (double)alive : 0.0;
            if (kind[d] == 1) { dp += dn; hp += lam; }
            else if (kind[d] == 2) { dq += dn; hq += lam; }
            else { dc += dn; hc += lam; }
            ti += tie_at[d];
            ksum += death_k_sum[d];
            ktot += dn;
            alive -= dn;
        }
        double ht = hp + hq + hc;
        double logw = std::log((double)(hi + 1) / (double)lo);
        double eff2k = (logw > 0) ? ht / logw : 0.0;
        double avgk = (ktot > 0) ? (double)ksum / ktot : 0.0;
        std::printf("  [%5d,%5d] %9lld %9lld %7lld %7lld %7lld | %7.4f %7.4f %7.4f %7.4f | %6lld %7.4f %7.2f\n",
                    lo, hi, a_in, alive, dp, dq, dc, hp, hq, hc, ht, ti, eff2k, avgk);
    }
    std::cout << "\n";
}

int main() {
    full_period_exact(17);
    // M = lcm(1..16) = 720720; scan 400,000 multiples starting around 10^12 / M
    // Wait: 720720 * 10^6 ~ 7.2e11, sqrt(n) ~ 8.5e5!
    progression_high_d_scan(720720LL, 1000001LL, 400000, 1024);
    // Also deeper base modulus M = lcm(1..23) = 5354228880? Wait: 2^4*3^2*5*7*11*13*17*19*23 = 5354228880 * 2?
    // lcm(1..23) = 16*9*5*7*11*13*17*19*23 = 5354228880!
    // Check 400,000 multiples of lcm(1..23) starting at q=10^6 (n ~ 5.35e15, sqrt(n) ~ 7.3e7)!
    progression_high_d_scan(5354228880LL, 1000001LL, 200000, 2048);
    return 0;
}
