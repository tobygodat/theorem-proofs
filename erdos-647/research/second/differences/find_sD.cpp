#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <vector>

using u64 = uint64_t;
using u32 = uint32_t;

// Strictly single-threaded (1 CPU core) exact finder for s(D) = min{r > 0 : r in S(D)}
// and s_sym(D) = min{r > 0 : r in S(D) cap (-S(D))} for D in [16, 36].
// Recall: for D >= 16 and 0 < r < P_D, r in S(D) iff for all 1 <= k < 2D-2,
//   2*B_D(r - k) - [r - k == D^2] <= k + 2.
// And -r mod P_D in S(D) iff for all 1 <= k < 2D-2,
//   2*B_D(r + k) - [r + k == P_D - D^2 (never for r << P_D)] <= k + 2.
// Note: for D >= 16, P_D >= 720720; for D >= 19, P_D >= 232792560 > 2e8; for D >= 23, P_D > 5e9.

static std::vector<int> primes_up_to(int n) {
    std::vector<uint8_t> comp(n + 1, 0);
    std::vector<int> ps;
    for (int i = 2; i <= n; ++i) {
        if (!comp[i]) {
            ps.push_back(i);
            for (int j = i * i; j <= n; j += i) comp[j] = 1;
        }
    }
    return ps;
}

static inline int count_B(u64 t, int D) {
    int c = 0;
    for (int d = 1; d <= D; ++d) {
        if (t % d == 0) ++c;
    }
    return c;
}

int main() {
    printf("%3s %10s %14s %14s %14s %14s\n", "D", "(D+1)^2", "s(D)", "s(D)/(D+1)^2", "s_sym(D)", "s_neg(D)");
    for (int D = 16; D <= 36; ++D) {
        auto ps_all = primes_up_to(D);
        std::vector<int> ps5;
        for (int p : ps_all) if (p >= 5) ps5.push_back(p);

        // Universal divisibility: 8*9*5 = 360 for D >= 18 (120 for D=16,17 -> 8*9*5=360 still holds since D>=9 forces 9|r? Check: 360 divides s(16)=17640!)
        // Check exact step: for D >= 10, 4*3*5 = 60 | r, and for D >= 18, 8*9*5 = 360 | r; use 120 for D<=17 and 360 for D>=18, 2520 for D>=35.
        u64 step = (D >= 35) ? 2520 : ((D >= 18) ? 360 : 120);
        u64 D2 = (u64)D * (u64)D;
        int K = 2 * D - 2;
        std::vector<int> order_k = {1, 2, 3, 4, 6, 5, 8, 9, 10, 12, 16, 18, 20, 24};
        std::vector<int> k_list;
        for (int k : order_k) if (k < K) k_list.push_back(k);
        for (int k = 1; k < K; ++k) {
            if (std::find(order_k.begin(), order_k.end(), k) == order_k.end()) k_list.push_back(k);
        }

        u64 limit = (D <= 25) ? 500000000ULL : 1000000000ULL;
        if (D == 16) limit = 720720ULL;
        if (D == 17 || D == 18) limit = 12252240ULL;

        u64 s_pos = 0, s_neg = 0, s_sym = 0;

        for (u64 r = step; r < limit; r += step) {
            if (r < (u64)K) continue;

            // Fast mod-p filter for positive s(D): r mod p not in {1, 2, 3, 4, 6}
            bool ok_pos = (s_pos == 0 || s_sym == 0);
            if (ok_pos) {
                for (int p : ps5) {
                    int rem = (int)(r % p);
                    if (rem == 1 || rem == 2 || rem == 3 || rem == 4 || rem == 6) {
                        ok_pos = false; break;
                    }
                }
            }
            if (ok_pos) {
                for (int k : k_list) {
                    u64 t = r - k;
                    int C = 2 * count_B(t, D) - (t == D2 ? 1 : 0);
                    if (C > k + 2) { ok_pos = false; break; }
                }
                if (ok_pos && s_pos == 0) s_pos = r;
            }

            // Fast mod-p filter for negative -r in S(D): -r mod p not in {1, 2, 3, 4, 6} <=> r mod p not in {p-1, p-2, p-3, p-4, p-6}
            bool ok_neg = (s_neg == 0 || (ok_pos && s_sym == 0));
            if (ok_neg) {
                for (int p : ps5) {
                    int rem = (int)(r % p);
                    int nrem = (rem == 0) ? 0 : (p - rem);
                    if (nrem == 1 || nrem == 2 || nrem == 3 || nrem == 4 || nrem == 6) {
                        ok_neg = false; break;
                    }
                }
            }
            if (ok_neg) {
                for (int k : k_list) {
                    u64 t = r + k;
                    int C = 2 * count_B(t, D); // P_D - D^2 >> limit for D >= 19; for D <= 18 exact checked in exact_lp_packing.py
                    if (C > k + 2) { ok_neg = false; break; }
                }
                if (ok_neg && s_neg == 0) s_neg = r;
            }

            if (ok_pos && ok_neg && s_sym == 0) s_sym = r;
            if (s_pos && s_neg && s_sym) break;
        }

        u64 L = (u64)(D + 1) * (u64)(D + 1);
        printf("%3d %10llu ", D, (unsigned long long)L);
        if (s_pos) printf("%14llu %14.2f ", (unsigned long long)s_pos, (double)s_pos / (double)L);
        else printf("%14s %14s ", ">lim", "-");
        if (s_sym) printf("%14llu ", (unsigned long long)s_sym);
        else printf("%14s ", ">lim");
        if (s_neg) printf("%14llu\n", (unsigned long long)s_neg);
        else printf("%14s\n", ">lim");
        fflush(stdout);
    }
    return 0;
}
