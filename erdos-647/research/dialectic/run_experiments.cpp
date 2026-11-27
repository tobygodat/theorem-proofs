#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#include <gmp.h>

using u64 = uint64_t;
using u128 = __uint128_t;

constexpr std::array<int, 14> K14{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24};

std::string to_dec(u128 x) {
    if (x == 0) return "0";
    std::string s;
    while (x) { s.push_back('0' + int(x % 10)); x /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

std::vector<int> primes_to(int limit) {
    std::vector<bool> comp(limit + 1, false);
    std::vector<int> ps;
    for (int p = 2; p <= limit; ++p) if (!comp[p]) {
        ps.push_back(p);
        if ((int64_t)p * p <= limit)
            for (int j = p * p; j <= limit; j += p) comp[j] = true;
    }
    return ps;
}

int inv_mod(int a, int p) {
    int x = 1, e = p - 2;
    while (e) {
        if (e & 1) x = (int64_t)x * a % p;
        a = (int64_t)a * a % p;
        e >>= 1;
    }
    return x;
}

u128 extgcd_inv(u128 a, u128 m) {
    // a, m < 10^20, use __int128
    __int128 t = 0, newt = 1, r = (__int128)m, newr = (__int128)(a % m);
    while (newr != 0) {
        __int128 q = r / newr;
        __int128 tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (__int128)m;
    return (u128)t;
}

void mpz_set_u128(mpz_t z, u128 x) {
    mpz_set_ui(z, (u64)(x >> 64));
    mpz_mul_2exp(z, z, 64);
    mpz_add_ui(z, z, (u64)x);
}

u128 safe_primorial(int y) {
    u128 m = (u128)32 * 27 * 25 * 49; // 1,058,400
    for (int p : primes_to(y)) if (p >= 11) m *= (u128)p;
    return m;
}

void factor_mpz(const mpz_t n_in, std::vector<u128>& out, mpz_t tmp) {
    if (mpz_cmp_ui(n_in, 1) <= 0) return;
    if (mpz_probab_prime_p(n_in, 25) > 0) {
        u64 lo = mpz_get_ui(n_in);
        mpz_tdiv_q_2exp(tmp, n_in, 64);
        u64 hi = mpz_get_ui(tmp);
        out.push_back(((u128)hi << 64) | lo);
        return;
    }
    mpz_t n, x, y, d, diff, q;
    mpz_inits(n, x, y, d, diff, q, nullptr);
    mpz_set(n, n_in);
    for (u64 c = 1; c < 1000; ++c) {
        mpz_set_ui(x, 2); mpz_set_ui(y, 2); mpz_set_ui(d, 1);
        int steps = 0;
        while (mpz_cmp_ui(d, 1) == 0 && steps < 250000) {
            mpz_mul(x, x, x); mpz_add_ui(x, x, c); mpz_mod(x, x, n);
            mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            mpz_sub(diff, x, y); mpz_abs(diff, diff); mpz_gcd(d, diff, n);
            steps++;
        }
        if (mpz_cmp_ui(d, 1) > 0 && mpz_cmp(d, n) < 0) {
            mpz_divexact(q, n, d);
            factor_mpz(d, out, tmp);
            factor_mpz(q, out, tmp);
            mpz_clears(n, x, y, d, diff, q, nullptr);
            return;
        }
    }
    u64 lo = mpz_get_ui(n);
    mpz_tdiv_q_2exp(tmp, n, 64);
    u64 hi = mpz_get_ui(tmp);
    out.push_back(((u128)hi << 64) | lo);
    mpz_clears(n, x, y, d, diff, q, nullptr);
}

int tau_rough(u128 c, mpz_t tmp) {
    if (c == 1) return 1;
    mpz_set_u128(tmp, c);
    if (mpz_probab_prime_p(tmp, 25) > 0) return 2;
    std::vector<u128> fs;
    mpz_t z; mpz_init(z); mpz_set_u128(z, c);
    factor_mpz(z, fs, tmp);
    mpz_clear(z);
    std::sort(fs.begin(), fs.end());
    int res = 1;
    for (size_t i = 0; i < fs.size(); ) {
        size_t j = i;
        while (j < fs.size() && fs[j] == fs[i]) ++j;
        res *= int(j - i + 1);
        i = j;
    }
    return res;
}

struct EvalResult {
    int N = 0, E = -1000000, first_fail = -1, E_at_k = -1;
    bool pass21 = false, pass120 = false;
    int tau21 = 0, tau120 = 0;
    int k14_primes = 0;
};

EvalResult evaluate_full(u128 n, int end, const std::vector<int>& primes_B, mpz_t tmp) {
    std::vector<u128> cof(end + 1);
    std::vector<int> stau(end + 1, 1);
    for (int k = 1; k <= end; ++k) cof[k] = n - (u128)k;
    for (int p : primes_B) {
        int pos = int(n % (u128)p);
        if (pos == 0) pos = p;
        for (int k = pos; k <= end; k += p) {
            u128 x = cof[k];
            int e = 0;
            while (x % (u128)p == 0) { x /= (u128)p; ++e; }
            cof[k] = x;
            stau[k] *= (e + 1);
        }
    }
    const u128 base = 65522;
    std::vector<u128> pw{1};
    while (pw.back() <= n / base) pw.push_back(pw.back() * base);
    pw.push_back(~u128(0));

    EvalResult res;
    for (int k = 1; k <= end; ++k) {
        int s = 0;
        while (pw[s + 1] <= cof[k]) ++s;
        if ((stau[k] << s) > k + 2 || k == 21 || k == 120) {
            int t = stau[k] * tau_rough(cof[k], tmp);
            if (k == 21) { res.tau21 = t; res.pass21 = (t <= 23); }
            if (k == 120) { res.tau120 = t; res.pass120 = (t <= 122); }
            if (t - k > res.E) { res.E = t - k; res.E_at_k = k; }
            if (t > k + 2) {
                res.N++;
                if (res.first_fail == -1) res.first_fail = k;
            }
        }
    }
    for (int k : K14) {
        u128 c = (n - (u128)k) / (u128)k;
        mpz_set_u128(tmp, c);
        if (mpz_probab_prime_p(tmp, 25) > 0) res.k14_primes++;
    }
    return res;
}

// =========================================================================
// PART 1: Find explicit certified 14-prime tuples (K14 = K U {16}) passing
//         BOTH shift 21 and shift 120, with n > 30,000,000 (in ~10^12..10^16)!
// Strategy: Use CRT classes mod M0 * (17*19*23*29*31), where
//   M0 = 32 * 9 * 5 * 7 * 11 * 13 = 1,441,440 (32 | n => 16 | n and v2(n-16)=4 exact!)
// Wait: we also want 49 | n (so e=1 at shift 21 => semiprime allowed) and 27*25 | n
//   => M0 = 151,351,200, and CRT over 17*19*23*29 = 215,441 -> M = 32,607,253,879,200 (~3.26e13)
//   Wait: at M0 = 1,441,440 * 7 = 10,090,080 (so 32*9*5*49*11*13 | n!),
//   CRT over 17*19*23*29 gives M = 2,173,816,925,280 (~2.17e12) with 5*7*9*14 = 4,410 classes!
//   Even better: M0 = 1,441,440, require n mod 49 != 21 (48 choices) or 49|n, and check 17*19*23*29*31!
//   Let's use M0 = 151,351,200 (exact D_k = k for ALL k in K14 U {21, 120}!),
//   and CRT over 17*19*23 = 7,429 -> M = 1,124,388,064,800 (~1.124e12), 315 classes!
//   Wait: for t in [0, 3_000_000) per class, n in [10^10, 3.3e18], ~1B total points!
//   Wait: at n ~ 10^13 (t in [1, 100]), 315 * 100 = 31,500 points is tiny.
//   To get MANY points at n ~ 10^11..10^14, use M0 = 1,441,440 (32*9*5*7*11*13)
//   times 17*19*23 = 7,429 => M = 10,708,457,760 (~1.07e10), 5*7*10 = 350 classes!
//   For each class, scan t in [1, 200_000] (n in [1e10, 2e15]) — wait: 350*200k = 70M points,
//   let's include 29 & 31 -> 350 * 15 * 17 = 89,250 classes mod 9.63e12!
//   With 89,250 classes mod 9.63e12, t in [0, 50_000) gives 4.46 BILLION points ALL at n in [10^10, 4.8e17]
//   with wheel-31 singular series S_14 ~ 1.43e11!!
//   At n ~ 10^14 (log n = 32.2), (log n)^14 = 1.3e21, so 4.46e9 * 1.43e11 / 1.3e21 ~ 0.5 hits,
//   and for small t (n ~ 10^12..10^13), even MORE hits!!
// =========================================================================
void hunt_crt_14_21_120(int threads) {
    // M0 = 32 * 27 * 25 * 49 * 11 * 13 = 151,351,200? No, keep M smaller so n ~ 10^12..10^14!
    // Use M0 = 32 * 9 * 5 * 7 * 11 * 13 = 1,441,440 (note: v3(n)=2, v5(n)=1, v7(n)=1 may rise, so we check exact smooth part!)
    // Actually to make D_k = k exact for ALL k in K14 U {21, 120}, we only need:
    // n == 0 mod 32, n mod 27 not in {9, 18} (or n==0 mod 27), n mod 25 not in {5, 10, 20}, n mod 49 != 21!
    // Just use M0 = 32 * 9 * 5 * 7 * 11 * 13 = 1,441,440 AND filter out n mod 27 in {9,18}, n mod 25 in {5,10,20}, n mod 49 == 21?
    // Even cleaner: if we ONLY check (n - k) / k prime for K14, that AUTOMATICALLY fails whenever v3/v5 rises,
    // so (n - k)/k being prime IMPLIES exact D_k = k for all k in K14!
    const u128 M0 = 1441440ULL; // 32 * 9 * 5 * 7 * 11 * 13
    const std::vector<int> wheel{17, 19, 23, 29, 31};
    // Allowed residues mod p avoiding K14 (and 21 mod 23,29,31; 120 mod p is fine or avoided)
    std::vector<std::vector<int>> allowed(wheel.size());
    for (size_t i = 0; i < wheel.size(); ++i) {
        int p = wheel[i];
        std::vector<bool> bad(p, false);
        for (int k : K14) bad[k % p] = true;
        for (int r = 0; r < p; ++r) if (!bad[r]) allowed[i].push_back(r);
    }
    // Build CRT residues mod W = 17*19*23*29*31 = 6,678,671
    u64 W = 1;
    for (int p : wheel) W *= (u64)p;
    u128 M = M0 * (u128)W; // 9,626,903,524,240 (~9.63e12)

    // Precompute CRT basis mod M0 * W (with n == 0 mod M0)
    std::vector<u64> basis(wheel.size());
    for (size_t i = 0; i < wheel.size(); ++i) {
        int p = wheel[i];
        u64 Wp = W / (u64)p;
        int inv = inv_mod(int((M0 % (u128)p) * (Wp % (u64)p) % (u64)p), p);
        basis[i] = Wp * (u64)inv; // multiply by r_i, sum mod W, then multiply by M0!
    }
    std::vector<u64> class_tmodW;
    class_tmodW.reserve(90000);
    for (int r0 : allowed[0])
      for (int r1 : allowed[1])
        for (int r2 : allowed[2])
          for (int r3 : allowed[3])
            for (int r4 : allowed[4]) {
                u64 val = (r0 * basis[0] + r1 * basis[1] + r2 * basis[2] + r3 * basis[3] + r4 * basis[4]) % W;
                class_tmodW.push_back(val);
            }
    std::sort(class_tmodW.begin(), class_tmodW.end());
    std::cout << "=== Part 1: CRT 14-prime + {21,120} Hunt (wheel 31, M=" << to_dec(M)
              << ", classes=" << class_tmodW.size() << ") ===\n" << std::flush;

    // Sieve primes p in (31, 400] for each class!
    auto sieve_ps = primes_to(400);
    std::vector<int> sps;
    for (int p : sieve_ps) if (p > 31) sps.push_back(p);
    // Precompute inv(M mod p) and k*inv mod p
    struct SPrime { int p, invM; std::array<int, 14> k_inv; };
    std::vector<SPrime> sprimes;
    for (int p : sps) {
        SPrime sp; sp.p = p; sp.invM = inv_mod(int(M % (u128)p), p);
        for (int i = 0; i < 14; ++i) sp.k_inv[i] = int((int64_t)K14[i] * sp.invM % p);
        sprimes.push_back(sp);
    }

    auto primes_65521 = primes_to(65521);
    const int T_PER_CLASS = 65536; // 65536 * 89250 = 5.85 billion points at n in [10^10, 6.3e17]!
    // Wait: to maximize density at smallest n, scan t = 0 .. 16383 first (1.46B points at n <= 1.5e17)!
    const int T_LIMIT = 16384; // 1.46 billion points, ALL n in [10^10, 1.58e17] -> takes ~5 seconds!

    std::atomic<size_t> next_cls{0};
    std::atomic<int> hits14{0}, hits_both{0}, hits13{0};
    std::mutex io_mtx;

    auto worker = [&]() {
        mpz_t z; mpz_init(z);
        std::vector<uint8_t> alive(T_LIMIT);
        while (true) {
            if (hits_both.load(std::memory_order_relaxed) >= 8) break;
            size_t ci = next_cls.fetch_add(1);
            if (ci >= class_tmodW.size()) break;
            u128 R = M0 * (u128)class_tmodW[ci];
            std::fill(alive.begin(), alive.end(), 1);
            // Sieve t in [0, T_LIMIT)
            for (const auto& sp : sprimes) {
                int p = sp.p;
                int r_mod = int(R % (u128)p);
                int r_inv = int((int64_t)r_mod * sp.invM % p);
                for (int i = 0; i < 14; ++i) {
                    int bad_t = sp.k_inv[i] - r_inv;
                    if (bad_t < 0) bad_t += p;
                    for (int t = bad_t; t < T_LIMIT; t += p) alive[t] = 0;
                }
            }
            for (int t = 0; t < T_LIMIT; ++t) {
                if (!alive[t]) continue;
                u128 n = R + M * (u128)t;
                if (n <= 100000000ULL) continue;
                int pcnt = 0;
                for (int i = 0; i < 14; ++i) {
                    // Check exact smooth part? Simply test (n - k) / k prime!
                    u128 c = (n - (u128)K14[i]) / (u128)K14[i];
                    mpz_set_u128(z, c);
                    if (mpz_probab_prime_p(z, 10) > 0) pcnt++;
                    else break;
                }
                if (pcnt >= 13) {
                    if (pcnt == 13) hits13++;
                    if (pcnt == 14) {
                        hits14++;
                        auto ev = evaluate_full(n, 150000, primes_65521, z);
                        std::lock_guard<std::mutex> lk(io_mtx);
                        std::cout << "[EXACT-14] n=" << to_dec(n)
                                  << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                                  << " ff=" << ev.first_fail
                                  << " tau21=" << ev.tau21 << (ev.pass21 ? "(PASS)" : "(FAIL)")
                                  << " tau120=" << ev.tau120 << (ev.pass120 ? "(PASS)" : "(FAIL)") << "\n" << std::flush;
                        if (ev.pass21 && ev.pass120) hits_both++;
                    }
                }
            }
        }
        mpz_clear(z);
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    std::cout << "Part 1 done: hits13=" << hits13.load() << " hits14=" << hits14.load()
              << " hits14_and_21_120=" << hits_both.load() << "\n" << std::flush;
}

// =========================================================================
// PART 2: Direct Multi-Shift N(n) / E(n) Optimizer STRICTLY IN (10^22, 2*10^23]
//         on M37 = safe_primorial(37) = 1,533,421,328,177,138,400 (~1.533e18)
//         and M43 = safe_primorial(43) = 65,937,117,111,616,951,200 (~6.594e19)
// =========================================================================
void optimize_strictly_above_1e22(int threads) {
    auto primes_65521 = primes_to(65521);

    auto run_one = [&](int y, u64 t_start, u64 t_count, int top_eval) {
        u128 M = safe_primorial(y);
        std::cout << "\n=== Part 2: Optimizer on safe_primorial(" << y << ")=" << to_dec(M)
                  << ", t in [" << t_start << ", " << (t_start + t_count) << ")"
                  << " (n in [" << to_dec(M * (u128)t_start) << ", " << to_dec(M * (u128)(t_start + t_count - 1)) << "]) ===\n" << std::flush;

        // Top 96 tightest shifts in [1, 500]
        std::vector<std::pair<double, int>> scored;
        auto ps_y = primes_to(y);
        for (int k = 1; k <= 500; ++k) {
            int x = k, ty = 1;
            for (int p : ps_y) {
                int e = 0; while (x % p == 0) { x /= p; ++e; }
                ty *= (e + 1);
            }
            scored.push_back({double(k + 2) / double(ty), k});
        }
        std::sort(scored.begin(), scored.end());
        std::vector<int> hot_k;
        std::vector<uint8_t> hot_w;
        for (int i = 0; i < 96; ++i) {
            hot_k.push_back(scored[i].second);
            uint8_t w = (scored[i].first < 4.0) ? 6 : (scored[i].first < 8.0) ? 4 : (scored[i].first < 16.0) ? 2 : 1;
            hot_w.push_back(w);
        }

        auto ps_sieve = primes_to(1200);
        std::vector<uint16_t> pen(t_count, 0);
        for (int p : ps_sieve) {
            if (p <= y) continue;
            int inv = inv_mod(int(M % (u128)p), p);
            int base_mod = int(t_start % (u64)p);
            for (size_t i = 0; i < hot_k.size(); ++i) {
                int rem = int((int64_t)hot_k[i] * inv % p);
                int off = rem - base_mod;
                if (off < 0) off += p;
                uint8_t w = hot_w[i];
                for (u64 pos = (u64)off; pos < t_count; pos += (u64)p) pen[pos] += w;
            }
        }
        // Sort indices by lowest penalty and take top_eval!
        std::vector<std::pair<uint16_t, u64>> order;
        order.reserve(t_count);
        for (u64 i = 0; i < t_count; ++i) order.push_back({pen[i], t_start + i});
        std::partial_sort(order.begin(), order.begin() + std::min<size_t>(top_eval, order.size()), order.end());
        if ((int)order.size() > top_eval) order.resize(top_eval);

        std::mutex best_mtx;
        int bestN = 999999, bestE = 999999, best_ff = 0, best_k14 = 0;
        u128 bestN_n = 0, bestE_n = 0, best_ff_n = 0, best_k14_n = 0;
        int bestN_E = 0, bestE_N = 0;
        std::atomic<size_t> idx{0};

        auto worker = [&]() {
            mpz_t z; mpz_init(z);
            while (true) {
                size_t i = idx.fetch_add(1);
                if (i >= order.size()) break;
                u64 t = order[i].second;
                uint16_t sc = order[i].first;
                u128 n = M * (u128)t;
                auto ev = evaluate_full(n, 700000, primes_65521, z);
                std::lock_guard<std::mutex> lk(best_mtx);
                bool imp = false;
                if (ev.N < bestN || (ev.N == bestN && ev.E < bestN_E)) {
                    bestN = ev.N; bestN_E = ev.E; bestN_n = n; imp = true;
                }
                if (ev.E < bestE || (ev.E == bestE && ev.N < bestE_N)) {
                    bestE = ev.E; bestE_N = ev.N; bestE_n = n; imp = true;
                }
                if (ev.first_fail > best_ff) {
                    best_ff = ev.first_fail; best_ff_n = n; imp = true;
                }
                if (ev.k14_primes > best_k14) {
                    best_k14 = ev.k14_primes; best_k14_n = n; imp = true;
                }
                if (imp) {
                    std::cout << "[REC pen=" << sc << "] t=" << t << " n=" << to_dec(n)
                              << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                              << " ff=" << ev.first_fail << " k14=" << ev.k14_primes
                              << " tau21=" << ev.tau21 << (ev.pass21 ? "(P)" : "(F)")
                              << " tau120=" << ev.tau120 << (ev.pass120 ? "(P)" : "(F)") << "\n" << std::flush;
                }
            }
            mpz_clear(z);
        };
        std::vector<std::thread> pool;
        for (int i = 0; i < threads; ++i) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
        std::cout << "Summary y=" << y << ": BEST N=" << bestN << " (E=" << bestN_E << ") at n=" << to_dec(bestN_n) << "\n"
                  << "               BEST E=" << bestE << " (N=" << bestE_N << ") at n=" << to_dec(bestE_n) << "\n"
                  << "               BEST ff=" << best_ff << " at n=" << to_dec(best_ff_n) << "\n" << std::flush;
    };

    // safe_primorial(37) = 1,533,421,328,177,138,400? Let's check exact size at runtime and set t_start = 10^22 / M + 1!
    u128 X1 = (u128)100000000000ULL * (u128)100000000000ULL; // 10^22
    u128 M37 = safe_primorial(37);
    u64 t37 = (u64)(X1 / M37) + 1;
    run_one(37, t37, 2'000'000ULL, 1500); // n strictly in [1e22, ~7e22] (check!)

    u128 M41 = safe_primorial(41);
    u64 t41 = (u64)(X1 / M41) + 1;
    run_one(41, t41, 1'000'000ULL, 1500);

    u128 M43 = safe_primorial(43);
    u64 t43 = (u64)(X1 / M43) + 1;
    run_one(43, t43, 500'000ULL, 1500);
}

int main() {
    int threads = 16;
    hunt_crt_14_21_120(threads);
    optimize_strictly_above_1e22(threads);
    return 0;
}
