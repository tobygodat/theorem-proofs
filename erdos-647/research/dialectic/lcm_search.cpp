#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#include <gmp.h>

using u64 = uint64_t;
using u128 = __uint128_t;

// 14 compulsory shifts for 16 | n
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
        if ((int64_t)p * p <= limit) {
            for (int j = p * p; j <= limit; j += p) comp[j] = true;
        }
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

void mpz_set_u128(mpz_t z, u128 x) {
    u64 hi = (u64)(x >> 64);
    u64 lo = (u64)x;
    mpz_set_ui(z, hi);
    mpz_mul_2exp(z, z, 64);
    mpz_add_ui(z, z, lo);
}

u128 gcd128(u128 a, u128 b) {
    while (b) { u128 t = a % b; a = b; b = t; }
    return a;
}

u128 lcm_to(int y) {
    u128 m = 1;
    for (int k = 2; k <= y; ++k) {
        u128 g = gcd128(m, (u128)k);
        m = (m / g) * (u128)k;
    }
    return m;
}

// Modulus strictly clearing all prime powers of K14 U {21, 120}: 2^5 * 3^3 * 5^2 * 7^2 * prod_{11<=p<=y} p
u128 safe_primorial(int y) {
    u128 m = (u128)32 * 27 * 25 * 49; // 1,058,400
    for (int p : primes_to(y)) {
        if (p >= 11) m *= (u128)p;
    }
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
        mpz_set_ui(x, 2);
        mpz_set_ui(y, 2);
        mpz_set_ui(d, 1);
        int steps = 0;
        while (mpz_cmp_ui(d, 1) == 0 && steps < 200000) {
            mpz_mul(x, x, x); mpz_add_ui(x, x, c); mpz_mod(x, x, n);
            mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
            mpz_sub(diff, x, y);
            mpz_abs(diff, diff);
            mpz_gcd(d, diff, n);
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
    int N = 0;
    int E = -1000000;
    int first_fail = -1;
    int E_at_k = -1;
    bool pass21 = false;
    bool pass120 = false;
    int tau21 = 0;
    int tau120 = 0;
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
        int upper = stau[k] << s;
        if (upper > k + 2 || k == 21 || k == 120) {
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
    return res;
}

struct PrimeMask {
    int p;
    std::vector<u64> words;
};

// Fast 14-prime + {21, 120} hunter using safe_primorial(y)
void run_14prime_hunt(u128 M, int y, u64 t_start, u64 t_count, int sieve_B, int threads, int min_emit, int eval_end) {
    std::cout << "\n=== 14-prime + {21,120} hunt on M=" << to_dec(M) << " (y=" << y << ")"
              << ", t in [" << t_start << ", " << (t_start + t_count) << "), B=" << sieve_B << " ===\n" << std::flush;
    auto ps = primes_to(sieve_B);
    std::vector<PrimeMask> masks;
    for (int p : ps) {
        if (p <= y) continue;
        int inv = inv_mod(int(M % (u128)p), p);
        std::vector<uint8_t> ok(p, 1);
        for (int k : K14) ok[int((int64_t)k * inv % p)] = 0;
        PrimeMask pm{p, std::vector<u64>(p, 0)};
        for (int j = 0, t = 0; j < p; ++j) {
            u64 w = 0;
            for (int b = 0; b < 64; ++b) {
                if (ok[t]) w |= (u64(1) << b);
                if (++t == p) t = 0;
            }
            pm.words[j] = w;
        }
        masks.push_back(std::move(pm));
    }

    auto primes_65521 = primes_to(65521);
    std::mutex io_mtx;
    std::atomic<u64> surv_sieve{0};
    std::array<std::atomic<u64>, 15> cnt_passed{};
    for (auto& a : cnt_passed) a.store(0);
    std::atomic<int> hits_14_21_120{0};
    std::atomic<int> hits_14{0};

    u64 words_total = (t_count + 63) / 64;
    auto worker = [&](int tid) {
        mpz_t z; mpz_init(z);
        u64 w0 = (words_total * tid) / threads;
        u64 w1 = (words_total * (tid + 1)) / threads;
        const int nmasks = (int)masks.size();
        // Process in blocks of 4096 words (262144 t-values) to avoid per-word inner loops on dead words!
        const int BLK = 4096;
        std::vector<u64> buf(BLK);
        u64 g0 = (t_start / 64) + w0;
        u64 g1 = (t_start / 64) + w1;
        std::vector<int> idx(nmasks);
        for (int i = 0; i < nmasks; ++i) idx[i] = int(g0 % (u64)masks[i].p);

        u64 local_surv = 0;
        for (u64 gb = g0; gb < g1; gb += BLK) {
            int len = int(std::min<u64>(BLK, g1 - gb));
            std::fill(buf.begin(), buf.begin() + len, ~u64(0));
            for (int i = 0; i < nmasks; ++i) {
                const auto& wv = masks[i].words;
                int p = masks[i].p;
                int pos = idx[i];
                for (int j = 0; j < len; ++j) {
                    buf[j] &= wv[pos];
                    if (++pos == p) pos = 0;
                }
                idx[i] = pos;
            }
            for (int j = 0; j < len; ++j) {
                u64 bits = buf[j];
                while (bits) {
                    int b = __builtin_ctzll(bits);
                    bits &= bits - 1;
                    local_surv++;
                    u64 t = (gb + (u64)j) * 64 + (u64)b;
                    u128 n = M * (u128)t;
                    int pcnt = 0;
                    for (int i = 0; i < 14; ++i) {
                        u128 c = (n - (u128)K14[i]) / (u128)K14[i];
                        mpz_set_u128(z, c);
                        if (mpz_probab_prime_p(z, 10) > 0) pcnt++;
                        else break;
                    }
                    cnt_passed[pcnt].fetch_add(1, std::memory_order_relaxed);
                    if (pcnt == 14) hits_14++;
                    if (pcnt >= min_emit) {
                        auto ev = evaluate_full(n, eval_end, primes_65521, z);
                        std::lock_guard<std::mutex> lk(io_mtx);
                        std::cout << "[HIT pcnt=" << pcnt << "] t=" << t << " n=" << to_dec(n)
                                  << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                                  << " first_fail=" << ev.first_fail
                                  << " tau21=" << ev.tau21 << (ev.pass21 ? "(PASS)" : "(FAIL)")
                                  << " tau120=" << ev.tau120 << (ev.pass120 ? "(PASS)" : "(FAIL)") << "\n" << std::flush;
                        if (pcnt == 14 && ev.pass21 && ev.pass120) hits_14_21_120++;
                    }
                }
            }
        }
        surv_sieve.fetch_add(local_surv, std::memory_order_relaxed);
        mpz_clear(z);
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker, i);
    for (auto& th : pool) th.join();

    std::cout << "Summary: tested=" << (words_total * 64) << ", survived_sieve=" << surv_sieve.load() << "\n  passed:";
    for (int i = 1; i <= 14; ++i) {
        if (cnt_passed[i].load() > 0) std::cout << " [" << i << "]=" << cnt_passed[i].load();
    }
    std::cout << "\n  exact_14=" << hits_14.load() << ", exact_14_plus_21_and_120=" << hits_14_21_120.load() << "\n" << std::flush;
}

// Direct Multi-Shift N(n) / E(n) Optimizer on M = lcm(1..y) above 10^22!
// Uses top-K tightest shifts, sieves primes in (y, 1200], picks the minimum-penalty t values in each segment!
void run_low_NE_optimizer(u128 M, int y, u64 t_start, u64 t_count, int threads, int eval_end) {
    std::cout << "\n=== Direct Multi-Shift N(n)/E(n) Optimizer on M=" << to_dec(M) << " (y=" << y << ")"
              << ", t in [" << t_start << ", " << (t_start + t_count) << ") ===\n" << std::flush;

    // Rank shifts k in [1, 400] by (k+2)/tau((k)_{<=y})
    std::vector<std::pair<double, int>> scored;
    auto ps_y = primes_to(y);
    for (int k = 1; k <= 400; ++k) {
        int x = k, ty = 1;
        for (int p : ps_y) {
            int e = 0;
            while (x % p == 0) { x /= p; ++e; }
            ty *= (e + 1);
        }
        scored.push_back({double(k + 2) / double(ty), k});
    }
    std::sort(scored.begin(), scored.end());
    std::vector<int> hot_k;
    std::vector<uint8_t> hot_w;
    for (int i = 0; i < 64; ++i) {
        hot_k.push_back(scored[i].second);
        uint8_t w = (scored[i].first < 4.0) ? 5 : (scored[i].first < 8.0) ? 3 : (scored[i].first < 16.0) ? 2 : 1;
        hot_w.push_back(w);
    }

    auto ps_sieve = primes_to(1200);
    auto primes_65521 = primes_to(65521);

    struct HitRule { int p; std::vector<std::pair<int, uint8_t>> rem_w; };
    std::vector<HitRule> rules;
    for (int p : ps_sieve) {
        if (p <= y) continue;
        int inv = inv_mod(int(M % (u128)p), p);
        HitRule hr; hr.p = p;
        for (size_t i = 0; i < hot_k.size(); ++i) {
            int rem = int((int64_t)hot_k[i] * inv % p);
            hr.rem_w.push_back({rem, hot_w[i]});
        }
        rules.push_back(std::move(hr));
    }

    std::mutex best_mtx;
    int bestN = 999999, bestE = 999999;
    u128 bestN_n = 0, bestE_n = 0;
    int bestN_E = 0, bestE_N = 0;
    int best_ff = 0; u128 best_ff_n = 0;
    int global_min_pen = 999999;

    const u64 SEG = 1 << 19; // 524,288 t-values per segment
    u64 nsegs = (t_count + SEG - 1) / SEG;
    std::atomic<u64> next_seg{0};
    std::atomic<u64> eval_cnt{0};

    auto worker = [&]() {
        mpz_t z; mpz_init(z);
        std::vector<uint16_t> pen(SEG);
        while (true) {
            u64 s = next_seg.fetch_add(1);
            if (s >= nsegs) break;
            u64 t0 = t_start + s * SEG;
            u64 len = std::min<u64>(SEG, t_start + t_count - t0);
            std::fill(pen.begin(), pen.begin() + len, 0);
            for (const auto& hr : rules) {
                int p = hr.p;
                int base_mod = int(t0 % (u64)p);
                for (auto [rem, w] : hr.rem_w) {
                    int off = rem - base_mod;
                    if (off < 0) off += p;
                    for (u64 pos = (u64)off; pos < len; pos += (u64)p) {
                        pen[pos] += w;
                    }
                }
            }
            // Find min penalty in this segment and collect bottom 4
            uint16_t mn = 65535;
            for (u64 i = 0; i < len; ++i) if (pen[i] < mn) mn = pen[i];
            std::vector<std::pair<uint16_t, u64>> cands;
            for (u64 i = 0; i < len; ++i) {
                if (pen[i] <= mn + 2) cands.push_back({pen[i], t0 + i});
            }
            std::sort(cands.begin(), cands.end());
            if (cands.size() > 4) cands.resize(4);
            for (auto [sc, t] : cands) {
                u128 n = M * (u128)t;
                auto ev = evaluate_full(n, eval_end, primes_65521, z);
                eval_cnt.fetch_add(1, std::memory_order_relaxed);
                std::lock_guard<std::mutex> lk(best_mtx);
                if (sc < global_min_pen) global_min_pen = sc;
                bool improved = false;
                if (ev.N < bestN || (ev.N == bestN && ev.E < bestN_E)) {
                    bestN = ev.N; bestN_E = ev.E; bestN_n = n; improved = true;
                }
                if (ev.E < bestE || (ev.E == bestE && ev.N < bestE_N)) {
                    bestE = ev.E; bestE_N = ev.N; bestE_n = n; improved = true;
                }
                if (ev.first_fail > best_ff) {
                    best_ff = ev.first_fail; best_ff_n = n; improved = true;
                }
                if (improved) {
                    std::cout << "[RECORD pen=" << sc << "] t=" << t << " n=" << to_dec(n)
                              << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                              << " first_fail=" << ev.first_fail
                              << " tau21=" << ev.tau21 << (ev.pass21 ? "(P)" : "(F)")
                              << " tau120=" << ev.tau120 << (ev.pass120 ? "(P)" : "(F)") << "\n" << std::flush;
                }
            }
        }
        mpz_clear(z);
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    std::cout << "Optimizer done: scanned=" << t_count << ", min_pen=" << global_min_pen << ", evaluated=" << eval_cnt.load() << "\n"
              << "  BEST N(n)=" << bestN << " (E=" << bestN_E << ") at n=" << to_dec(bestN_n) << "\n"
              << "  BEST E(n)=" << bestE << " (N=" << bestE_N << ") at n=" << to_dec(bestE_n) << "\n"
              << "  BEST first_fail=" << best_ff << " at n=" << to_dec(best_ff_n) << "\n" << std::flush;
}

int main(int argc, char** argv) {
    int threads = 16;
    std::string mode = (argc > 1) ? argv[1] : "all";
    if (mode == "all" || mode == "hunt13") {
        // M19 = 2^5 * 3^3 * 5^2 * 7^2 * 11 * 13 * 17 * 19 = 48,886,437,600
        // t in [256, 256 + 4,000,000,000) => n in [1.25e13, 1.95e20], ALL > 10^13 >> 3e7!
        u128 M19 = safe_primorial(19);
        run_14prime_hunt(M19, 19, 256ULL, 4'000'000'000ULL, 1000, threads, 14, 150000);
    }
    if (mode == "all" || mode == "opt23") {
        // Direct multi-shift low-N(n) / low-E(n) optimizer ABOVE 10^22 on lcm(1..49) = 3.099e21
        // t in [4, 25_000_000) => n in [1.24e22, 7.75e28] -> keep n < 2e24 so t in [4, 650] is too small!
        // Instead use lcm(1..43) = 9.42e18 -> t in [1062, 50_000_000) => n in [1.00e22, 4.71e26]
        // Even better: lcm(1..43) * 7 = 6.594e19 (clears 49!), t in [152, 32_000_000) => n in [1.00e22, 2.11e27]!
        // Wait: to keep n tightly in [10^22, 10^24], use safe_primorial(37) = 7.85e15, t in [1_280_000, 100_000_000) => n in [1e22, 7.8e23]!
        // AND lcm(1..49) ~ 3.10e21 with t in [4, 50_000_000) (n ~ 10^22 .. 1.5e29, max_tau ~ 2e6, wait let's test lcm(1..43)*7 up to 1e25!)
        u128 M43 = lcm_to(43) * 7; // = safe_primorial(43) = 65,937,117,111,616,951,200 (~6.59e19)
        run_low_NE_optimizer(M43, 43, 160ULL, 32'000'000ULL, threads, 1200000);
        u128 M49 = lcm_to(49);     // ~3.099e21
        run_low_NE_optimizer(M49, 49, 4ULL, 16'000'000ULL, threads, 1500000);
    }
    return 0;
}
