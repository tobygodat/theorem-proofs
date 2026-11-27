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
    return res;
}

struct PrimeMask { int p; std::vector<u64> words; };

// Part A: Find explicit 14-prime tuples (K14 = K U {16}) passing BOTH 21 and 120!
// On M17 = 2^5 * 3^3 * 5^2 * 7^2 * 11 * 13 * 17 = 2,572,970,400 (~2.57e9)
// For t in [64, 64 + 1,000,000,000), n in [1.6e11, 2.57e18], ALL >> 30,000,000!
void hunt_14_plus_21_120(int threads) {
    u128 M = safe_primorial(17); // 2,572,970,400
    int y = 17, sieve_B = 500;
    u64 t_start = 64ULL, t_count = 1'500'000'000ULL;
    std::cout << "=== Part A: 14-prime + {21,120} Counterexample Hunt on M17=" << to_dec(M)
              << ", t in [" << t_start << ", " << (t_start + t_count) << ") ===\n" << std::flush;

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
    std::atomic<int> hits14{0}, hits_both{0};
    std::atomic<u64> surv{0};
    std::array<std::atomic<u64>, 15> cnt{};
    for (auto& a : cnt) a.store(0);

    u64 words_total = (t_count + 63) / 64;
    auto worker = [&](int tid) {
        mpz_t z; mpz_init(z);
        u64 w0 = (words_total * tid) / threads;
        u64 w1 = (words_total * (tid + 1)) / threads;
        const int nmasks = (int)masks.size();
        const int BLK = 4096;
        std::vector<u64> buf(BLK);
        u64 g0 = (t_start / 64) + w0;
        u64 g1 = (t_start / 64) + w1;
        std::vector<int> idx(nmasks);
        for (int i = 0; i < nmasks; ++i) idx[i] = int(g0 % (u64)masks[i].p);
        u64 lsurv = 0;

        for (u64 gb = g0; gb < g1; gb += BLK) {
            if (hits_both.load(std::memory_order_relaxed) >= 5) break;
            int len = int(std::min<u64>(BLK, g1 - gb));
            std::fill(buf.begin(), buf.begin() + len, ~u64(0));
            for (int i = 0; i < nmasks; ++i) {
                const auto& wv = masks[i].words;
                int p = masks[i].p, pos = idx[i];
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
                    lsurv++;
                    u64 t = (gb + (u64)j) * 64 + (u64)b;
                    u128 n = M * (u128)t;
                    int pcnt = 0;
                    for (int i = 0; i < 14; ++i) {
                        u128 c = (n - (u128)K14[i]) / (u128)K14[i];
                        mpz_set_u128(z, c);
                        if (mpz_probab_prime_p(z, 10) > 0) pcnt++;
                        else break;
                    }
                    cnt[pcnt].fetch_add(1, std::memory_order_relaxed);
                    if (pcnt == 14) {
                        hits14++;
                        auto ev = evaluate_full(n, 200000, primes_65521, z);
                        std::lock_guard<std::mutex> lk(io_mtx);
                        std::cout << "[14-PRIME] t=" << t << " n=" << to_dec(n)
                                  << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                                  << " ff=" << ev.first_fail
                                  << " tau21=" << ev.tau21 << (ev.pass21 ? "(PASS)" : "(FAIL)")
                                  << " tau120=" << ev.tau120 << (ev.pass120 ? "(PASS)" : "(FAIL)") << "\n" << std::flush;
                        if (ev.pass21 && ev.pass120) hits_both++;
                    }
                }
            }
        }
        surv.fetch_add(lsurv, std::memory_order_relaxed);
        mpz_clear(z);
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker, i);
    for (auto& th : pool) th.join();
    std::cout << "Part A done: surv=" << surv.load() << " exact_14=" << hits14.load()
              << " exact_14_and_21_120=" << hits_both.load() << "\n  passed:";
    for (int i = 6; i <= 14; ++i) if (cnt[i].load()) std::cout << " [" << i << "]=" << cnt[i].load();
    std::cout << "\n" << std::flush;
}

// Part B: Direct N(n) / E(n) Multi-Shift Optimizer RIGHT AT n in (10^22, 3*10^22]!
// Uses M29 = safe_primorial(29) = 1,336,897,409,047,200 (~1.337e15),
// scanning t in [7,480,000, 22,480,000) => n in [1.000e22, 3.005e22]!
// Also includes alignment bonus when 31, 37, 41, 43, 47 | t!
void optimize_at_1e22(int threads) {
    u128 M = safe_primorial(29); // 1,336,897,409,047,200
    int y = 29;
    u64 t_start = 7'480'000ULL;
    u64 t_count = 15'000'000ULL; // n strictly in [1.000e22, 3.005e22]!
    std::cout << "\n=== Part B: Direct N(n)/E(n) Optimizer at n in [1e22, 3e22] on M29=" << to_dec(M) << " ===\n" << std::flush;

    // Select top 80 tightest shifts in [1, 400] ranked by (k+2)/tau((k)_{<=29})
    std::vector<std::pair<double, int>> scored;
    auto ps_y = primes_to(y);
    for (int k = 1; k <= 400; ++k) {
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
    for (int i = 0; i < 80; ++i) {
        hot_k.push_back(scored[i].second);
        uint8_t w = (scored[i].first < 4.0) ? 6 : (scored[i].first < 8.0) ? 4 : (scored[i].first < 16.0) ? 2 : 1;
        hot_w.push_back(w);
    }

    auto ps_sieve = primes_to(800);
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
    int bestN = 999999, bestE = 999999, best_ff = 0;
    u128 bestN_n = 0, bestE_n = 0, best_ff_n = 0;
    int bestN_E = 0, bestE_N = 0;

    const u64 SEG = 1 << 18; // 262,144
    u64 nsegs = (t_count + SEG - 1) / SEG;
    std::atomic<u64> next_seg{0}, eval_cnt{0};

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
                    for (u64 pos = (u64)off; pos < len; pos += (u64)p) pen[pos] += w;
                }
            }
            // Pick bottom 12 lowest-penalty t values in this segment
            uint16_t mn = 65535;
            for (u64 i = 0; i < len; ++i) if (pen[i] < mn) mn = pen[i];
            std::vector<std::pair<uint16_t, u64>> cands;
            for (u64 i = 0; i < len; ++i) if (pen[i] <= mn + 5) cands.push_back({pen[i], t0 + i});
            std::sort(cands.begin(), cands.end());
            if (cands.size() > 10) cands.resize(10);
            for (auto [sc, t] : cands) {
                u128 n = M * (u128)t;
                auto ev = evaluate_full(n, 620000, primes_65521, z);
                eval_cnt.fetch_add(1, std::memory_order_relaxed);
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
                if (imp) {
                    std::cout << "[REC pen=" << sc << "] t=" << t << " n=" << to_dec(n)
                              << " N=" << ev.N << " E=" << ev.E << "(k=" << ev.E_at_k << ")"
                              << " ff=" << ev.first_fail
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

    std::cout << "Part B done: scanned=" << t_count << ", evaluated=" << eval_cnt.load() << "\n"
              << "  BEST N(n)=" << bestN << " (E=" << bestN_E << ") at n=" << to_dec(bestN_n) << "\n"
              << "  BEST E(n)=" << bestE << " (N=" << bestE_N << ") at n=" << to_dec(bestE_n) << "\n"
              << "  BEST ff=" << best_ff << " at n=" << to_dec(best_ff_n) << "\n" << std::flush;
}

int main() {
    int threads = 16;
    hunt_14_plus_21_120(threads);
    optimize_at_1e22(threads);
    return 0;
}
