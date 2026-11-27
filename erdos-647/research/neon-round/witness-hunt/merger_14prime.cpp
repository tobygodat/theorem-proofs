// 12-Core Architectural Merger Track 2: 14-Prime-First + Bulk-Tier Pre-Filter.
//
// Target: Hunt for ALL-14-PRIME integers (K14 = 14/14) above 10^22 with minimal total
// violations N (current certified 14-prime record is N = 29 at 27150452403986778867000),
// and immediately alert if any N = 0 witness is discovered.
//
// Architecture:
//   1. Works on M37 = 2^5 * 3^3 * 5^2 * 7^2 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37
//      (= 37,400,520,199,442,400) for Branch 16, and M37_56 = 4 * M37 (= 149,602,080,797,769,600)
//      for Branch 56.
//   2. Selects ONLY bulk-quiet CRT classes ranked by exact small-prime bulk score:
//        - All primes <= 23 divide n (17*19*23 | n, cutting unscreened bulk mean from ~38 to ~30-32!)
//        - Transform B small-prime profiles (r2 in {0,16}, r5 in {0,20}, r7 in {0,35}) on Branch 16,
//          plus Branch 56 (56 mod 128, r3 in {0, 9} mod 27, r5 in {0, 20}, r7 in {0, 35})!
//        - Admissible (r29, r31, r37) ranked by exact number of extra forced primes + t2 shifts!
//   3. Ultra-fast 64-bit repeating word-mask sieve for primes 41 <= p <= P_SIEVE (701) across all 14
//      compulsory shifts, PLUS an optional joint bulk-tier pre-filter mode forbidding primes
//      41 <= p <= P_BULK_MASK (97) on the 5 tightest t2 shifts {7, 11, 13, 14, 15}.
//   4. Pure __uint128_t Montgomery base-2 strong probable prime (SPRP) test on surviving cofactors
//      (zero GMP overhead in the hot loop; ~80 ns per SPRP, ordered by smallest cofactor k=24 first!).
//   5. Any candidate passing >= 12/14 compulsory primes is logged and immediately sent to exact
//      GMP full evaluation (K=2500, B=65521, Pollard-rho) for exact (N, N_bulk, K14, E, max_k).
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <gmp.h>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using u64 = uint64_t;
using u32 = uint32_t;
using u8 = uint8_t;
using u128 = __uint128_t;

static std::vector<int> all_primes;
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

static std::string decimal_u128(u128 n) {
  if (!n) return "0";
  std::string s;
  while (n) {
    s.push_back(char('0' + n % 10));
    n /= 10;
  }
  std::reverse(s.begin(), s.end());
  return s;
}

static inline u32 mod_inv32(u32 a, u32 p) {
  u32 r = 1, e = p - 2;
  a %= p;
  while (e) {
    if (e & 1) r = (u32)((u64)r * a % p);
    a = (u32)((u64)a * a % p);
    e >>= 1;
  }
  return r;
}

// Fast exact 128-bit Montgomery arithmetic for odd moduli n < 2^126 (our cofactors are ~70-80 bits!).
// Computes a * b * R^(-1) mod n with R = 2^128 using two 64x64->128 limb steps (NO 128-bit division!).
struct Mont128 {
  u64 n0, n1; // n = n0 + 2^64 * n1 (odd, n1 < 2^62)
  u64 inv;    // -n0^(-1) mod 2^64

  explicit Mont128(u128 n) : n0((u64)n), n1((u64)(n >> 64)) {
    // Newton-Raphson for n0^(-1) mod 2^64
    u64 x = n0;
    x *= 2 - n0 * x;
    x *= 2 - n0 * x;
    x *= 2 - n0 * x;
    x *= 2 - n0 * x;
    x *= 2 - n0 * x;
    inv = ~x + 1; // -n0^(-1) mod 2^64
  }

  // CIOS 2-limb Montgomery multiplication: returns (a * b * 2^-128) mod n (assuming a, b < n < 2^126)
  inline u128 mul(u128 a, u128 b) const {
    const u64 a0 = (u64)a, a1 = (u64)(a >> 64);
    const u64 b0 = (u64)b, b1 = (u64)(b >> 64);
    // Step 0: t = a * b0
    u128 p = (u128)a0 * b0;
    u64 t0 = (u64)p;
    p = (u128)a1 * b0 + (u64)(p >> 64);
    u64 t1 = (u64)p;
    u64 t2 = (u64)(p >> 64);

    // Montgomery reduction 0: m = t0 * inv mod 2^64; t = (t + m * n) / 2^64
    u64 m = t0 * inv;
    p = (u128)m * n0 + t0;
    u128 q = (u128)m * n1 + t1 + (u64)(p >> 64);
    t0 = (u64)q;
    u128 r2 = (u128)t2 + (u64)(q >> 64);
    t1 = (u64)r2;
    t2 = (u64)(r2 >> 64);

    // Step 1: t += a * b1
    p = (u128)a0 * b1 + t0;
    t0 = (u64)p;
    q = (u128)a1 * b1 + t1 + (u64)(p >> 64);
    t1 = (u64)q;
    r2 = (u128)t2 + (u64)(q >> 64);
    t2 = (u64)r2;

    // Montgomery reduction 1
    m = t0 * inv;
    p = (u128)m * n0 + t0;
    q = (u128)m * n1 + t1 + (u64)(p >> 64);
    u64 res0 = (u64)q;
    u128 res_hi = (u128)t2 + (u64)(q >> 64);
    u64 res1 = (u64)res_hi;
    u64 carry = (u64)(res_hi >> 64);

    u128 res = ((u128)res1 << 64) | res0;
    u128 nv = ((u128)n1 << 64) | n0;
    if (carry || res >= nv) res -= nv;
    return res;
  }

  // Fast base-2 strong probable prime (SPRP) test for odd n > 3, n < 2^126.
  // Computes 2^d mod n in Montgomery form using pure squaring + conditional doubling!
  inline bool sprp_base2(u128 n) const {
    // Convert 1 to Montgomery form: R mod n = (-n) mod n = (2^128 - n) mod n
    // Since n < 2^126, compute R mod n by doubling 1 or directly via (u128(0) - n) % n:
    u128 one = (~u128(0) - n + 1) % n; // (2^128 - n) % n == 2^128 % n!
    u128 minus_one = n - one;

    u128 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) {
      d >>= 1;
      ++s;
    }
    // Find highest bit of d (between 60 and 90)
    int top = (d >> 64) ? (127 - __builtin_clzll((u64)(d >> 64))) : (63 - __builtin_clzll((u64)d));

    // Binary exponentiation for base 2: x starts at 2*R mod n
    u128 x = one + one;
    if (x >= n) x -= n;
    for (int bit = top - 1; bit >= 0; --bit) {
      x = mul(x, x);
      if ((d >> bit) & 1) {
        x += x;
        if (x >= n) x -= n;
      }
    }
    if (x == one || x == minus_one) return true;
    for (int r = 1; r < s; ++r) {
      x = mul(x, x);
      if (x == minus_one) return true;
    }
    return false;
  }
};

// Independent GMP exact evaluator (K=2500, B=65521) for any candidate passing >= 12/14 forms!
static inline u64 mul_mod64(u64 a, u64 b, u64 m) { return (u128)a * b % m; }
static u64 pow_mod64(u64 a, u64 e, u64 m) {
  u64 r = 1;
  a %= m;
  while (e) {
    if (e & 1) r = mul_mod64(r, a, m);
    a = mul_mod64(a, a, m);
    e >>= 1;
  }
  return r;
}
static bool is_prime_u64(u64 n) {
  if (n < 2) return false;
  static const u64 sm[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (u64 p : sm) {
    if (n == p) return true;
    if (n % p == 0) return false;
  }
  u64 d = n - 1;
  int s = 0;
  while ((d & 1) == 0) {
    d >>= 1;
    ++s;
  }
  static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  for (u64 a : bases) {
    if (a % n == 0) continue;
    u64 x = pow_mod64(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool c = true;
    for (int r = 1; r < s; ++r) {
      x = mul_mod64(x, x, n);
      if (x == n - 1) {
        c = false;
        break;
      }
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
      x = (mul_mod64(x, x, n) + c) % n;
      y = (mul_mod64(y, y, n) + c) % n;
      y = (mul_mod64(y, y, n) + c) % n;
      d = std::gcd(x > y ? x - y : y - x, n);
    }
    if (d != n) return d;
  }
  return 1;
}
static void factor_u64(u64 n, std::vector<u64>& out) {
  if (n <= 1) return;
  if (is_prime_u64(n)) {
    out.push_back(n);
    return;
  }
  u64 d = pollard_u64(n);
  if (d <= 1 || d == n) {
    out.push_back(n);
    return;
  }
  factor_u64(d, out);
  factor_u64(n / d, out);
}
static void pollard_mpz(mpz_t res, const mpz_t n) {
  if (mpz_even_p(n)) {
    mpz_set_ui(res, 2);
    return;
  }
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
        mpz_mul(y, y, y);
        mpz_add_ui(y, y, c);
        mpz_mod(y, y, n);
      }
      unsigned long k = 0;
      while (k < r && mpz_cmp_ui(d, 1) == 0) {
        mpz_set(ys, y);
        mpz_set_ui(q, 1);
        unsigned long lim = std::min(m, r - k);
        for (unsigned long i = 0; i < lim; ++i) {
          mpz_mul(y, y, y);
          mpz_add_ui(y, y, c);
          mpz_mod(y, y, n);
          mpz_sub(tmp, x, y);
          mpz_abs(tmp, tmp);
          mpz_mul(q, q, tmp);
          mpz_mod(q, q, n);
        }
        mpz_gcd(d, q, n);
        k += m;
      }
      r <<= 1;
    }
    if (mpz_cmp(d, n) == 0) {
      do {
        mpz_mul(ys, ys, ys);
        mpz_add_ui(ys, ys, c);
        mpz_mod(ys, ys, n);
        mpz_sub(tmp, x, ys);
        mpz_abs(tmp, tmp);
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
    u64 v = mpz_get_ui(m_in);
    if (is_prime_u64(v)) return 2;
    std::vector<u64> f;
    factor_u64(v, f);
    std::sort(f.begin(), f.end());
    int t = 1;
    for (size_t i = 0; i < f.size();) {
      size_t j = i;
      while (j < f.size() && f[j] == f[i]) ++j;
      t *= (int)(j - i + 1);
      i = j;
    }
    return t;
  }
  if (mpz_probab_prime_p(m_in, 15) > 0) return 2;
  std::vector<std::string> ps;
  std::vector<mpz_t*> stk;
  auto* root = new mpz_t[1];
  mpz_init_set(*root, m_in);
  stk.push_back(root);
  while (!stk.empty()) {
    mpz_t* cur = stk.back();
    stk.pop_back();
    if (mpz_cmp_ui(*cur, 1) == 0) {
      mpz_clear(*cur);
      delete[] cur;
      continue;
    }
    if (mpz_fits_ulong_p(*cur)) {
      std::vector<u64> f;
      factor_u64(mpz_get_ui(*cur), f);
      for (u64 x : f) ps.push_back(std::to_string(x));
      mpz_clear(*cur);
      delete[] cur;
      continue;
    }
    if (mpz_probab_prime_p(*cur, 15) > 0) {
      char* s = mpz_get_str(nullptr, 10, *cur);
      ps.emplace_back(s);
      free(s);
      mpz_clear(*cur);
      delete[] cur;
      continue;
    }
    auto* d = new mpz_t[1];
    mpz_init(*d);
    pollard_mpz(*d, *cur);
    auto* q = new mpz_t[1];
    mpz_init(*q);
    mpz_divexact(*q, *cur, *d);
    mpz_clear(*cur);
    delete[] cur;
    stk.push_back(d);
    stk.push_back(q);
  }
  std::sort(ps.begin(), ps.end());
  int t = 1;
  for (size_t i = 0; i < ps.size();) {
    size_t j = i;
    while (j < ps.size() && ps[j] == ps[i]) ++j;
    t *= (int)(j - i + 1);
    i = j;
  }
  return t;
}

struct FullEval {
  int N_tot = 0, N_bulk = 0, K14 = 0, E_max = 0, max_k = 0;
};

static FullEval full_eval_u128(u128 n_u128, const std::array<int, 14>& k14) {
  const int K_full = 2500, B_full = 65521;
  const double logB = std::log((double)B_full);
  mpz_t n;
  mpz_init(n);
  std::array<u64, 2> limbs{(u64)n_u128, (u64)(n_u128 >> 64)};
  mpz_import(n, 2, -1, sizeof(u64), 0, 0, limbs.data());

  std::vector<u8> is_k14(K_full + 1, 0);
  for (int k : k14) is_k14[k] = 1;
  mpz_t* rem = new mpz_t[K_full + 1];
  std::vector<int> tau_sm(K_full + 1, 1);
  for (int k = 0; k <= K_full; ++k) mpz_init(rem[k]);
  for (int k = 1; k <= K_full; ++k) mpz_sub_ui(rem[k], n, k);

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
  FullEval res;
  for (int k = 1; k <= K_full; ++k) {
    bool k14f = is_k14[k];
    int ft = tau_sm[k];
    if (mpz_cmp_ui(rem[k], 1) != 0) {
      double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
      int max_w = std::max(1, (int)std::floor(log_r / logB));
      if (!k14f && tau_sm[k] * (1 << std::min(max_w, 20)) <= k + 2) continue;
      int tc = tau_cofactor_mpz(rem[k]);
      ft *= tc;
    }
    if (ft > k + 2) {
      res.N_tot++;
      if (!k14f) res.N_bulk++;
      if (ft - k > res.E_max) res.E_max = ft - k;
      if (k > res.max_k) res.max_k = k;
    } else if (k14f) {
      res.K14++;
    }
  }
  for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
  delete[] rem;
  mpz_clear(n);
  return res;
}

struct WordMask {
  u32 p;
  u32 invM;
  u32 inv64;
  std::vector<u64> words;
};

struct ClassJob {
  u64 R;
  u64 t_start;
  u64 length;
  int score_rank;
};

// Build word masks for a given modulus M, 14 compulsory shifts, and optional bulk shifts up to P_bulk.
static std::vector<WordMask> build_masks(u64 M, const std::array<int, 14>& k14, int P_sieve,
                                         const std::vector<int>& bulk_extra, int P_bulk) {
  std::vector<WordMask> masks;
  for (int p : all_primes) {
    if (p <= 37 || p > P_sieve) continue;
    if (M % p == 0) continue;
    u32 invM = mod_inv32((u32)(M % p), (u32)p);
    u32 inv64 = mod_inv32(64u % (u32)p, (u32)p);
    std::vector<u8> ok(p, 1);
    for (int k : k14) {
      u32 root = (u32)(((u64)(k % p) * invM) % p);
      ok[root] = 0;
    }
    if (p <= P_bulk) {
      for (int k : bulk_extra) {
        u32 root = (u32)(((u64)(k % p) * invM) % p);
        ok[root] = 0;
      }
    }
    WordMask wm{(u32)p, invM, inv64, std::vector<u64>(p, 0)};
    u32 u = 0;
    for (u32 j = 0; j < (u32)p; ++j) {
      u64 w = 0;
      for (int bit = 0; bit < 64; ++bit) {
        if (ok[u]) w |= (1ULL << bit);
        if (++u == (u32)p) u = 0;
      }
      wm.words[j] = w;
    }
    masks.push_back(std::move(wm));
  }
  return masks;
}

// Compute exact gcd(R - k, M) denominator for each of the 14 compulsory shifts!
static std::array<u64, 14> exact_denoms(u64 R, u64 M, const std::array<int, 14>& k14) {
  std::array<u64, 14> d{};
  for (int i = 0; i < 14; ++i) {
    u64 diff = (R >= (u64)k14[i]) ? (R - k14[i]) : (R + M - k14[i]);
    d[i] = std::gcd(diff, M);
  }
  return d;
}

static void run_14prime_campaign(const std::string& label, u64 M, int branch,
                                 const std::array<int, 14>& k14_sorted,
                                 const std::vector<ClassJob>& jobs, int P_sieve,
                                 const std::vector<int>& bulk_extra, int P_bulk,
                                 int num_threads, std::ofstream& log_out,
                                 double time_budget_sec) {
  // Test cofactors in decreasing shift order (smallest quotient first -> fastest SPRP!)
  std::array<int, 14> k14 = k14_sorted;
  std::reverse(k14.begin(), k14.end());

  auto masks = build_masks(M, k14, P_sieve, bulk_extra, P_bulk);
  std::cout << "\n=== START " << label << " | classes=" << jobs.size() << " M=" << M
            << " br=" << branch << " P_sieve=" << P_sieve << " P_bulk=" << P_bulk
            << " (" << bulk_extra.size() << " shifts) budget=" << time_budget_sec << "s ===\n"
            << std::flush;

  auto t_begin = std::chrono::steady_clock::now();
  std::atomic<size_t> next_job{0};
  std::atomic<bool> stop_flag{false};
  std::atomic<u64> tot_mults{0}, tot_surv{0};
  std::array<std::atomic<u64>, 15> pass_counts{};
  for (auto& a : pass_counts) a.store(0);
  std::atomic<int> best_14_N{999}, best_13_N{999}, best_12_N{999};
  std::mutex io_mtx;

  auto worker = [&](int tid) {
    constexpr u32 block_words = 4096; // 262,144 multipliers per L1 block
    std::array<u64, block_words> words;
    const size_t nM = masks.size();
    std::vector<u32> phase(nM);

    u64 loc_mults = 0, loc_surv = 0;
    std::array<u64, 15> loc_pass{};

    while (!stop_flag.load(std::memory_order_relaxed)) {
      if (tid == 0) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
        if (el >= time_budget_sec) {
          stop_flag.store(true, std::memory_order_relaxed);
          break;
        }
      }
      size_t ji = next_job.fetch_add(1, std::memory_order_relaxed);
      if (ji >= jobs.size()) break;
      const ClassJob& jb = jobs[ji];
      const u64 R = jb.R;
      const auto denoms = exact_denoms(R, M, k14);

      for (size_t mi = 0; mi < nM; ++mi) {
        const auto& wm = masks[mi];
        const u32 p = wm.p;
        const u32 initial = (u32)(((u64)(R % p) * wm.invM + (jb.t_start % p)) % p);
        phase[mi] = (u32)((u64)initial * wm.inv64 % p);
      }

      const u64 nw = (jb.length + 63) / 64;
      for (u64 j = 0; j < nw; j += block_words) {
        if (stop_flag.load(std::memory_order_relaxed)) break;
        const u32 len = (u32)std::min<u64>(block_words, nw - j);
        std::fill_n(words.data(), len, ~u64(0));

        for (size_t mi = 0; mi < nM; ++mi) {
          const auto& wm = masks[mi];
          const u32 p = wm.p;
          u32 at = phase[mi];
          u32 used = 0;
          const u64* mw = wm.words.data();
          while (used < len) {
            const u32 step = std::min(p - at, len - used);
            u64* dst = words.data() + used;
            const u64* src = mw + at;
            for (u32 i = 0; i < step; ++i) dst[i] &= src[i];
            used += step;
            at += step;
            if (at == p) at = 0;
          }
          phase[mi] = at;
        }

        if (j + len == nw && (jb.length & 63)) {
          words[len - 1] &= (1ULL << (jb.length & 63)) - 1;
        }

        for (u32 w = 0; w < len; ++w) {
          u64 alive = words[w];
          while (alive) {
            const unsigned bit = (unsigned)__builtin_ctzll(alive);
            alive &= alive - 1;
            const u64 t = jb.t_start + 64ULL * (j + w) + bit;
            const u128 n = (u128)M * t + R;
            loc_surv++;

            // Sequential base-2 Montgomery SPRP on the 14 compulsory cofactors!
            int passed = 0;
            for (int fi = 0; fi < 14; ++fi) {
              u128 q = (n - (u32)k14[fi]) / denoms[fi];
              // Remove any accidental extra power of small primes dividing M/denoms?
              // Wait: for M37 on zero-extra/B16 classes, denoms[fi] is the exact small-prime part
              // except possibly higher powers of {2,3,5,7} if M doesn't saturate them;
              // check oddness first (q must be odd for Mont128!).
              if ((q & 1) == 0) {
                while ((q & 1) == 0) q >>= 1;
              }
              if (q < 3) break;
              Mont128 mont(q);
              if (!mont.sprp_base2(q)) break;
              passed++;
              loc_pass[passed]++;
            }

            if (passed >= 12) {
              // Exact full evaluation up to K=2500 (including verifying true K14_pass with GMP!)
              FullEval fe = full_eval_u128(n, k14_sorted);
              bool is_rec = false;
              if (fe.N_tot == 0) is_rec = true;
              if (fe.K14 == 14) {
                int prev = best_14_N.load();
                while (fe.N_tot < prev && !best_14_N.compare_exchange_weak(prev, fe.N_tot)) {}
                is_rec = true;
              } else if (fe.K14 == 13 && fe.N_tot <= 30) {
                int prev = best_13_N.load();
                while (fe.N_tot < prev && !best_13_N.compare_exchange_weak(prev, fe.N_tot)) {}
                is_rec = (fe.N_tot <= 26);
              } else if (fe.K14 == 12 && fe.N_tot <= 25) {
                int prev = best_12_N.load();
                while (fe.N_tot < prev && !best_12_N.compare_exchange_weak(prev, fe.N_tot)) {}
                is_rec = true;
              }
              if (fe.K14 >= 13 || is_rec || fe.N_tot <= 24) {
                std::lock_guard<std::mutex> lk(io_mtx);
                std::ostringstream oss;
                oss << "HIT14 [" << label << "] n=" << decimal_u128(n) << " R=" << R << " t=" << t
                    << " K14=" << fe.K14 << "/14 N=" << fe.N_tot << " bulk=" << fe.N_bulk
                    << " E=" << fe.E_max << " max_k=" << fe.max_k
                    << (fe.N_tot == 0 ? " ***WITNESS***" : "")
                    << (fe.K14 == 14 ? " ***ALL14***" : "") << "\n";
                std::cout << "  " << oss.str() << std::flush;
                log_out << oss.str();
                log_out.flush();
              }
            }
          }
        }
        loc_mults += std::min<u64>(64ULL * len, jb.length - 64ULL * j);
      }

      if (ji > 0 && ji % 25000 == 0) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
        std::lock_guard<std::mutex> lk(io_mtx);
        std::cout << "  [" << label << " job " << ji << "/" << jobs.size() << " @ " << std::fixed
                  << std::setprecision(1) << el << "s | best14_N=" << best_14_N.load()
                  << " best13_N=" << best_13_N.load() << " best12_N=" << best_12_N.load() << "]\n"
                  << std::flush;
      }
    }

    tot_mults.fetch_add(loc_mults, std::memory_order_relaxed);
    tot_surv.fetch_add(loc_surv, std::memory_order_relaxed);
    for (int i = 1; i <= 14; ++i) pass_counts[i].fetch_add(loc_pass[i], std::memory_order_relaxed);
  };

  std::vector<std::thread> ths;
  for (int t = 0; t < num_threads; ++t) ths.emplace_back(worker, t);
  for (auto& th : ths) th.join();

  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
  std::ostringstream oss;
  oss << "=== DONE " << label << ": mults=" << tot_mults.load() << " sec=" << std::fixed
      << std::setprecision(2) << sec << " rate=" << (tot_mults.load() / std::max(0.01, sec) / 1e9)
      << "B/s surv=" << tot_surv.load() << " | best14_N=" << best_14_N.load()
      << " best13_N=" << best_13_N.load() << " best12_N=" << best_12_N.load() << "\n"
      << "  pass_counts[1..14]:";
  for (int i = 1; i <= 14; ++i) oss << " " << i << ":" << pass_counts[i].load();
  oss << "\n";
  std::cout << oss.str() << std::flush;
  log_out << oss.str();
  log_out.flush();
}

// Fast exact local bulk penalty score for a residue R mod M37 (counts forced extra + t2 shifts up to 240)
static int quick_class_bulk_penalty(u64 R, u64 M, const std::array<int, 14>& k14) {
  static constexpr std::array<int, 12> ps{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  std::array<u8, 256> in_k14{};
  for (int k : k14) if (k < 256) in_k14[k] = 1;

  int pen = 0;
  // Penalize nonzero residues at 17, 19, 23, 29, 31, 37 (zero residue = lowest bulk mean!)
  for (int p : {17, 19, 23, 29, 31, 37}) {
    if (R % p != 0) pen += (p <= 23 ? 30 : 12);
  }
  // Exact local tau(gcd(R-k, M)) for k <= 240
  for (int k = 1; k <= 240; ++k) {
    if (in_k14[k]) continue;
    u64 diff = (R >= (u64)k) ? (R - k) : (R + M - k);
    u64 g = std::gcd(diff, M);
    int tg = 1;
    for (int p : ps) {
      if (g % p == 0) {
        int e = 0;
        while (g % p == 0) { g /= p; ++e; }
        tg *= (e + 1);
      }
    }
    if (4 * tg > k + 2) pen += 100;     // extra forced prime shift
    else if (8 * tg > k + 2) pen += 5;  // t2 shift
  }
  return pen;
}

static u64 crt_u64(const std::vector<std::pair<u64, u64>>& congs) {
  u128 R = 0, M = 1;
  for (auto [ri, mi] : congs) {
    ri %= mi;
    // M is coprime to mi; find M^(-1) mod mi
    u64 mmod = (u64)(M % mi);
    // Extended Euclidean for modular inverse
    int64_t a = mmod, b = mi, u = 1, v = 0;
    while (b) {
      int64_t q = a / b;
      int64_t t = a - q * b; a = b; b = t;
      t = u - q * v; u = v; v = t;
    }
    u64 inv = (u < 0) ? (u64)(u + mi) : (u64)u;
    u64 cur = (u64)(R % mi);
    u64 diff = (ri + mi - cur) % mi;
    u64 k = (u64)((u128)diff * inv % mi);
    R += M * k;
    M *= mi;
  }
  return (u64)R;
}

int main(int argc, char** argv) {
  int num_threads = (argc >= 2) ? std::stoi(argv[1]) : 12;
  double budget_each = (argc >= 3) ? std::stod(argv[2]) : 120.0;
  init_primes(65536);

  // Sanity check Mont128 against GMP on known primes & composites around 10^22!
  {
    u128 p_test = (u128)100000000000ULL * 100000000000ULL + 9; // check via GMP
    mpz_t z;
    mpz_init(z);
    for (u64 off = 1; off < 200; off += 2) {
      u128 v = p_test + off;
      std::array<u64, 2> l{(u64)v, (u64)(v >> 64)};
      mpz_import(z, 2, -1, sizeof(u64), 0, 0, l.data());
      bool gmp_p = (mpz_probab_prime_p(z, 15) > 0);
      Mont128 mt(v);
      bool m_p = mt.sprp_base2(v);
      if (gmp_p != m_p) {
        std::cerr << "MONT128 MISMATCH at " << decimal_u128(v) << " gmp=" << gmp_p << " mont=" << m_p << "\n";
        return 1;
      }
    }
    mpz_clear(z);
    std::cout << "[PASS] Mont128 SPRP self-test matched GMP 100/100 around 10^22.\n" << std::flush;
  }

  std::ofstream log_out("research/neon-round/witness-hunt/logs/merger_14prime.log");

  const std::array<int, 14> K14_16{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24};
  const std::array<int, 14> K14_56{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24, 56};
  const u64 M37 = 37400520199442400ULL;    // 2^5 * 3^3 * 5^2 * 7^2 * 11..37
  const u64 M37_56 = 149602080797769600ULL; // 2^7 * 3^3 * 5^2 * 7^2 * 11..37

  // Collect admissible residues for p in {17, 19, 23, 29, 31, 37} avoiding K14_16
  auto admissible_p = [](int p, const std::array<int, 14>& k14) {
    std::vector<u64> out;
    for (int r = 0; r < p; ++r) {
      bool ok = true;
      for (int k : k14) if (k % p == r) { ok = false; break; }
      if (ok) out.push_back((u64)r);
    }
    return out;
  };

  // Build ranked quiet-bulk M37 Branch-16 classes!
  // Include ALL 8 Transform B (r2 in {0,16}, r5 in {0,20}, r7 in {0,35}) x
  // ALL (r17, r19, r23) with AT LEAST TWO of {17,19,23} == 0 x ALL admissible (r29, r31, r37)!
  // Wait: that's 8 * (1 + 5 + 7 + 10) * 15 * 17 * 23 = 8 * 23 * 5865 = 1,079,160 classes!
  // Let's generate the top 350,000 quietest classes (starting with ALL 46,920 classes having 17*19*23 | n!)
  // Wait: generating & scoring 46,920 classes with 17*19*23 | n + 200,000 with >=2 zeros takes ~1 second!
  // Better yet: precompute CRT basis mod M37 so class construction is instantaneous!
  std::vector<ClassJob> jobs16;
  {
    auto a17 = admissible_p(17, K14_16);
    auto a19 = admissible_p(19, K14_16);
    auto a23 = admissible_p(23, K14_16);
    auto a29 = admissible_p(29, K14_16);
    auto a31 = admissible_p(31, K14_16);
    auto a37 = admissible_p(37, K14_16);

    // Precompute CRT basis mod M37 for {32, 25, 49, 17, 19, 23, 29, 31, 37}
    const std::array<u64, 9> mods{32, 25, 49, 17, 19, 23, 29, 31, 37};
    std::array<u64, 9> basis{};
    for (int i = 0; i < 9; ++i) {
      std::vector<std::pair<u64, u64>> c;
      c.push_back({0, 27});
      c.push_back({0, 143});
      for (int j = 0; j < 9; ++j) c.push_back({j == i ? 1ULL : 0ULL, mods[j]});
      basis[i] = crt_u64(c);
    }

    // Build all (r17, r19, r23) with >= 2 zeros (23 triples: (0,0,0) first!)
    std::vector<std::array<u64, 3>> tri17_23;
    tri17_23.push_back({0, 0, 0});
    for (u64 r23 : a23) if (r23) tri17_23.push_back({0, 0, r23});
    for (u64 r19 : a19) if (r19) tri17_23.push_back({0, r19, 0});
    for (u64 r17 : a17) if (r17) tri17_23.push_back({r17, 0, 0});

    // Rank (r29, r31, r37) by number of zeros + small-prime bulk quietness
    // Order: all-zero, 2-zero, 1-zero, 0-zero (preferring strict Transform C residues first!)
    auto pref_score = [](u64 r, int p) -> int {
      if (r == 0) return 0;
      if (p == 29 && (r == 17 || r == 23)) return 1;
      if (p == 31 && r == 19) return 1;
      if (p == 37 && (r == 25 || r == 29 || r == 31 || r == 34)) return 1;
      return 3;
    };

    // Range strictly inside [1e22, 5e23]: t_start = 267376, len = 13,101,422 (~13.1M pts/class!)
    // Wait: to keep log(n) ULTRA LOW (maximizing BOTH p14 and low N_bulk!),
    // scan [1e22, 1e23] (2,406,384 pts/class) across the best classes FIRST,
    // and [1e22, 5e23] (13.1M pts/class) for the absolute quietest 17*19*23 | n classes!
    // Check: 46,920 classes with 17*19*23 | n x 13.1M pts = 6.14e11 pts!
    // Wait: at 30B/s, 6.14e11 pts takes only 20 seconds!
    // So across ALL 1,079,160 classes with >=2 of {17,19,23} zero in [1e22, 1.5e23] (3.74M pts/class -> 4.0e12 pts!),
    // every single integer has log10(n) in [22.0, 23.17] AND >=2 of {17,19,23} dividing n!!
    // Let's sort by exact bulk quality so the VERY BEST classes run first!
    struct RawClass {
      u64 R;
      int rank;
    };
    std::vector<RawClass> rc;
    rc.reserve(1100000);
    for (size_t ti = 0; ti < tri17_23.size(); ++ti) {
      auto [r17, r19, r23] = tri17_23[ti];
      int z17 = (r17 != 0) + (r19 != 0) + (r23 != 0);
      u64 base_17 = ((u128)basis[3] * r17 + (u128)basis[4] * r19 + (u128)basis[5] * r23) % M37;
      for (u64 r2 : {0ULL, 16ULL})
        for (u64 r5 : {0ULL, 20ULL})
          for (u64 r7 : {0ULL, 35ULL}) {
            u64 base_sm = (base_17 + (u128)basis[0] * r2 + (u128)basis[1] * r5 + (u128)basis[2] * r7) % M37;
            int sm_pen = (r2 != 0) + (r5 != 0) + (r7 != 0);
            for (u64 r29 : a29) {
              int p29 = pref_score(r29, 29);
              u64 b29 = (base_sm + (u128)basis[6] * r29) % M37;
              for (u64 r31 : a31) {
                int p31 = pref_score(r31, 31);
                u64 b31 = (b29 + (u128)basis[7] * r31) % M37;
                for (u64 r37 : a37) {
                  int p37 = pref_score(r37, 37);
                  u64 R = (b31 + (u128)basis[8] * r37) % M37;
                  int rank = z17 * 50 + (p29 + p31 + p37) * 5 + sm_pen;
                  rc.push_back({R, rank});
                }
              }
            }
          }
    }
    std::sort(rc.begin(), rc.end(), [](const RawClass& a, const RawClass& b) {
      return a.rank < b.rank;
    });
    // Assign [1e22, 2e23] (5,080,144 pts/class) to the top 46,920 (all 17*19*23 | n)
    // and [1e22, 1.5e23] (3,743,264 pts/class) to the next 950,000!
    // Total = ~3.8e12 ultra-low-log(n), ultra-quiet M37 multipliers!
    jobs16.reserve(rc.size());
    for (size_t i = 0; i < rc.size(); ++i) {
      u64 len = (rc[i].rank < 50) ? 5080144ULL : 3743264ULL;
      jobs16.push_back({rc[i].R, 267376ULL, len, rc[i].rank});
    }
    std::cout << "Prepared " << jobs16.size() << " quiet-bulk Branch-16 M37 classes (top 46,920 have 17*19*23 | n).\n"
              << std::flush;
  }

  // CAMPAIGN 1: Pure 14-Prime-First on the quietest 17*19*23|n M37 classes (no extra bulk mask -> max 14-prime rate!)
  // P_sieve = 701 (113 primes, blazing fast!)
  run_14prime_campaign("TRACK2A_M37_QUIET_14PRIME", M37, 16, K14_16, jobs16, 701, {}, 0, num_threads,
                       log_out, budget_each);

  // CAMPAIGN 2: Joint Architectural Merger! Same quiet M37 classes, PLUS exact t2 bulk pre-filter
  // forbidding primes 41 <= p <= 97 on the 5 tightest t2 bulk shifts {7, 11, 13, 14, 15} inside the word mask!
  // Start slightly shifted into [2e23, 4e23] or disjoint classes so we explore fresh multipliers!
  {
    std::vector<ClassJob> jobs16_joint;
    jobs16_joint.reserve(jobs16.size());
    for (const auto& jb : jobs16) {
      // Scan [1e22, 2e23] with joint bulk pre-filter on top 500,000 quietest classes
      jobs16_joint.push_back({jb.R, 267376ULL, 5080144ULL, jb.score_rank});
      if (jobs16_joint.size() >= 600000) break;
    }
    run_14prime_campaign("TRACK2B_M37_JOINT_T2_14PRIME", M37, 16, K14_16, jobs16_joint, 701,
                         {7, 11, 13, 14, 15}, 97, num_threads, log_out, budget_each);
  }

  // CAMPAIGN 3: Branch-56 Quiet 14-Prime Merger (56 mod 128, r3 in {0, 9} mod 27, 17*19*23 | n)!
  // Includes the n == 9 mod 27 minimal-23-almost-prime family!
  {
    auto a29 = admissible_p(29, K14_56);
    auto a31 = admissible_p(31, K14_56);
    auto a37 = admissible_p(37, K14_56);
    auto a23 = admissible_p(23, K14_56);
    auto a19 = admissible_p(19, K14_56);
    auto a17 = admissible_p(17, K14_56);

    const std::array<u64, 9> mods{128, 27, 25, 49, 17, 19, 23, 29, 31};
    // Build via crt_u64 basis mod M37_56 (10 moduli including 37!)
    const std::array<u64, 10> m56{128, 27, 25, 49, 17, 19, 23, 29, 31, 37};
    std::array<u64, 10> b56{};
    for (int i = 0; i < 10; ++i) {
      std::vector<std::pair<u64, u64>> c;
      c.push_back({0, 143});
      for (int j = 0; j < 10; ++j) c.push_back({j == i ? 1ULL : 0ULL, m56[j]});
      b56[i] = crt_u64(c);
    }
    std::vector<std::array<u64, 3>> tri;
    tri.push_back({0, 0, 0});
    for (u64 r23 : a23) if (r23) tri.push_back({0, 0, r23});
    for (u64 r19 : a19) if (r19) tri.push_back({0, r19, 0});
    for (u64 r17 : a17) if (r17) tri.push_back({r17, 0, 0});

    std::vector<ClassJob> jobs56;
    u64 base_56 = (u64)((u128)b56[0] * 56 % M37_56);
    for (auto [r17, r19, r23] : tri) {
      int z17 = (r17 != 0) + (r19 != 0) + (r23 != 0);
      u64 c1 = (base_56 + (u128)b56[4] * r17 + (u128)b56[5] * r19 + (u128)b56[6] * r23) % M37_56;
      for (u64 r3 : {9ULL, 0ULL}) // Put n=9 mod 27 minimal-23-almost-prime family FIRST!
        for (u64 r5 : {0ULL}) // 25 | n avoids the 15th prime at k=120!
          for (u64 r7 : {0ULL, 35ULL}) {
            u64 c2 = (c1 + (u128)b56[1] * r3 + (u128)b56[2] * r5 + (u128)b56[3] * r7) % M37_56;
            for (u64 r29 : a29) {
              u64 c3 = (c2 + (u128)b56[7] * r29) % M37_56;
              for (u64 r31 : a31) {
                u64 c4 = (c3 + (u128)b56[8] * r31) % M37_56;
                for (u64 r37 : a37) {
                  u64 R = (c4 + (u128)b56[9] * r37) % M37_56;
                  int rank = z17 * 50 + (r29 != 0) * 10 + (r31 != 0) * 10 + (r37 != 0) * 10 + (r7 != 0) * 2;
                  // [1e22, 3e23]: t_start = 66844, len = 1,938,476
                  jobs56.push_back({R, 66844ULL, 1938476ULL, rank});
                }
              }
            }
          }
    }
    std::sort(jobs56.begin(), jobs56.end(), [](const ClassJob& a, const ClassJob& b) {
      return a.score_rank < b.score_rank;
    });
    run_14prime_campaign("TRACK2C_BR56_QUIET_14PRIME", M37_56, 56, K14_56, jobs56, 701, {}, 0,
                         num_threads, log_out, budget_each * 0.6);
  }

  return 0;
}
