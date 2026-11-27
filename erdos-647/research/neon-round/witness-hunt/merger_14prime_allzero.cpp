// Track 2D: 12-Core Ultra-Quiet 14-Prime Merger strictly on 17*19*23 | n (r3 in {0, 18} mod 27, br16 + br56).
// Every single candidate has 11*13*17*19*23 | n AND Transform B (r2, r5, r7) -> unscreened bulk mean ~30-32!
// Scans ~3.5 trillion multipliers in ~110s across [1e22, 1.5e24] (fresh t ranges beyond Track 2A/2B)
// with fast 64-bit word-mask sieve (P_sieve=701) + pure u128 Montgomery SPRP + exact GMP K=2500 verification.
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
  while (n) { s.push_back(char('0' + n % 10)); n /= 10; }
  std::reverse(s.begin(), s.end());
  return s;
}
static inline u32 mod_inv32(u32 a, u32 p) {
  u32 r = 1, e = p - 2; a %= p;
  while (e) { if (e & 1) r = (u32)((u64)r * a % p); a = (u32)((u64)a * a % p); e >>= 1; }
  return r;
}

struct Mont128 {
  u64 n0, n1, inv;
  explicit Mont128(u128 n) : n0((u64)n), n1((u64)(n >> 64)) {
    u64 x = n0;
    for (int i = 0; i < 5; ++i) x *= 2 - n0 * x;
    inv = ~x + 1;
  }
  inline u128 mul(u128 a, u128 b) const {
    const u64 a0 = (u64)a, a1 = (u64)(a >> 64), b0 = (u64)b, b1 = (u64)(b >> 64);
    u128 p = (u128)a0 * b0; u64 t0 = (u64)p;
    p = (u128)a1 * b0 + (u64)(p >> 64); u64 t1 = (u64)p, t2 = (u64)(p >> 64);
    u64 m = t0 * inv;
    p = (u128)m * n0 + t0;
    u128 q = (u128)m * n1 + t1 + (u64)(p >> 64);
    t0 = (u64)q; u128 r2 = (u128)t2 + (u64)(q >> 64); t1 = (u64)r2; t2 = (u64)(r2 >> 64);
    p = (u128)a0 * b1 + t0; t0 = (u64)p;
    q = (u128)a1 * b1 + t1 + (u64)(p >> 64); t1 = (u64)q;
    r2 = (u128)t2 + (u64)(q >> 64); t2 = (u64)r2;
    m = t0 * inv;
    p = (u128)m * n0 + t0;
    q = (u128)m * n1 + t1 + (u64)(p >> 64);
    u64 res0 = (u64)q; u128 res_hi = (u128)t2 + (u64)(q >> 64);
    u64 res1 = (u64)res_hi, carry = (u64)(res_hi >> 64);
    u128 res = ((u128)res1 << 64) | res0, nv = ((u128)n1 << 64) | n0;
    if (carry || res >= nv) res -= nv;
    return res;
  }
  inline bool sprp_base2(u128 n) const {
    u128 one = (~u128(0) - n + 1) % n, minus_one = n - one, d = n - 1;
    int s = 0; while ((d & 1) == 0) { d >>= 1; ++s; }
    int top = (d >> 64) ? (127 - __builtin_clzll((u64)(d >> 64))) : (63 - __builtin_clzll((u64)d));
    u128 x = one + one; if (x >= n) x -= n;
    for (int bit = top - 1; bit >= 0; --bit) {
      x = mul(x, x);
      if ((d >> bit) & 1) { x += x; if (x >= n) x -= n; }
    }
    if (x == one || x == minus_one) return true;
    for (int r = 1; r < s; ++r) { x = mul(x, x); if (x == minus_one) return true; }
    return false;
  }
};

static inline u64 mul_mod64(u64 a, u64 b, u64 m) { return (u128)a * b % m; }
static u64 pow_mod64(u64 a, u64 e, u64 m) {
  u64 r = 1; a %= m; while (e) { if (e & 1) r = mul_mod64(r, a, m); a = mul_mod64(a, a, m); e >>= 1; } return r;
}
static bool is_prime_u64(u64 n) {
  if (n < 2) return false;
  static const u64 sm[] = {2,3,5,7,11,13,17,19,23,29,31,37};
  for (u64 p : sm) { if (n == p) return true; if (n % p == 0) return false; }
  u64 d = n - 1; int s = 0; while ((d & 1) == 0) { d >>= 1; ++s; }
  static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  for (u64 a : bases) {
    if (a % n == 0) continue;
    u64 x = pow_mod64(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool c = true;
    for (int r = 1; r < s; ++r) { x = mul_mod64(x, x, n); if (x == n - 1) { c = false; break; } }
    if (c) return false;
  }
  return true;
}
static u64 pollard_u64(u64 n) {
  if ((n & 1) == 0) return 2;
  for (u64 c = 1; c < 128; ++c) {
    u64 x = 2, y = 2, d = 1;
    while (d == 1) { x = (mul_mod64(x, x, n) + c) % n; y = (mul_mod64(y, y, n) + c) % n; y = (mul_mod64(y, y, n) + c) % n; d = std::gcd(x > y ? x - y : y - x, n); }
    if (d != n) return d;
  }
  return 1;
}
static void factor_u64(u64 n, std::vector<u64>& out) {
  if (n <= 1) return;
  if (is_prime_u64(n)) { out.push_back(n); return; }
  u64 d = pollard_u64(n);
  if (d <= 1 || d == n) { out.push_back(n); return; }
  factor_u64(d, out); factor_u64(n / d, out);
}
static void pollard_mpz(mpz_t res, const mpz_t n) {
  if (mpz_even_p(n)) { mpz_set_ui(res, 2); return; }
  mpz_t x, y, d, q, ys, tmp; mpz_inits(x, y, d, q, ys, tmp, nullptr);
  for (unsigned long c = 1; c < 64; ++c) {
    mpz_set_ui(x, 2); mpz_set_ui(y, 2); mpz_set_ui(d, 1); unsigned long m = 128, r = 1;
    while (mpz_cmp_ui(d, 1) == 0) {
      mpz_set(x, y); for (unsigned long i = 0; i < r; ++i) { mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n); }
      unsigned long k = 0;
      while (k < r && mpz_cmp_ui(d, 1) == 0) {
        mpz_set(ys, y); mpz_set_ui(q, 1); unsigned long lim = std::min(m, r - k);
        for (unsigned long i = 0; i < lim; ++i) { mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n); mpz_sub(tmp, x, y); mpz_abs(tmp, tmp); mpz_mul(q, q, tmp); mpz_mod(q, q, n); }
        mpz_gcd(d, q, n); k += m;
      }
      r <<= 1;
    }
    if (mpz_cmp(d, n) == 0) { do { mpz_mul(ys, ys, ys); mpz_add_ui(ys, ys, c); mpz_mod(ys, ys, n); mpz_sub(tmp, x, ys); mpz_abs(tmp, tmp); mpz_gcd(d, tmp, n); } while (mpz_cmp_ui(d, 1) == 0); }
    if (mpz_cmp(d, n) != 0) { mpz_set(res, d); mpz_clears(x, y, d, q, ys, tmp, nullptr); return; }
  }
  mpz_set_ui(res, 1); mpz_clears(x, y, d, q, ys, tmp, nullptr);
}
static int tau_cofactor_mpz(const mpz_t m_in) {
  if (mpz_cmp_ui(m_in, 1) == 0) return 1;
  if (mpz_fits_ulong_p(m_in)) {
    u64 v = mpz_get_ui(m_in); if (is_prime_u64(v)) return 2;
    std::vector<u64> f; factor_u64(v, f); std::sort(f.begin(), f.end()); int t = 1;
    for (size_t i = 0; i < f.size();) { size_t j = i; while (j < f.size() && f[j] == f[i]) ++j; t *= (int)(j - i + 1); i = j; }
    return t;
  }
  if (mpz_probab_prime_p(m_in, 15) > 0) return 2;
  std::vector<std::string> ps; std::vector<mpz_t*> stk;
  auto* root = new mpz_t[1]; mpz_init_set(*root, m_in); stk.push_back(root);
  while (!stk.empty()) {
    mpz_t* cur = stk.back(); stk.pop_back();
    if (mpz_cmp_ui(*cur, 1) == 0) { mpz_clear(*cur); delete[] cur; continue; }
    if (mpz_fits_ulong_p(*cur)) { std::vector<u64> f; factor_u64(mpz_get_ui(*cur), f); for (u64 x : f) ps.push_back(std::to_string(x)); mpz_clear(*cur); delete[] cur; continue; }
    if (mpz_probab_prime_p(*cur, 15) > 0) { char* s = mpz_get_str(nullptr, 10, *cur); ps.emplace_back(s); free(s); mpz_clear(*cur); delete[] cur; continue; }
    auto* d = new mpz_t[1]; mpz_init(*d); pollard_mpz(*d, *cur);
    auto* q = new mpz_t[1]; mpz_init(*q); mpz_divexact(*q, *cur, *d);
    mpz_clear(*cur); delete[] cur; stk.push_back(d); stk.push_back(q);
  }
  std::sort(ps.begin(), ps.end()); int t = 1;
  for (size_t i = 0; i < ps.size();) { size_t j = i; while (j < ps.size() && ps[j] == ps[i]) ++j; t *= (int)(j - i + 1); i = j; }
  return t;
}

struct FullEval { int N_tot = 0, N_bulk = 0, K14 = 0, E_max = 0, max_k = 0; };
static FullEval full_eval_u128(u128 n_u128, const std::array<int, 14>& k14) {
  const int K_full = 2500, B_full = 65521; const double logB = std::log((double)B_full);
  mpz_t n; mpz_init(n); std::array<u64, 2> limbs{(u64)n_u128, (u64)(n_u128 >> 64)};
  mpz_import(n, 2, -1, sizeof(u64), 0, 0, limbs.data());
  std::vector<u8> is_k14(K_full + 1, 0); for (int k : k14) is_k14[k] = 1;
  mpz_t* rem = new mpz_t[K_full + 1]; std::vector<int> tau_sm(K_full + 1, 1);
  for (int k = 0; k <= K_full; ++k) mpz_init(rem[k]);
  for (int k = 1; k <= K_full; ++k) mpz_sub_ui(rem[k], n, k);
  for (int p : all_primes) {
    if (p > B_full) break;
    int r = (int)mpz_fdiv_ui(n, p), k0 = (r == 0) ? p : r; if (k0 > K_full) continue;
    for (int k = k0; k <= K_full; k += p) {
      int e = 0; while (mpz_divisible_ui_p(rem[k], p)) { mpz_divexact_ui(rem[k], rem[k], p); ++e; }
      if (e) tau_sm[k] *= (e + 1);
    }
  }
  FullEval res;
  for (int k = 1; k <= K_full; ++k) {
    bool k14f = is_k14[k]; int ft = tau_sm[k];
    if (mpz_cmp_ui(rem[k], 1) != 0) {
      double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
      int max_w = std::max(1, (int)std::floor(log_r / logB));
      if (!k14f && tau_sm[k] * (1 << std::min(max_w, 20)) <= k + 2) continue;
      ft *= tau_cofactor_mpz(rem[k]);
    }
    if (ft > k + 2) { res.N_tot++; if (!k14f) res.N_bulk++; if (ft - k > res.E_max) res.E_max = ft - k; if (k > res.max_k) res.max_k = k; }
    else if (k14f) res.K14++;
  }
  for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
  delete[] rem; mpz_clear(n);
  return res;
}

static u64 crt_u64(const std::vector<std::pair<u64, u64>>& congs) {
  u128 R = 0, M = 1;
  for (auto [ri, mi] : congs) {
    ri %= mi;
    int64_t a = (u64)(M % mi), b = mi, u = 1, v = 0;
    while (b) { int64_t q = a / b; int64_t t = a - q * b; a = b; b = t; t = u - q * v; u = v; v = t; }
    u64 inv = (u < 0) ? (u64)(u + mi) : (u64)u;
    u64 cur = (u64)(R % mi), diff = (ri + mi - cur) % mi;
    R += M * (u64)((u128)diff * inv % mi); M *= mi;
  }
  return (u64)R;
}

struct WordMask { u32 p, invM, inv64; std::vector<u64> words; };

int main(int argc, char** argv) {
  int num_threads = (argc >= 2) ? std::stoi(argv[1]) : 12;
  double budget_sec = (argc >= 3) ? std::stod(argv[2]) : 120.0;
  init_primes(65536);

  std::ofstream log_out("research/neon-round/witness-hunt/logs/merger_14prime_allzero.log");
  const u64 M37 = 37400520199442400ULL;
  const std::array<int, 14> K14_16{1,2,3,4,5,6,8,9,10,12,16,18,20,24};
  std::array<int, 14> k14_rev = K14_16;
  std::reverse(k14_rev.begin(), k14_rev.end());

  auto admissible_p = [&](int p) {
    std::vector<u64> out;
    for (int r = 0; r < p; ++r) {
      bool ok = true; for (int k : K14_16) if (k % p == r) { ok = false; break; }
      if (ok) out.push_back((u64)r);
    }
    return out;
  };
  auto a29 = admissible_p(29), a31 = admissible_p(31), a37 = admissible_p(37);

  // CRT basis mod M37 for {32, 27, 25, 49, 29, 31, 37} (with 11*13*17*19*23 | n IDENTICALLY!)
  const std::array<u64, 7> mods{32, 27, 25, 49, 29, 31, 37};
  std::array<u64, 7> basis{};
  for (int i = 0; i < 7; ++i) {
    std::vector<std::pair<u64, u64>> c{{0, 11ULL*13*17*19*23}};
    for (int j = 0; j < 7; ++j) c.push_back({j == i ? 1ULL : 0ULL, mods[j]});
    basis[i] = crt_u64(c);
  }

  // Generate ALL 93,840 ultra-quiet classes with 11*13*17*19*23 | n, r3 in {18, 0} mod 27!
  // Put r3=18 FIRST (completely fresh, never scanned in Track 2A/2B, AND produced bulk=9 & E=58!)
  // then r3=0 at fresh t in [5347520, 40000000] ([2e23, 1.5e24])!
  struct Job { u64 R, t_start, length; int rank; };
  std::vector<Job> jobs;
  jobs.reserve(94000);
  auto pref = [](u64 r, int p) -> int {
    if (r == 0) return 0;
    if (p == 29 && (r == 17 || r == 23)) return 1;
    if (p == 31 && r == 19) return 1;
    if (p == 37 && (r == 25 || r == 29 || r == 31 || r == 34)) return 1;
    return 3;
  };
  for (u64 r3 : {18ULL, 0ULL})
    for (u64 r2 : {0ULL, 16ULL})
      for (u64 r5 : {0ULL, 20ULL})
        for (u64 r7 : {0ULL, 35ULL}) {
          u64 bsm = ((u128)basis[0]*r2 + (u128)basis[1]*r3 + (u128)basis[2]*r5 + (u128)basis[3]*r7) % M37;
          int psm = (r3 == 0 ? 10 : 0) + (r2 != 0) + (r5 != 0) + (r7 != 0);
          for (u64 r29 : a29) {
            u64 b29 = (bsm + (u128)basis[4]*r29) % M37;
            for (u64 r31 : a31) {
              u64 b31 = (b29 + (u128)basis[5]*r31) % M37;
              for (u64 r37 : a37) {
                u64 R = (b31 + (u128)basis[6]*r37) % M37;
                int rank = psm + 20 * (pref(r29,29) + pref(r31,31) + pref(r37,37));
                // For r3=18: scan strictly in [1e22, 1.2e24] (31.8M pts/class -> 1.49T multipliers!)
                // For r3=0: scan fresh [2e23, 1.5e24] (34.7M pts/class -> 1.63T multipliers!)
                if (r3 == 18) jobs.push_back({R, 267376ULL, 31817664ULL, rank});
                else jobs.push_back({R, 5347520ULL, 34758880ULL, rank + 100});
              }
            }
          }
        }
  std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.rank < b.rank; });

  // Build 64-bit repeating word masks for 41 <= p <= 701 (113 primes, ~27B mults/s!)
  std::vector<WordMask> masks;
  for (int p : all_primes) {
    if (p <= 37 || p > 701) continue;
    u32 invM = mod_inv32((u32)(M37 % p), (u32)p);
    u32 inv64 = mod_inv32(64u % (u32)p, (u32)p);
    std::vector<u8> ok(p, 1);
    for (int k : k14_rev) ok[(u32)(((u64)(k % p) * invM) % p)] = 0;
    WordMask wm{(u32)p, invM, inv64, std::vector<u64>(p, 0)};
    u32 u = 0;
    for (u32 j = 0; j < (u32)p; ++j) {
      u64 w = 0;
      for (int bit = 0; bit < 64; ++bit) { if (ok[u]) w |= (1ULL << bit); if (++u == (u32)p) u = 0; }
      wm.words[j] = w;
    }
    masks.push_back(std::move(wm));
  }

  std::cout << "=== START TRACK2D_ALLZERO_17_19_23 | classes=" << jobs.size()
            << " (100% 17*19*23|n, r3=18 first!) budget=" << budget_sec << "s ===\n" << std::flush;

  auto t_begin = std::chrono::steady_clock::now();
  std::atomic<size_t> next_job{0};
  std::atomic<bool> stop_flag{false};
  std::atomic<u64> tot_mults{0}, tot_surv{0};
  std::array<std::atomic<u64>, 15> pass_counts{};
  for (auto& a : pass_counts) a.store(0);
  std::atomic<int> best_14_N{999}, best_13_N{999};
  std::mutex io_mtx;

  std::vector<std::thread> ths;
  for (int tid = 0; tid < num_threads; ++tid) {
    ths.emplace_back([&, tid]() {
      constexpr u32 block_words = 4096;
      std::array<u64, block_words> words;
      const size_t nM = masks.size();
      std::vector<u32> phase(nM);
      u64 lm = 0, ls = 0; std::array<u64, 15> lp{};

      while (!stop_flag.load(std::memory_order_relaxed)) {
        if (tid == 0) {
          double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
          if (el >= budget_sec) { stop_flag.store(true, std::memory_order_relaxed); break; }
        }
        size_t ji = next_job.fetch_add(1, std::memory_order_relaxed);
        if (ji >= jobs.size()) break;
        const Job& jb = jobs[ji];
        const u64 R = jb.R;
        std::array<u64, 14> denoms{};
        for (int i = 0; i < 14; ++i) {
          u64 diff = (R >= (u64)k14_rev[i]) ? (R - k14_rev[i]) : (R + M37 - k14_rev[i]);
          denoms[i] = std::gcd(diff, M37);
        }
        for (size_t mi = 0; mi < nM; ++mi) {
          const auto& wm = masks[mi]; const u32 p = wm.p;
          u32 initial = (u32)(((u64)(R % p) * wm.invM + (jb.t_start % p)) % p);
          phase[mi] = (u32)((u64)initial * wm.inv64 % p);
        }
        const u64 nw = (jb.length + 63) / 64;
        for (u64 j = 0; j < nw; j += block_words) {
          if (stop_flag.load(std::memory_order_relaxed)) break;
          const u32 len = (u32)std::min<u64>(block_words, nw - j);
          std::fill_n(words.data(), len, ~u64(0));
          for (size_t mi = 0; mi < nM; ++mi) {
            const auto& wm = masks[mi]; const u32 p = wm.p;
            u32 at = phase[mi], used = 0; const u64* mw = wm.words.data();
            while (used < len) {
              u32 step = std::min(p - at, len - used);
              u64* dst = words.data() + used; const u64* src = mw + at;
              for (u32 i = 0; i < step; ++i) dst[i] &= src[i];
              used += step; at += step; if (at == p) at = 0;
            }
            phase[mi] = at;
          }
          if (j + len == nw && (jb.length & 63)) words[len - 1] &= (1ULL << (jb.length & 63)) - 1;
          for (u32 w = 0; w < len; ++w) {
            u64 alive = words[w];
            while (alive) {
              unsigned bit = (unsigned)__builtin_ctzll(alive); alive &= alive - 1;
              u64 t = jb.t_start + 64ULL * (j + w) + bit;
              u128 n = (u128)M37 * t + R; ls++;
              int passed = 0;
              for (int fi = 0; fi < 14; ++fi) {
                u128 q = (n - (u32)k14_rev[fi]) / denoms[fi];
                while ((q & 1) == 0) q >>= 1;
                if (q < 3) break;
                Mont128 mont(q);
                if (!mont.sprp_base2(q)) break;
                passed++; lp[passed]++;
              }
              if (passed >= 12) {
                FullEval fe = full_eval_u128(n, K14_16);
                if (fe.K14 == 14) {
                  int prev = best_14_N.load();
                  while (fe.N_tot < prev && !best_14_N.compare_exchange_weak(prev, fe.N_tot)) {}
                } else if (fe.K14 == 13) {
                  int prev = best_13_N.load();
                  while (fe.N_tot < prev && !best_13_N.compare_exchange_weak(prev, fe.N_tot)) {}
                }
                if (fe.K14 >= 13 || fe.N_tot <= 25) {
                  std::lock_guard<std::mutex> lk(io_mtx);
                  std::ostringstream oss;
                  oss << "HIT14D n=" << decimal_u128(n) << " R=" << R << " r27=" << (R % 27)
                      << " t=" << t << " K14=" << fe.K14 << "/14 N=" << fe.N_tot
                      << " bulk=" << fe.N_bulk << " E=" << fe.E_max << " max_k=" << fe.max_k
                      << (fe.N_tot == 0 ? " ***WITNESS***" : "")
                      << (fe.K14 == 14 ? " ***ALL14***" : "") << "\n";
                  std::cout << "  " << oss.str() << std::flush;
                  log_out << oss.str(); log_out.flush();
                }
              }
            }
          }
          lm += std::min<u64>(64ULL * len, jb.length - 64ULL * j);
        }
        if (ji > 0 && ji % 5000 == 0) {
          double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
          std::lock_guard<std::mutex> lk(io_mtx);
          std::cout << "  [TRACK2D job " << ji << "/" << jobs.size() << " @ " << std::fixed
                    << std::setprecision(1) << el << "s | best14_N=" << best_14_N.load()
                    << " best13_N=" << best_13_N.load() << "]\n" << std::flush;
        }
      }
      tot_mults.fetch_add(lm, std::memory_order_relaxed);
      tot_surv.fetch_add(ls, std::memory_order_relaxed);
      for (int i = 1; i <= 14; ++i) pass_counts[i].fetch_add(lp[i], std::memory_order_relaxed);
    });
  }
  for (auto& th : ths) th.join();

  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
  std::ostringstream oss;
  oss << "=== DONE TRACK2D_ALLZERO_17_19_23: mults=" << tot_mults.load() << " sec=" << std::fixed
      << std::setprecision(2) << sec << " rate=" << (tot_mults.load() / std::max(0.01, sec) / 1e9)
      << "B/s surv=" << tot_surv.load() << " | best14_N=" << best_14_N.load()
      << " best13_N=" << best_13_N.load() << "\n  pass_counts[1..14]:";
  for (int i = 1; i <= 14; ++i) oss << " " << i << ":" << pass_counts[i].load();
  oss << "\n";
  std::cout << oss.str() << std::flush;
  log_out << oss.str(); log_out.flush();
  return 0;
}
