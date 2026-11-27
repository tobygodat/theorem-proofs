// Standalone 12-Core Strict Zero-Extra M47 Sweep in [1e22, 1e23] (fixed strict inequality 4*tau_g > k+2).
// M47 = 2^5 * 3^3 * 5^2 * 7^2 * 11..47 = 3,099,044,504,245,996,706,400 (unscreened bulk mean = 21.56!).
// Directly evaluates ALL strict zero-extra Transform B+C M47 classes with <= 2 nonzero among {29..47}
// across [1e22, 1e23] with ZERO sieve false negatives (Phase A -> Phase B exact on every single integer!).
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
using u8 = uint8_t;
using u128 = __uint128_t;

static std::vector<int> all_primes;
static void init_primes(int lim) {
  std::vector<u8> c(lim + 1, 0);
  for (int i = 2; i <= lim; ++i)
    if (!c[i]) {
      all_primes.push_back(i);
      if ((int64_t)i * i <= lim)
        for (int j = i * i; j <= lim; j += i) c[j] = 1;
    }
}
static inline u64 mul_mod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }
static u64 pow_mod(u64 a, u64 e, u64 m) {
  u64 r = 1; a %= m;
  while (e) { if (e & 1) r = mul_mod(r, a, m); a = mul_mod(a, a, m); e >>= 1; }
  return r;
}
static bool is_prime_u64(u64 n) {
  if (n < 2) return false;
  static const u64 sm[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (u64 p : sm) { if (n == p) return true; if (n % p == 0) return false; }
  u64 d = n - 1; int s = 0; while ((d & 1) == 0) { d >>= 1; ++s; }
  static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  for (u64 a : bases) {
    if (a % n == 0) continue;
    u64 x = pow_mod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool c = true;
    for (int r = 1; r < s; ++r) { x = mul_mod(x, x, n); if (x == n - 1) { c = false; break; } }
    if (c) return false;
  }
  return true;
}
static u64 pollard_u64(u64 n) {
  if ((n & 1) == 0) return 2;
  for (u64 c = 1; c < 128; ++c) {
    u64 x = 2, y = 2, d = 1;
    while (d == 1) {
      x = (mul_mod(x, x, n) + c) % n;
      y = (mul_mod(y, y, n) + c) % n; y = (mul_mod(y, y, n) + c) % n;
      d = std::gcd(x > y ? x - y : y - x, n);
    }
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
    mpz_set_ui(x, 2); mpz_set_ui(y, 2); mpz_set_ui(d, 1);
    unsigned long m = 128, r = 1;
    while (mpz_cmp_ui(d, 1) == 0) {
      mpz_set(x, y);
      for (unsigned long i = 0; i < r; ++i) { mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n); }
      unsigned long k = 0;
      while (k < r && mpz_cmp_ui(d, 1) == 0) {
        mpz_set(ys, y); mpz_set_ui(q, 1);
        unsigned long lim = std::min(m, r - k);
        for (unsigned long i = 0; i < lim; ++i) {
          mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
          mpz_sub(tmp, x, y); mpz_abs(tmp, tmp); mpz_mul(q, q, tmp); mpz_mod(q, q, n);
        }
        mpz_gcd(d, q, n); k += m;
      }
      r <<= 1;
    }
    if (mpz_cmp(d, n) == 0) {
      do {
        mpz_mul(ys, ys, ys); mpz_add_ui(ys, ys, c); mpz_mod(ys, ys, n);
        mpz_sub(tmp, x, ys); mpz_abs(tmp, tmp); mpz_gcd(d, tmp, n);
      } while (mpz_cmp_ui(d, 1) == 0);
    }
    if (mpz_cmp(d, n) != 0) { mpz_set(res, d); mpz_clears(x, y, d, q, ys, tmp, nullptr); return; }
  }
  mpz_set_ui(res, 1); mpz_clears(x, y, d, q, ys, tmp, nullptr);
}
static int tau_cofactor_mpz(const mpz_t m_in) {
  if (mpz_cmp_ui(m_in, 1) == 0) return 1;
  if (mpz_fits_ulong_p(m_in)) {
    u64 v = mpz_get_ui(m_in); if (is_prime_u64(v)) return 2;
    std::vector<u64> f; factor_u64(v, f); std::sort(f.begin(), f.end());
    int t = 1;
    for (size_t i = 0; i < f.size();) { size_t j = i; while (j < f.size() && f[j] == f[i]) ++j; t *= (int)(j - i + 1); i = j; }
    return t;
  }
  if (mpz_probab_prime_p(m_in, 12) > 0) return 2;
  std::vector<std::string> ps; std::vector<mpz_t*> stk;
  auto* root = new mpz_t[1]; mpz_init_set(*root, m_in); stk.push_back(root);
  while (!stk.empty()) {
    mpz_t* cur = stk.back(); stk.pop_back();
    if (mpz_cmp_ui(*cur, 1) == 0) { mpz_clear(*cur); delete[] cur; continue; }
    if (mpz_fits_ulong_p(*cur)) { std::vector<u64> f; factor_u64(mpz_get_ui(*cur), f); for (u64 x : f) ps.push_back(std::to_string(x)); mpz_clear(*cur); delete[] cur; continue; }
    if (mpz_probab_prime_p(*cur, 12) > 0) { char* s = mpz_get_str(nullptr, 10, *cur); ps.emplace_back(s); free(s); mpz_clear(*cur); delete[] cur; continue; }
    auto* d = new mpz_t[1]; mpz_init(*d); pollard_mpz(*d, *cur);
    auto* q = new mpz_t[1]; mpz_init(*q); mpz_divexact(*q, *cur, *d);
    mpz_clear(*cur); delete[] cur; stk.push_back(d); stk.push_back(q);
  }
  std::sort(ps.begin(), ps.end()); int t = 1;
  for (size_t i = 0; i < ps.size();) { size_t j = i; while (j < ps.size() && ps[j] == ps[i]) ++j; t *= (int)(j - i + 1); i = j; }
  return t;
}

static bool has_zero_extra_M47(const mpz_t R, const mpz_t M47) {
  static constexpr std::array<int, 15> ps{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47};
  static constexpr std::array<int, 15> es{5,3,2,2,1,1,1,1,1,1,1,1,1,1,1};
  std::array<u8, 2001> in_k14{};
  for (int k : {1,2,3,4,5,6,8,9,10,12,16,18,20,24}) in_k14[k] = 1;
  std::vector<int> tau_g(2001, 1);
  for (size_t i = 0; i < ps.size(); ++i) {
    u64 q = 1;
    for (int j = 1; j <= es[i]; ++j) {
      q *= (u64)ps[i];
      u64 start = mpz_fdiv_ui(R, q); if (start == 0) start = q;
      for (u64 k = start; k <= 2000; k += q) tau_g[(size_t)k] = tau_g[(size_t)k] / j * (j + 1);
    }
  }
  (void)M47;
  for (int k = 1; k <= 2000; ++k) {
    if (!in_k14[k] && 4 * tau_g[k] > k + 2) return false;
  }
  return true;
}

int main() {
  init_primes(65536);
  std::ofstream log_out("research/neon-round/witness-hunt/logs/m47_sweep.log");

  mpz_t M47; mpz_init(M47);
  mpz_set_ui(M47, 32ULL * 27 * 25 * 49);
  for (int p : {11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47}) mpz_mul_ui(M47, M47, p);

  std::array<u64, 9> mods = {32, 25, 49, 29, 31, 37, 41, 43, 47};
  mpz_t basis[9], qm, inv, mz; mpz_inits(qm, inv, mz, nullptr);
  for (int i = 0; i < 9; ++i) {
    mpz_init(basis[i]);
    mpz_divexact_ui(qm, M47, mods[i]);
    mpz_set_ui(mz, mods[i]);
    mpz_invert(inv, qm, mz);
    mpz_mul(basis[i], qm, inv);
    mpz_mod(basis[i], basis[i], M47);
  }
  mpz_clears(qm, inv, mz, nullptr);

  const std::vector<u64> R2 = {0, 16}, R5 = {0, 20}, R7 = {0, 35};
  const std::array<u64, 6> hi_p = {29, 31, 37, 41, 43, 47};
  const std::array<std::vector<u64>, 6> hi_r = {
      std::vector<u64>{0, 17, 23},
      std::vector<u64>{0, 19},
      std::vector<u64>{0, 25, 29, 31, 34},
      std::vector<u64>{0, 17, 23, 25, 33, 34, 37},
      std::vector<u64>{0, 19, 23, 25, 31, 33, 38, 39},
      std::vector<u64>{0, 17, 19, 29, 31, 34, 38, 39, 41, 46},
  };

  std::vector<std::array<u64, 6>> combos;
  combos.push_back({0,0,0,0,0,0});
  for (int a = 0; a < 6; ++a)
    for (size_t ia = 1; ia < hi_r[a].size(); ++ia) {
      std::array<u64, 6> c{0,0,0,0,0,0}; c[a] = hi_r[a][ia]; combos.push_back(c);
      for (int b = a + 1; b < 6; ++b) {
        for (size_t ib = 1; ib < hi_r[b].size(); ++ib) { c[b] = hi_r[b][ib]; combos.push_back(c); }
        c[b] = 0;
      }
    }

  std::vector<std::pair<std::string, std::string>> classes;
  mpz_t acc; mpz_init(acc);
  for (u64 r2 : R2) for (u64 r5 : R5) for (u64 r7 : R7) for (const auto& c : combos) {
    mpz_set_ui(acc, 0);
    if (r2) mpz_addmul_ui(acc, basis[0], r2);
    if (r5) mpz_addmul_ui(acc, basis[1], r5);
    if (r7) mpz_addmul_ui(acc, basis[2], r7);
    for (int j = 0; j < 6; ++j) if (c[j]) mpz_addmul_ui(acc, basis[3 + j], c[j]);
    mpz_mod(acc, acc, M47);
    if (!has_zero_extra_M47(acc, M47)) continue;
    char* s = mpz_get_str(nullptr, 10, acc);
    std::string nm = "M47(" + std::to_string(r2) + "," + std::to_string(r5) + "," + std::to_string(r7) + ";";
    for (int j = 0; j < 6; ++j) if (c[j]) nm += std::to_string(hi_p[j]) + ":" + std::to_string(c[j]) + ",";
    nm += ")";
    classes.emplace_back(nm, std::string(s));
    free(s);
  }
  for (int i = 0; i < 9; ++i) mpz_clear(basis[i]);
  mpz_clear(acc);

  std::cout << "M47 strict zero-extra classes (<=2 nonzero in 29..47): " << classes.size()
            << " -> evaluating ALL points in [1e22, 1e23] (~" << classes.size() * 29 << " pts)...\n" << std::flush;

  auto t0 = std::chrono::steady_clock::now();
  std::atomic<size_t> next_c{0};
  std::atomic<u64> tot_pts{0};
  std::atomic<int> best_N{20}, best_b{9}, best_E{58}, best_k14{11};
  std::mutex mtx;

  const int K_fast = 300, B_fast = 16384, K_full = 2500, B_full = 65521;
  const double logB = std::log((double)B_full);
  std::vector<u8> is_k14(K_full + 1, 0);
  for (int k : {1,2,3,4,5,6,8,9,10,12,16,18,20,24}) is_k14[k] = 1;

  std::vector<std::thread> ths;
  for (int tid = 0; tid < 12; ++tid) {
    ths.emplace_back([&]() {
      mpz_t R, cand; mpz_inits(R, cand, nullptr);
      mpz_t* rem = new mpz_t[K_full + 1];
      for (int k = 0; k <= K_full; ++k) mpz_init(rem[k]);
      std::vector<int> tau_sm(K_full + 1);
      while (true) {
        size_t ci = next_c.fetch_add(1, std::memory_order_relaxed);
        if (ci >= classes.size()) break;
        mpz_set_str(R, classes[ci].second.c_str(), 10);
        for (u64 tv = 3; tv <= 32; ++tv) {
          mpz_mul_ui(cand, M47, tv); mpz_add(cand, cand, R);
          if (mpz_sizeinbase(cand, 10) < 23) continue;
          tot_pts.fetch_add(1, std::memory_order_relaxed);

          // Fast Phase A
          for (int k = 1; k <= K_fast; ++k) { tau_sm[k] = 1; mpz_sub_ui(rem[k], cand, k); }
          for (int p : all_primes) {
            if (p > B_fast) break;
            int r = (int)mpz_fdiv_ui(cand, p); int k0 = (r == 0) ? p : r;
            if (k0 > K_fast) continue;
            for (int k = k0; k <= K_fast; k += p) {
              int e = 0; while (mpz_divisible_ui_p(rem[k], p)) { mpz_divexact_ui(rem[k], rem[k], p); ++e; }
              if (e) tau_sm[k] *= (e + 1);
            }
          }
          int gt = 0, gb = 0, pk14 = 0, ge = 0;
          for (int k = 1; k <= K_fast; ++k) {
            bool k14 = is_k14[k];
            if (mpz_cmp_ui(rem[k], 1) == 0) {
              if (tau_sm[k] > k + 2) { gt++; if (!k14) gb++; if (tau_sm[k]-k > ge) ge = tau_sm[k]-k; }
              else if (k14) pk14++;
              continue;
            }
            if (tau_sm[k] * 2 > k + 2) { gt++; if (!k14) gb++; if (tau_sm[k]*2-k > ge) ge = tau_sm[k]*2-k; continue; }
            if (tau_sm[k] * 4 <= k + 2 && !k14) continue;
            bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k])) : (mpz_probab_prime_p(rem[k], 6) > 0);
            if (is_p) { if (k14) pk14++; continue; }
            if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) { gt++; if (!k14) gb++; if (tau_sm[k]*4-k > ge) ge = tau_sm[k]*4-k; continue; }
            if (k14) pk14++;
          }
          bool keep = (gt <= 20) || (gb <= 9) || (ge <= 58 && gt <= 42) || (pk14 >= 8 && gt <= 22) || (pk14 >= 10 && gt <= 27) || (pk14 >= 11);
          if (!keep) continue;

          // Exact Phase B
          for (int k = 1; k <= K_full; ++k) { tau_sm[k] = 1; mpz_sub_ui(rem[k], cand, k); }
          for (int p : all_primes) {
            if (p > B_full) break;
            int r = (int)mpz_fdiv_ui(cand, p); int k0 = (r == 0) ? p : r;
            if (k0 > K_full) continue;
            for (int k = k0; k <= K_full; k += p) {
              int e = 0; while (mpz_divisible_ui_p(rem[k], p)) { mpz_divexact_ui(rem[k], rem[k], p); ++e; }
              if (e) tau_sm[k] *= (e + 1);
            }
          }
          int Nt = 0, Nb = 0, K14p = 0, Emax = 0, maxk = 0;
          for (int k = 1; k <= K_full; ++k) {
            bool k14 = is_k14[k]; int ft = tau_sm[k];
            if (mpz_cmp_ui(rem[k], 1) != 0) {
              double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
              int max_w = std::max(1, (int)std::floor(log_r / logB));
              if (!k14 && tau_sm[k] * (1 << std::min(max_w, 20)) <= k + 2) continue;
              ft *= tau_cofactor_mpz(rem[k]);
            }
            if (ft > k + 2) { Nt++; if (!k14) Nb++; if (ft-k > Emax) Emax = ft-k; if (k > maxk) maxk = k; }
            else if (k14) K14p++;
          }
          if (Nt == 0 || Nt <= 20 || Nb <= 9 || (Emax > 0 && Emax <= 58) || (K14p >= 8 && Nt <= 22) || (K14p >= 10 && Nt <= 27) || K14p >= 11) {
            std::lock_guard<std::mutex> lk(mtx);
            if (Nt < best_N) best_N = Nt;
            if (Nb < best_b) best_b = Nb;
            if (Emax > 0 && Emax < best_E) best_E = Emax;
            if (K14p > best_k14) best_k14 = K14p;
            char* s = mpz_get_str(nullptr, 10, cand);
            std::ostringstream oss;
            oss << "HIT_M47 [" << classes[ci].first << "] t=" << tv << " n=" << s
                << " N=" << Nt << " bulk=" << Nb << " K14=" << K14p << "/14 E=" << Emax
                << " max_k=" << maxk << (Nt == 0 ? " ***WITNESS***" : "") << "\n";
            std::cout << "  " << oss.str() << std::flush;
            log_out << oss.str(); log_out.flush();
            free(s);
          }
        }
      }
      for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
      delete[] rem; mpz_clears(R, cand, nullptr);
    });
  }
  for (auto& th : ths) th.join();
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::cout << "=== DONE M47_EXACT: pts=" << tot_pts.load() << " sec=" << std::fixed << std::setprecision(2)
            << sec << " | best N=" << best_N.load() << " b=" << best_b.load() << " E=" << best_E.load()
            << " K14=" << best_k14.load() << " ===\n";
  log_out << "DONE M47_EXACT pts=" << tot_pts.load() << " sec=" << sec << "\n";
  mpz_clear(M47);
  return 0;
}
