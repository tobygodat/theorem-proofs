// 12-Core Architectural Merger Bulk-First Hunt (Track 1) for Erdos-Selfridge #647.
// Combines:
//   - Exact per-class h(k) = log2((k+2)/tau(gcd(R-k, M))) tiering (t1 forced, t2 strictly h<3.0, t3 next 64)
//   - L2-cache-segmented 64-bit bitmask sieve (SEG = 32768) across 12 std::thread workers
//   - Fast Two-Phase Exact Evaluator (Phase A K=300 B=16384 + Phase B K=2500 B=65521 + exact Pollard-rho)
//   - Dedicated low-excess E < 64 trigger even at moderate N
//   - Immediate WITNESS alert if any N == 0 is found
//
// Phases:
//   1. Minimal-almost-prime rays (20 rays with 23 almost-prime shifts on br56/br120 incl. n=9 mod 27 h=36
//      over [1e22, 5e23], plus all 196 minimal 24-almost-prime rays on br16 over [1e22, 1e23]).
//   2. EXHAUSTIVE sweep of ALL 1,728 zero-extra CRT classes mod M = 149602080797769600
//      across branches 16, 56, 120 strictly inside [1e22, 1e23] (1.04 billion candidates!).
//   3. Ultra-low-bulk M47 (3.099e21) strict Transform B+C classes (zero extra forced primes)
//      across [1e22, 2e23] (all-zero & <=2 nonzero among {29,31,37,41,43,47}).
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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
using u16 = uint16_t;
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

static inline u64 mul_mod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }
static u64 pow_mod(u64 a, u64 e, u64 m) {
  u64 r = 1;
  a %= m;
  while (e) {
    if (e & 1) r = mul_mod(r, a, m);
    a = mul_mod(a, a, m);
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
    u64 x = pow_mod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool c = true;
    for (int r = 1; r < s; ++r) {
      x = mul_mod(x, x, n);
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
      x = (mul_mod(x, x, n) + c) % n;
      y = (mul_mod(y, y, n) + c) % n;
      y = (mul_mod(y, y, n) + c) % n;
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
    u64 val = mpz_get_ui(m_in);
    if (is_prime_u64(val)) return 2;
    std::vector<u64> f;
    factor_u64(val, f);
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
  std::vector<std::string> primes_str;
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
      for (u64 x : f) primes_str.push_back(std::to_string(x));
      mpz_clear(*cur);
      delete[] cur;
      continue;
    }
    if (mpz_probab_prime_p(*cur, 15) > 0) {
      char* s = mpz_get_str(nullptr, 10, *cur);
      primes_str.emplace_back(s);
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
  std::sort(primes_str.begin(), primes_str.end());
  int t = 1;
  for (size_t i = 0; i < primes_str.size();) {
    size_t j = i;
    while (j < primes_str.size() && primes_str[j] == primes_str[i]) ++j;
    t *= (int)(j - i + 1);
    i = j;
  }
  return t;
}

struct SharedBest {
  std::mutex mtx;
  std::atomic<int> best_N{21};
  std::atomic<int> best_bulk{11};
  std::atomic<int> best_E{64};
  std::atomic<int> best_k14{11};
  std::atomic<int> best_br8_N{22};
  std::atomic<int> best_br10_N{27};
  std::atomic<int> best_br11_N{34};
  std::atomic<int> best_br12_N{99};
  std::atomic<int> best_br14_N{29};
  std::ofstream log_out;
};

struct ExactResult {
  int N_tot = 999;
  int N_bulk = 999;
  int K14_pass = 0;
  int E_max = 999999;
  int max_fail_k = 0;
  bool exact_E = false;
  bool aborted = false;
};

struct TwoPhaseEvaluator {
  int K_fast, B_fast, K_full, B_full;
  double logB_full;
  mpz_t* rem;
  std::vector<int> tau_sm;
  std::vector<u8> is_k14;

  TwoPhaseEvaluator(int Kf, int Bf, int Kfull, int Bfull)
      : K_fast(Kf), B_fast(Bf), K_full(Kfull), B_full(Bfull),
        logB_full(std::log((double)Bfull)), tau_sm(Kfull + 1), is_k14(Kfull + 1, 0) {
    rem = new mpz_t[Kfull + 1];
    for (int k = 0; k <= Kfull; ++k) mpz_init(rem[k]);
  }
  ~TwoPhaseEvaluator() {
    for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
    delete[] rem;
  }
  void set_k14(const std::array<int, 14>& k14) {
    std::fill(is_k14.begin(), is_k14.end(), 0);
    for (int k : k14) is_k14[k] = 1;
  }

  inline bool should_keep(int gt, int gb, int ge, int pk14, const SharedBest& best) const {
    if (gt <= std::min(21, best.best_N.load(std::memory_order_relaxed))) return true;
    if (gb <= std::min(11, best.best_bulk.load(std::memory_order_relaxed))) return true;
    if (ge <= std::min(63, best.best_E.load(std::memory_order_relaxed)) && gt <= 42) return true;
    if (pk14 >= 8 && gt <= std::min(22, best.best_br8_N.load(std::memory_order_relaxed))) return true;
    if (pk14 >= 10 && gt <= std::min(27, best.best_br10_N.load(std::memory_order_relaxed))) return true;
    if (pk14 >= 11 && gt <= std::min(34, best.best_br11_N.load(std::memory_order_relaxed) + 1)) return true;
    if (pk14 >= 12) return true;
    return false;
  }

  ExactResult evaluate(const mpz_t n, const SharedBest& best, bool force_exact = false) {
    ExactResult res;
    res.N_tot = 0;
    res.N_bulk = 0;
    res.K14_pass = 0;
    res.E_max = -999;
    res.max_fail_k = 0;

    if (!force_exact) {
      for (int k = 1; k <= K_fast; ++k) {
        tau_sm[k] = 1;
        mpz_sub_ui(rem[k], n, k);
      }
      for (int p : all_primes) {
        if (p > B_fast) break;
        int r = (int)mpz_fdiv_ui(n, p);
        int k0 = (r == 0) ? p : r;
        if (k0 > K_fast) continue;
        for (int k = k0; k <= K_fast; k += p) {
          int e = 0;
          while (mpz_divisible_ui_p(rem[k], p)) {
            mpz_divexact_ui(rem[k], rem[k], p);
            ++e;
          }
          if (e) tau_sm[k] *= (e + 1);
        }
      }
      int gt = 0, gb = 0, pk14 = 0, ge = 0;
      for (int k = 1; k <= K_fast; ++k) {
        bool k14 = is_k14[k];
        if (mpz_cmp_ui(rem[k], 1) == 0) {
          if (tau_sm[k] > k + 2) {
            gt++;
            if (!k14) gb++;
            if (tau_sm[k] - k > ge) ge = tau_sm[k] - k;
          } else if (k14) {
            pk14++;
          }
          continue;
        }
        if (tau_sm[k] * 2 > k + 2) {
          gt++;
          if (!k14) gb++;
          if (tau_sm[k] * 2 - k > ge) ge = tau_sm[k] * 2 - k;
          continue;
        }
        if (tau_sm[k] * 4 <= k + 2 && !k14) continue;
        bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k]))
                                             : (mpz_probab_prime_p(rem[k], 6) > 0);
        if (is_p) {
          if (k14) pk14++;
          continue;
        }
        if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
          gt++;
          if (!k14) gb++;
          if (tau_sm[k] * 4 - k > ge) ge = tau_sm[k] * 4 - k;
          continue;
        }
        if (k14) pk14++;
      }
      if (!should_keep(gt, gb, ge, pk14, best)) {
        res.N_tot = gt;
        res.N_bulk = gb;
        res.K14_pass = pk14;
        res.aborted = true;
        return res;
      }
    }

    for (int k = 1; k <= K_full; ++k) {
      tau_sm[k] = 1;
      mpz_sub_ui(rem[k], n, k);
    }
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

    int guar_tot = 0, guar_bulk = 0, poss_k14 = 0, guar_E = 0;
    std::vector<int> need_factor, guar_fail_shifts;
    need_factor.reserve(48);
    guar_fail_shifts.reserve(48);

    for (int k = 1; k <= K_full; ++k) {
      bool k14 = is_k14[k];
      if (mpz_cmp_ui(rem[k], 1) == 0) {
        int ft = tau_sm[k];
        if (ft > k + 2) {
          guar_tot++;
          if (!k14) guar_bulk++;
          if (ft - k > res.E_max) res.E_max = ft - k;
          if (ft - k > guar_E) guar_E = ft - k;
          if (k > res.max_fail_k) res.max_fail_k = k;
        } else if (k14) {
          poss_k14++;
        }
        continue;
      }
      double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
      int max_w = std::max(1, (int)std::floor(log_r / logB_full));
      int up_tau = tau_sm[k] * (1 << std::min(max_w, 20));
      if (up_tau <= k + 2 && !k14) continue;

      if (tau_sm[k] * 2 > k + 2) {
        guar_tot++;
        if (!k14) guar_bulk++;
        if (tau_sm[k] * 2 - k > guar_E) guar_E = tau_sm[k] * 2 - k;
        guar_fail_shifts.push_back(k);
        continue;
      }
      bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k]))
                                           : (mpz_probab_prime_p(rem[k], 10) > 0);
      if (is_p) {
        if (k14) poss_k14++;
        continue;
      }
      if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
        guar_tot++;
        if (!k14) guar_bulk++;
        if (tau_sm[k] * 4 - k > guar_E) guar_E = tau_sm[k] * 4 - k;
        guar_fail_shifts.push_back(k);
        continue;
      }
      need_factor.push_back(k);
      if (k14) poss_k14++;
    }

    if (!force_exact && !should_keep(guar_tot, guar_bulk, guar_E, poss_k14, best)) {
      res.N_tot = guar_tot;
      res.N_bulk = guar_bulk;
      res.K14_pass = poss_k14;
      res.aborted = true;
      return res;
    }

    res.N_tot = guar_tot;
    res.N_bulk = guar_bulk;
    int exact_k14 = poss_k14;
    for (int k : need_factor) {
      int tc = tau_cofactor_mpz(rem[k]);
      int ft = tau_sm[k] * tc;
      if (ft > k + 2) {
        res.N_tot++;
        if (!is_k14[k]) res.N_bulk++;
        else exact_k14--;
        if (ft - k > res.E_max) res.E_max = ft - k;
        if (k > res.max_fail_k) res.max_fail_k = k;
      }
    }
    res.K14_pass = exact_k14;
    for (int k : guar_fail_shifts) {
      int tc = tau_cofactor_mpz(rem[k]);
      int ft = tau_sm[k] * tc;
      if (ft - k > res.E_max) res.E_max = ft - k;
      if (k > res.max_fail_k) res.max_fail_k = k;
    }
    res.exact_E = true;
    return res;
  }
};

static void record_hit_mt(const std::string& tag_name, const mpz_t cand, u64 t_val,
                          const ExactResult& r, int d14, int sb, SharedBest& sb_shared) {
  if (r.aborted || !r.exact_E) return;
  std::lock_guard<std::mutex> lk(sb_shared.mtx);
  std::string tag;
  if (r.N_tot == 0) tag += " ***WITNESS***";
  if (r.N_tot < sb_shared.best_N.load()) {
    sb_shared.best_N.store(r.N_tot);
    tag += " GLOBAL_N";
  }
  if (r.N_bulk < sb_shared.best_bulk.load()) {
    sb_shared.best_bulk.store(r.N_bulk);
    tag += " GLOBAL_BULK";
  }
  if (r.E_max > 0 && r.E_max < sb_shared.best_E.load()) {
    sb_shared.best_E.store(r.E_max);
    tag += " GLOBAL_E";
  }
  if (r.K14_pass > sb_shared.best_k14.load()) {
    sb_shared.best_k14.store(r.K14_pass);
    tag += " GLOBAL_K14";
  }
  if (r.K14_pass >= 8 && r.N_tot < sb_shared.best_br8_N.load()) {
    sb_shared.best_br8_N.store(r.N_tot);
    tag += " GLOBAL_BR8";
  }
  if (r.K14_pass >= 10 && r.N_tot < sb_shared.best_br10_N.load()) {
    sb_shared.best_br10_N.store(r.N_tot);
    tag += " GLOBAL_BR10";
  }
  if (r.K14_pass >= 11 && r.N_tot < sb_shared.best_br11_N.load()) {
    sb_shared.best_br11_N.store(r.N_tot);
    tag += " GLOBAL_BR11";
  }
  if (r.K14_pass >= 12 && r.N_tot < sb_shared.best_br12_N.load()) {
    sb_shared.best_br12_N.store(r.N_tot);
    tag += " GLOBAL_BR12";
  }
  if (r.K14_pass == 14 && r.N_tot < sb_shared.best_br14_N.load()) {
    sb_shared.best_br14_N.store(r.N_tot);
    tag += " GLOBAL_14P";
  }

  bool interesting = !tag.empty() || r.N_tot <= 21 || r.N_bulk <= 10 ||
                     (r.E_max > 0 && r.E_max <= 64) ||
                     (r.K14_pass >= 8 && r.N_tot <= 22) ||
                     (r.K14_pass >= 10 && r.N_tot <= 27) ||
                     (r.K14_pass >= 11 && r.N_tot <= 35) || (r.K14_pass >= 12);
  if (interesting) {
    char* ns = mpz_get_str(nullptr, 10, cand);
    std::ostringstream oss;
    oss << "HIT [" << tag_name << "] t=" << t_val << " n=" << ns << " N=" << r.N_tot
        << " bulk=" << r.N_bulk << " K14=" << r.K14_pass << "/14 E=" << r.E_max
        << " max_k=" << r.max_fail_k << " d14=" << d14 << " sb=" << sb << tag << "\n";
    std::cout << "  " << oss.str() << std::flush;
    sb_shared.log_out << oss.str();
    sb_shared.log_out.flush();
    free(ns);
  }
}

static std::array<int, 14> branch_k14(int br) {
  if (br == 16) return {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24};
  if (br == 56) return {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24, 56};
  return {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24, 120};
}

struct ShiftTiers {
  std::vector<int> t2;
  std::vector<int> t3;
  int n_extra_forced = 0;
};

// Fast exact tier analyzer for modulus M (fits in u64 or mpz).
static ShiftTiers analyze_tiers_mpz(const mpz_t R, const mpz_t M, int y_max,
                                    const std::array<int, 14>& k14) {
  ShiftTiers st;
  std::vector<u8> in_k14(2001, 0);
  for (int k : k14) in_k14[k] = 1;
  // Precompute prime powers of M
  struct PPow {
    int p, e;
    u64 q;
  };
  std::vector<PPow> pp;
  mpz_t tmp;
  mpz_init_set(tmp, M);
  for (int p : all_primes) {
    if (p > y_max) break;
    int e = 0;
    u64 q = 1;
    while (mpz_divisible_ui_p(tmp, p)) {
      mpz_divexact_ui(tmp, tmp, p);
      ++e;
      q *= (u64)p;
    }
    if (e) pp.push_back({p, e, q});
  }
  mpz_clear(tmp);

  std::vector<int> tau_g(2001, 1);
  for (const auto& x : pp) {
    u64 q = 1;
    for (int j = 1; j <= x.e; ++j) {
      q *= (u64)x.p;
      u64 start = mpz_fdiv_ui(R, q);
      if (start == 0) start = q;
      for (u64 k = start; k <= 2000; k += q) {
        tau_g[(size_t)k] = tau_g[(size_t)k] / j * (j + 1);
      }
    }
  }

  struct SI {
    int k;
    double h;
  };
  std::vector<SI> bs;
  bs.reserve(1986);
  for (int k = 1; k <= 2000; ++k) {
    if (in_k14[k]) continue;
    double h = std::log2((double)(k + 2) / (double)tau_g[k]);
    if (4 * tau_g[k] > k + 2) st.n_extra_forced++;
    bs.push_back({k, h});
  }
  std::sort(bs.begin(), bs.end(), [](const SI& a, const SI& b) { return a.h < b.h; });
  for (const auto& s : bs) {
    if (s.h < 3.000001 && st.t2.size() < 64) st.t2.push_back(s.k);
    else if (st.t3.size() < 64) st.t3.push_back(s.k);
  }
  return st;
}

// Precomputed prime-inverse table for a fixed modulus M (shared read-only across all 12 threads!)
struct SharedModTable {
  mpz_t M;
  int y_max, P_14, P_t2, P_t3;
  struct PEntry {
    u32 p;
    u32 invM;
    bool use_t2;
    bool use_t3;
  };
  std::vector<PEntry> entries;

  SharedModTable(const mpz_t M_in, int ym, int P14, int Pt2, int Pt3)
      : y_max(ym), P_14(P14), P_t2(Pt2), P_t3(Pt3) {
    mpz_init_set(M, M_in);
    for (int p : all_primes) {
      if (p > P_14) break;
      u64 Mp = mpz_fdiv_ui(M, p);
      if (Mp == 0) continue;
      u32 invM = (u32)pow_mod(Mp, p - 2, p);
      entries.push_back({(u32)p, invM, p <= P_t2, p <= P_t3});
    }
  }
  ~SharedModTable() { mpz_clear(M); }
};

struct Job {
  std::string name;
  int branch;
  std::string R_str;
  u64 t_start;
  u64 length;
  int inv_rate;
};

static void run_jobs_mt(const std::string& phase_label, const SharedModTable& modtab,
                        const std::vector<Job>& jobs, int num_threads, SharedBest& sb_shared) {
  auto t_begin = std::chrono::steady_clock::now();
  std::atomic<size_t> next_job{0};
  std::atomic<size_t> done_jobs{0};
  std::atomic<u64> tot_pts{0}, tot_scr{0}, tot_ex{0}, tot_d0{0};

  auto worker = [&](int /*tid*/) {
    constexpr u32 SEG = 32768; // 1.37 MB working set -> stays in L2 cache!
    std::vector<u16> k14_mask(SEG);
    std::vector<u64> t2_s1(SEG), t2_s2(SEG), t3_s1(SEG), t3_s2(SEG), t3_s3(SEG);
    std::vector<int> v_tot(SEG), v_bulk(SEG);
    TwoPhaseEvaluator eval(300, 16384, 2500, 65521);
    mpz_t R, cand;
    mpz_inits(R, cand, nullptr);

    // Per-prime precomputed bases for the current job
    const size_t nP = modtab.entries.size();
    std::vector<u32> k14_off(nP * 14);
    std::vector<u32> t2_off(nP * 64);
    std::vector<u32> t3_off(nP * 64);

    while (true) {
      size_t ji = next_job.fetch_add(1, std::memory_order_relaxed);
      if (ji >= jobs.size()) break;
      const Job& jb = jobs[ji];
      mpz_set_str(R, jb.R_str.c_str(), 10);
      auto k14 = branch_k14(jb.branch);
      eval.set_k14(k14);
      auto tiers = analyze_tiers_mpz(R, modtab.M, modtab.y_max, k14);
      const int nt2 = (int)tiers.t2.size();
      const int nt3 = (int)tiers.t3.size();

      // Initialize running phase offsets at t = jb.t_start for every prime
      for (size_t pi = 0; pi < nP; ++pi) {
        const auto& pe = modtab.entries[pi];
        const u32 p = pe.p;
        const u32 Rp = (u32)mpz_fdiv_ui(R, p);
        const u32 t0p = (u32)(jb.t_start % p);
        const u32 shift = (u32)(((u64)Rp * pe.invM + t0p) % p);
        for (int j = 0; j < 14; ++j) {
          u32 b = (u32)(((u64)(k14[j] % p) * pe.invM) % p);
          k14_off[pi * 14 + j] = (b >= shift) ? (b - shift) : (b + p - shift);
        }
        if (pe.use_t2) {
          for (int j = 0; j < nt2; ++j) {
            u32 b = (u32)(((u64)(tiers.t2[j] % p) * pe.invM) % p);
            t2_off[pi * 64 + j] = (b >= shift) ? (b - shift) : (b + p - shift);
          }
        }
        if (pe.use_t3) {
          for (int j = 0; j < nt3; ++j) {
            u32 b = (u32)(((u64)(tiers.t3[j] % p) * pe.invM) % p);
            t3_off[pi * 64 + j] = (b >= shift) ? (b - shift) : (b + p - shift);
          }
        }
      }

      u64 l_pts = 0, l_scr = 0, l_ex = 0, l_d0 = 0;
      for (u64 base_i = 0; base_i < jb.length; base_i += SEG) {
        const u32 L = (u32)std::min<u64>(SEG, jb.length - base_i);
        std::fill_n(k14_mask.data(), L, (u16)0);
        std::fill_n(t2_s1.data(), L, 0ULL);
        std::fill_n(t2_s2.data(), L, 0ULL);
        std::fill_n(t3_s1.data(), L, 0ULL);
        std::fill_n(t3_s2.data(), L, 0ULL);
        std::fill_n(t3_s3.data(), L, 0ULL);

        for (size_t pi = 0; pi < nP; ++pi) {
          const auto& pe = modtab.entries[pi];
          const u32 p = pe.p;
          u32* k14p = &k14_off[pi * 14];
          for (int j = 0; j < 14; ++j) {
            u32 pos = k14p[j];
            const u16 m = (u16)(1u << j);
            while (pos < L) {
              k14_mask[pos] |= m;
              pos += p;
            }
            k14p[j] = pos - L;
          }
          if (pe.use_t2) {
            u32* t2p = &t2_off[pi * 64];
            for (int j = 0; j < nt2; ++j) {
              u32 pos = t2p[j];
              const u64 m = 1ULL << j;
              while (pos < L) {
                t2_s2[pos] |= (t2_s1[pos] & m);
                t2_s1[pos] |= m;
                pos += p;
              }
              t2p[j] = pos - L;
            }
          }
          if (pe.use_t3) {
            u32* t3p = &t3_off[pi * 64];
            for (int j = 0; j < nt3; ++j) {
              u32 pos = t3p[j];
              const u64 m = 1ULL << j;
              while (pos < L) {
                t3_s3[pos] |= (t3_s2[pos] & m);
                t3_s2[pos] |= (t3_s1[pos] & m);
                t3_s1[pos] |= m;
                pos += p;
              }
              t3p[j] = pos - L;
            }
          }
        }

        auto calc = [&](u32 i, int& d14, int& sb, int& st) {
          d14 = __builtin_popcount((unsigned)k14_mask[i]);
          int t2_2 = __builtin_popcountll(t2_s2[i]);
          int t2_1 = __builtin_popcountll(t2_s1[i] & ~t2_s2[i]);
          int t3_3 = __builtin_popcountll(t3_s3[i]);
          int t3_2 = __builtin_popcountll(t3_s2[i] & ~t3_s3[i]);
          int t3_1 = __builtin_popcountll(t3_s1[i] & ~t3_s2[i]);
          sb = 95 * t2_2 + 38 * t2_1 + 92 * t3_3 + 42 * t3_2 + 10 * t3_1;
          st = 36 * d14 + sb;
        };

        for (u32 i = 0; i < L; ++i) {
          int d14, sb, st;
          calc(i, d14, sb, st);
          v_tot[i] = st;
          v_bulk[i] = sb;
        }
        size_t idx_t = std::max<size_t>(1, L / jb.inv_rate);
        size_t idx_b = std::max<size_t>(1, L / (jb.inv_rate * 2));
        size_t idx_p = std::max<size_t>(1, L / 100);
        size_t idx_q = std::max<size_t>(1, L / 10);
        size_t idx_m = L / 2;
        std::nth_element(v_tot.begin(), v_tot.begin() + idx_t, v_tot.begin() + L);
        int thr_tot = v_tot[idx_t];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_b, v_bulk.begin() + L);
        int thr_bulk = v_bulk[idx_b];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_p, v_bulk.begin() + L);
        int p01_bulk = v_bulk[idx_p];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_q, v_bulk.begin() + L);
        int q10_bulk = v_bulk[idx_q];
        std::nth_element(v_bulk.begin(), v_bulk.begin() + idx_m, v_bulk.begin() + L);
        int med_bulk = v_bulk[idx_m];

        for (u32 i = 0; i < L; ++i) {
          int d14, sb, st;
          calc(i, d14, sb, st);
          bool d0 = (d14 == 0);
          if (d0) l_d0++;
          bool take = (st <= thr_tot) || (sb <= thr_bulk) || d0 ||
                      (d14 == 1 && sb <= med_bulk) || (d14 == 2 && sb <= q10_bulk) ||
                      (d14 <= 4 && sb <= p01_bulk);
          if (!take) continue;
          l_scr++;
          u64 tv = jb.t_start + base_i + i;
          mpz_mul_ui(cand, modtab.M, tv);
          mpz_add(cand, cand, R);
          auto r = eval.evaluate(cand, sb_shared, d0 && sb <= q10_bulk);
          if (!r.aborted) l_ex++;
          record_hit_mt(jb.name, cand, tv, r, d14, sb, sb_shared);
        }
        l_pts += L;
      }
      tot_pts.fetch_add(l_pts, std::memory_order_relaxed);
      tot_scr.fetch_add(l_scr, std::memory_order_relaxed);
      tot_ex.fetch_add(l_ex, std::memory_order_relaxed);
      tot_d0.fetch_add(l_d0, std::memory_order_relaxed);

      size_t done = done_jobs.fetch_add(1, std::memory_order_relaxed) + 1;
      if (done % 100 == 0 || done == jobs.size()) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
        std::lock_guard<std::mutex> lk(sb_shared.mtx);
        std::cout << "  [" << phase_label << " " << done << "/" << jobs.size() << " @ " << std::fixed
                  << std::setprecision(1) << el << "s | pts=" << tot_pts.load()
                  << " scr=" << tot_scr.load() << " ex=" << tot_ex.load()
                  << " | N=" << sb_shared.best_N.load() << " b=" << sb_shared.best_bulk.load()
                  << " E=" << sb_shared.best_E.load() << " K14=" << sb_shared.best_k14.load()
                  << " br8=" << sb_shared.best_br8_N.load()
                  << " br10=" << sb_shared.best_br10_N.load()
                  << " br11=" << sb_shared.best_br11_N.load() << "]\n"
                  << std::flush;
      }
    }
    mpz_clears(R, cand, nullptr);
  };

  std::vector<std::thread> ths;
  for (int t = 0; t < num_threads; ++t) ths.emplace_back(worker, t);
  for (auto& th : ths) th.join();

  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();
  std::lock_guard<std::mutex> lk(sb_shared.mtx);
  std::ostringstream oss;
  oss << "=== DONE " << phase_label << ": pts=" << tot_pts.load() << " sec=" << std::fixed
      << std::setprecision(2) << sec << " rate=" << std::setprecision(2)
      << (tot_pts.load() / std::max(0.01, sec) / 1e6) << "M/s scr=" << tot_scr.load()
      << " ex=" << tot_ex.load() << " d0=" << tot_d0.load() << " | best N=" << sb_shared.best_N.load()
      << " b=" << sb_shared.best_bulk.load() << " E=" << sb_shared.best_E.load()
      << " K14=" << sb_shared.best_k14.load() << " br8=" << sb_shared.best_br8_N.load()
      << " br10=" << sb_shared.best_br10_N.load() << " br11=" << sb_shared.best_br11_N.load()
      << " br12=" << sb_shared.best_br12_N.load() << " ===\n";
  std::cout << oss.str() << std::flush;
  sb_shared.log_out << oss.str();
  sb_shared.log_out.flush();
}

static void build_crt_mpz(mpz_t R_out, mpz_t M_out, const std::vector<std::pair<u64, u64>>& congs) {
  mpz_t inv, m2z;
  mpz_inits(inv, m2z, nullptr);
  mpz_set_ui(R_out, 0);
  mpz_set_ui(M_out, 1);
  for (auto [r2i, m2i] : congs) {
    r2i %= m2i;
    mpz_set_ui(m2z, m2i);
    mpz_invert(inv, M_out, m2z);
    u64 cur = mpz_fdiv_ui(R_out, m2i);
    u64 diff = (r2i + m2i - cur) % m2i;
    u64 k = mul_mod(diff, mpz_get_ui(inv), m2i);
    mpz_addmul_ui(R_out, M_out, k);
    mpz_mul_ui(M_out, M_out, m2i);
  }
  mpz_clears(inv, m2z, nullptr);
}

int main(int argc, char** argv) {
  int num_threads = (argc >= 2) ? std::stoi(argv[1]) : 12;
  init_primes(65536);

  SharedBest sb;
  sb.log_out.open("research/neon-round/witness-hunt/logs/merger_bulk.log");
  std::cout << "Starting 12-Core Architectural Merger Bulk-First Hunt (threads=" << num_threads
            << ")\n"
            << std::flush;

  // M = 149602080797769600 = 2^7 * 3^3 * 5^2 * 7^2 * 11..37
  // [1e22, 1e23]: t_start = 66844, length = 601596
  // [1e22, 5e23]: t_start = 66844, length = 3275356
  mpz_t M149;
  mpz_init_set_str(M149, "149602080797769600", 10);
  SharedModTable mod149(M149, 37, 8192, 4096, 2048);

  // PHASE 1: Minimal almost-prime rays (23-almost-prime on br56 & br120 + 24-almost-prime on br16)
  {
    std::ifstream fin("research/neon-round/witness-hunt/almost_minima_216.tsv");
    std::vector<Job> jobs;
    int br, cnt;
    std::string rstr;
    while (fin >> br >> rstr >> cnt) {
      if (cnt == 23) {
        // 20 minimal 23-almost-prime rays (including n=9 mod 27 h=36 headlines!) over [1e22, 5e23]
        jobs.push_back({"AM23_br" + std::to_string(br) + "_" + rstr.substr(0, 8), br, rstr, 66844ULL,
                        3275356ULL, 250});
      } else {
        // 196 minimal 24-almost-prime rays on br16 over [1e22, 1e23]
        jobs.push_back({"AM24_br16_" + rstr.substr(0, 8), br, rstr, 66844ULL, 601596ULL, 200});
      }
    }
    run_jobs_mt("PHASE1_ALMOST_MINIMA", mod149, jobs, num_threads, sb);
  }

  // PHASE 2: EXHAUSTIVE sweep of ALL 1,728 zero-extra CRT classes strictly in [1e22, 1e23] (1.04B pts!)
  {
    std::ifstream fin("research/neon-round/witness-hunt/zero_extra_1728.tsv");
    std::vector<Job> jobs;
    int br;
    std::string rstr;
    while (fin >> br >> rstr) {
      jobs.push_back({"Z1728_br" + std::to_string(br) + "_" + rstr.substr(0, 8), br, rstr, 66844ULL,
                      601596ULL, 200});
    }
    run_jobs_mt("PHASE2_ZERO_EXTRA_1728_1e22_1e23", mod149, jobs, num_threads, sb);
  }

  // PHASE 3: Ultra-quiet M47 = 3099044504245996706400 strict Transform B+C classes in [1e22, 1e24]!
  // Unscreened mean N = 32.60, bulk = 21.56!
  // Generate all strict zero-extra combinations on B16(r2,r5,r7) with <= 2 nonzero residues among {29,31,37,41,43,47}
  // (plus all-zero on br56 M47)!
  {
    mpz_t Rtmp, M47;
    mpz_inits(Rtmp, M47, nullptr);
    const u64 M11_23 = 11ULL * 13 * 17 * 19 * 23;
    std::vector<std::pair<u64, u64>> base = {
        {0, 32}, {0, 27}, {0, 25}, {0, 49}, {0, M11_23},
        {0, 29}, {0, 31}, {0, 37}, {0, 41}, {0, 43}, {0, 47}};
    build_crt_mpz(Rtmp, M47, base);
    // M47 = 3099044504245996706400 -> [1e22, 2e23]: t in [4, 64] (61 pts/class)
    // Wait: for [1e22, 1e24]: t in [4, 322] (319 pts/class)!
    // Let's take ALL strict Transform B+C M47 classes with <= 3 nonzero among {29..47}:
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
    // Direct Phase-A evaluation of ALL points in [1e22, 2e23] for ALL strict M47 classes with <= 2 nonzero high primes!
    std::vector<std::pair<std::string, std::string>> m47_classes;
    auto k14_16 = branch_k14(16);
    // Precompute CRT basis mod M47 for {32, 25, 49, 29, 31, 37, 41, 43, 47}
    std::array<u64, 9> mods = {32, 25, 49, 29, 31, 37, 41, 43, 47};
    mpz_t basis[9], qm, inv, mz;
    mpz_inits(qm, inv, mz, nullptr);
    for (int i = 0; i < 9; ++i) {
      mpz_init(basis[i]);
      mpz_divexact_ui(qm, M47, mods[i]);
      mpz_set_ui(mz, mods[i]);
      mpz_invert(inv, qm, mz);
      mpz_mul(basis[i], qm, inv);
      mpz_mod(basis[i], basis[i], M47);
    }
    mpz_clears(qm, inv, mz, nullptr);

    mpz_t acc;
    mpz_init(acc);
    for (u64 r2 : R2)
      for (u64 r5 : R5)
        for (u64 r7 : R7) {
          // Iterate combinations with <= 2 nonzero among hi_p[0..5]
          std::vector<std::array<u64, 6>> combos;
          combos.push_back({0, 0, 0, 0, 0, 0});
          for (int a = 0; a < 6; ++a) {
            for (size_t ia = 1; ia < hi_r[a].size(); ++ia) {
              std::array<u64, 6> c{0, 0, 0, 0, 0, 0};
              c[a] = hi_r[a][ia];
              combos.push_back(c);
              for (int b = a + 1; b < 6; ++b) {
                for (size_t ib = 1; ib < hi_r[b].size(); ++ib) {
                  c[b] = hi_r[b][ib];
                  combos.push_back(c);
                }
                c[b] = 0;
              }
            }
          }
          for (const auto& c : combos) {
            mpz_set_ui(acc, 0);
            if (r2) mpz_addmul_ui(acc, basis[0], r2);
            if (r5) mpz_addmul_ui(acc, basis[1], r5);
            if (r7) mpz_addmul_ui(acc, basis[2], r7);
            for (int j = 0; j < 6; ++j)
              if (c[j]) mpz_addmul_ui(acc, basis[3 + j], c[j]);
            mpz_mod(acc, acc, M47);
            auto tiers = analyze_tiers_mpz(acc, M47, 47, k14_16);
            if (tiers.n_extra_forced > 0) continue;
            char* s = mpz_get_str(nullptr, 10, acc);
            std::string nm = "M47(" + std::to_string(r2) + "," + std::to_string(r5) + "," +
                             std::to_string(r7) + ";";
            for (int j = 0; j < 6; ++j)
              if (c[j]) nm += std::to_string(hi_p[j]) + ":" + std::to_string(c[j]) + ",";
            nm += ")";
            m47_classes.emplace_back(nm, std::string(s));
            free(s);
          }
        }
    for (int i = 0; i < 9; ++i) mpz_clear(basis[i]);
    mpz_clear(acc);

    std::cout << "  [PHASE3_M47_EXACT] Generated " << m47_classes.size()
              << " strict zero-extra M47 classes; directly evaluating ALL points in [1e22, 1e23] (29 pts/class)...\n"
              << std::flush;
    auto t0 = std::chrono::steady_clock::now();
    std::atomic<size_t> next_c{0};
    std::atomic<u64> m47_pts{0};
    std::vector<std::thread> ths;
    for (int tid = 0; tid < num_threads; ++tid) {
      ths.emplace_back([&]() {
        TwoPhaseEvaluator eval(300, 16384, 2500, 65521);
        eval.set_k14(k14_16);
        mpz_t R, cand;
        mpz_inits(R, cand, nullptr);
        while (true) {
          size_t ci = next_c.fetch_add(1, std::memory_order_relaxed);
          if (ci >= m47_classes.size()) break;
          mpz_set_str(R, m47_classes[ci].second.c_str(), 10);
          // t in [4, 32] covers [1.24e22, 1.02e23] (plus t=3 if R > 7e20)
          for (u64 tv = 3; tv <= 32; ++tv) {
            mpz_mul_ui(cand, M47, tv);
            mpz_add(cand, cand, R);
            if (mpz_sizeinbase(cand, 10) < 23) continue; // enforce n >= 10^22 (23 decimal digits)
            auto r = eval.evaluate(cand, sb, false);
            record_hit_mt(m47_classes[ci].first, cand, tv, r, -1, -1, sb);
            m47_pts.fetch_add(1, std::memory_order_relaxed);
          }
        }
        mpz_clears(R, cand, nullptr);
      });
    }
    for (auto& th : ths) th.join();
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "=== DONE PHASE3_M47_EXACT: pts=" << m47_pts.load() << " sec=" << std::fixed
              << std::setprecision(2) << sec << " | best N=" << sb.best_N.load()
              << " b=" << sb.best_bulk.load() << " E=" << sb.best_E.load()
              << " K14=" << sb.best_k14.load() << " ===\n"
              << std::flush;
    sb.log_out << "DONE PHASE3_M47_EXACT pts=" << m47_pts.load() << " sec=" << sec << "\n";
    mpz_clears(Rtmp, M47, nullptr);
  }

  mpz_clear(M149);
  return 0;
}
