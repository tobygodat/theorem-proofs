// Track 3: Untried Algebraic & Structured Families Above 10^22 (12-Core Exact Evaluation).
// Tests genuinely untried families for N = 0 witnesses and low-(N, bulk, E) anomalies:
//   1. Prime-scaled primorials: n = M_y * P with P PRIME (minimizing tau(n) itself)
//      across y = 37, 41, 43, 47, 53, 59, compared against matched composite-multiplier controls.
//   2. Admissible near-square families: n = Y^2 + b > 10^22 with 360360 | n (and M23 | n where
//      -b is a quadratic residue mod M), guaranteeing tau(n - b) = 3 when Y is prime.
//   3. High-small-prime-power & shifted-primorial families:
//      (a) Power-boosted M47: 2^a * 3^b * 5^c * 7^d * M47 > 10^22,
//      (b) Pure primorial multiples c * P_53# and c * P_59# (with 360360 | n),
//      (c) Shifted primorials P_59# + 360360 * m and P_53# * t + R.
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
  while ((d & 1) == 0) { d >>= 1; ++s; }
  static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  for (u64 a : bases) {
    if (a % n == 0) continue;
    u64 x = pow_mod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool c = true;
    for (int r = 1; r < s; ++r) {
      x = mul_mod(x, x, n);
      if (x == n - 1) { c = false; break; }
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
  if (is_prime_u64(n)) { out.push_back(n); return; }
  u64 d = pollard_u64(n);
  if (d <= 1 || d == n) { out.push_back(n); return; }
  factor_u64(d, out);
  factor_u64(n / d, out);
}
static void pollard_mpz(mpz_t res, const mpz_t n) {
  if (mpz_even_p(n)) { mpz_set_ui(res, 2); return; }
  mpz_t x, y, d, q, ys, tmp;
  mpz_inits(x, y, d, q, ys, tmp, nullptr);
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
  mpz_set_ui(res, 1);
  mpz_clears(x, y, d, q, ys, tmp, nullptr);
}
static int tau_cofactor_mpz(const mpz_t m_in) {
  if (mpz_cmp_ui(m_in, 1) == 0) return 1;
  if (mpz_fits_ulong_p(m_in)) {
    u64 v = mpz_get_ui(m_in);
    if (is_prime_u64(v)) return 2;
    std::vector<u64> f; factor_u64(v, f); std::sort(f.begin(), f.end());
    int t = 1;
    for (size_t i = 0; i < f.size();) { size_t j = i; while (j < f.size() && f[j] == f[i]) ++j; t *= (int)(j - i + 1); i = j; }
    return t;
  }
  if (mpz_probab_prime_p(m_in, 12) > 0) return 2;
  std::vector<std::string> ps;
  std::vector<mpz_t*> stk;
  auto* root = new mpz_t[1]; mpz_init_set(*root, m_in); stk.push_back(root);
  while (!stk.empty()) {
    mpz_t* cur = stk.back(); stk.pop_back();
    if (mpz_cmp_ui(*cur, 1) == 0) { mpz_clear(*cur); delete[] cur; continue; }
    if (mpz_fits_ulong_p(*cur)) {
      std::vector<u64> f; factor_u64(mpz_get_ui(*cur), f);
      for (u64 x : f) ps.push_back(std::to_string(x));
      mpz_clear(*cur); delete[] cur; continue;
    }
    if (mpz_probab_prime_p(*cur, 12) > 0) {
      char* s = mpz_get_str(nullptr, 10, *cur); ps.emplace_back(s); free(s);
      mpz_clear(*cur); delete[] cur; continue;
    }
    auto* d = new mpz_t[1]; mpz_init(*d); pollard_mpz(*d, *cur);
    auto* q = new mpz_t[1]; mpz_init(*q); mpz_divexact(*q, *cur, *d);
    mpz_clear(*cur); delete[] cur; stk.push_back(d); stk.push_back(q);
  }
  std::sort(ps.begin(), ps.end());
  int t = 1;
  for (size_t i = 0; i < ps.size();) { size_t j = i; while (j < ps.size() && ps[j] == ps[i]) ++j; t *= (int)(j - i + 1); i = j; }
  return t;
}

struct EvalOut {
  int N = 999, bulk = 999, K14 = 0, E = 999999, max_k = 0;
};

struct BatchEvaluator {
  static constexpr int K_full = 2000;
  static constexpr int B_full = 65521;
  double logB;
  mpz_t* rem;
  std::vector<int> tau_sm;
  std::vector<u8> is_k14;

  BatchEvaluator() : logB(std::log((double)B_full)), tau_sm(K_full + 1), is_k14(K_full + 1, 0) {
    rem = new mpz_t[K_full + 1];
    for (int k = 0; k <= K_full; ++k) mpz_init(rem[k]);
    for (int k : {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24}) is_k14[k] = 1;
  }
  ~BatchEvaluator() {
    for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
    delete[] rem;
  }
  EvalOut eval(const mpz_t n) {
    for (int k = 1; k <= K_full; ++k) { tau_sm[k] = 1; mpz_sub_ui(rem[k], n, k); }
    for (int p : all_primes) {
      if (p > B_full) break;
      int r = (int)mpz_fdiv_ui(n, p);
      int k0 = (r == 0) ? p : r;
      if (k0 > K_full) continue;
      for (int k = k0; k <= K_full; k += p) {
        int e = 0;
        while (mpz_divisible_ui_p(rem[k], p)) { mpz_divexact_ui(rem[k], rem[k], p); ++e; }
        if (e) tau_sm[k] *= (e + 1);
      }
    }
    EvalOut out{0, 0, 0, 0, 0};
    for (int k = 1; k <= K_full; ++k) {
      bool k14 = is_k14[k];
      int ft = tau_sm[k];
      if (mpz_cmp_ui(rem[k], 1) != 0) {
        double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
        int max_w = std::max(1, (int)std::floor(log_r / logB));
        if (!k14 && tau_sm[k] * (1 << std::min(max_w, 20)) <= k + 2) continue;
        ft *= tau_cofactor_mpz(rem[k]);
      }
      if (ft > k + 2) {
        out.N++;
        if (!k14) out.bulk++;
        if (ft - k > out.E) out.E = ft - k;
        if (k > out.max_k) out.max_k = k;
      } else if (k14) {
        out.K14++;
      }
    }
    return out;
  }
};

struct FamItem {
  std::string n_str;
  std::string note;
};

static void run_family(const std::string& fam_name, const std::vector<FamItem>& items,
                       int num_threads, std::ofstream& log_out) {
  if (items.empty()) {
    std::cout << "FAMILY " << fam_name << " | n=0 (empty)\n";
    return;
  }
  auto t0 = std::chrono::steady_clock::now();
  std::vector<EvalOut> results(items.size());
  std::atomic<size_t> next_i{0};
  std::vector<std::thread> ths;
  for (int tid = 0; tid < num_threads; ++tid) {
    ths.emplace_back([&]() {
      BatchEvaluator ev;
      mpz_t n;
      mpz_init(n);
      while (true) {
        size_t i = next_i.fetch_add(1, std::memory_order_relaxed);
        if (i >= items.size()) break;
        mpz_set_str(n, items[i].n_str.c_str(), 10);
        results[i] = ev.eval(n);
      }
      mpz_clear(n);
    });
  }
  for (auto& th : ths) th.join();

  double sumN = 0, sumB = 0, sumK = 0, sumE = 0;
  int minN = 9999, minB = 9999, minE = 999999, maxK = 0;
  size_t bestNi = 0, bestBi = 0, bestEi = 0, bestKi = 0;
  for (size_t i = 0; i < items.size(); ++i) {
    const auto& r = results[i];
    sumN += r.N; sumB += r.bulk; sumK += r.K14; sumE += r.E;
    if (r.N < minN) { minN = r.N; bestNi = i; }
    if (r.bulk < minB) { minB = r.bulk; bestBi = i; }
    if (r.E > 0 && r.E < minE) { minE = r.E; bestEi = i; }
    if (r.K14 > maxK) { maxK = r.K14; bestKi = i; }
    if (r.N == 0 || r.N <= 23 || r.bulk <= 12 || (r.E > 0 && r.E <= 70) || r.K14 >= 9) {
      std::cout << "  NOTABLE [" << fam_name << "] n=" << items[i].n_str << " (" << items[i].note
                << ") | N=" << r.N << " bulk=" << r.bulk << " K14=" << r.K14 << "/14 E=" << r.E
                << " max_k=" << r.max_k << (r.N == 0 ? " ***WITNESS***" : "") << "\n";
      log_out << "NOTABLE [" << fam_name << "] n=" << items[i].n_str << " (" << items[i].note
              << ") N=" << r.N << " bulk=" << r.bulk << " K14=" << r.K14 << "/14 E=" << r.E
              << " max_k=" << r.max_k << "\n";
    }
  }
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  double cnt = std::max(1.0, (double)items.size());
  std::ostringstream oss;
  oss << "FAMILY " << std::left << std::setw(28) << fam_name << " | n=" << std::setw(5) << items.size()
      << " meanN=" << std::fixed << std::setprecision(2) << (sumN / cnt)
      << " meanB=" << (sumB / cnt) << " meanK14=" << (sumK / cnt) << " meanE=" << (sumE / cnt)
      << " | minN=" << minN << " minB=" << minB << " minE=" << minE << " maxK14=" << maxK
      << " (" << std::setprecision(1) << sec << "s)\n"
      << "    best_N: n=" << items[bestNi].n_str << " (" << items[bestNi].note
      << ") N=" << results[bestNi].N << " b=" << results[bestNi].bulk
      << " K14=" << results[bestNi].K14 << " E=" << results[bestNi].E << "\n"
      << "    best_E: n=" << items[bestEi].n_str << " (" << items[bestEi].note
      << ") N=" << results[bestEi].N << " b=" << results[bestEi].bulk
      << " K14=" << results[bestEi].K14 << " E=" << results[bestEi].E << "\n";
  std::cout << oss.str() << std::flush;
  log_out << oss.str();
  log_out.flush();
}

static std::string mpz_str(const mpz_t z) {
  char* s = mpz_get_str(nullptr, 10, z);
  std::string out(s);
  free(s);
  return out;
}

int main(int argc, char** argv) {
  bool rest_only = (argc >= 2 && std::string(argv[1]) == "--rest");
  init_primes(65536);
  std::ofstream log_out("research/neon-round/witness-hunt/logs/untried_families.log",
                        rest_only ? std::ios::app : std::ios::trunc);
  const int nthreads = 12;

  auto make_My = [](mpz_t M, int y) {
    mpz_set_ui(M, 32ULL * 27 * 25 * 49);
    for (int p : all_primes) {
      if (p < 11) continue;
      if (p > y) break;
      mpz_mul_ui(M, M, p);
    }
  };

  mpz_t M, cand;
  mpz_inits(M, cand, nullptr);

  if (!rest_only) {
  // 1A. Prime-scaled M47: n = M47 * P for ALL primes P in [5, 4000] (548 matched pairs)
  {
    make_My(M, 47);
    std::vector<FamItem> prime_items, comp_items;
    for (u64 P = 5; P <= 4000; ++P) {
      if (is_prime_u64(P)) {
        mpz_mul_ui(cand, M, P);
        prime_items.push_back({mpz_str(cand), "P=" + std::to_string(P)});
      }
    }
    for (size_t i = 0; i < prime_items.size(); ++i) {
      u64 P = std::stoull(prime_items[i].note.substr(2));
      u64 C = P + 1;
      while (is_prime_u64(C)) C++;
      mpz_mul_ui(cand, M, C);
      comp_items.push_back({mpz_str(cand), "C=" + std::to_string(C)});
    }
    run_family("1A_M47_prime_P_5..4000", prime_items, nthreads, log_out);
    run_family("1A_M47_composite_control", comp_items, nthreads, log_out);
  }

  // 1B. Prime-scaled M43: n = M43 * P for ALL primes P in [157, 8000] (n in [1.03e22, 5.3e23])
  {
    make_My(M, 43);
    std::vector<FamItem> items;
    for (u64 P = 157; P <= 8000; ++P) {
      if (is_prime_u64(P)) {
        mpz_mul_ui(cand, M, P);
        items.push_back({mpz_str(cand), "P=" + std::to_string(P)});
      }
    }
    run_family("1B_M43_prime_P_157..8000", items, nthreads, log_out);
  }

  // 1C. Prime-scaled M53 (1.64e23) & M59 (9.69e24)
  {
    make_My(M, 53);
    std::vector<FamItem> items;
    for (u64 P = 2; P <= 1500; ++P) {
      if (is_prime_u64(P)) {
        mpz_mul_ui(cand, M, P);
        items.push_back({mpz_str(cand), "M53*P=" + std::to_string(P)});
      }
    }
    run_family("1C_M53_prime_P_2..1500", items, nthreads, log_out);

    make_My(M, 59);
    items.clear();
    for (u64 P = 2; P <= 800; ++P) {
      if (is_prime_u64(P)) {
        mpz_mul_ui(cand, M, P);
        items.push_back({mpz_str(cand), "M59*P=" + std::to_string(P)});
      }
    }
    run_family("1D_M59_prime_P_2..800", items, nthreads, log_out);
  }
  } // end !rest_only

  // 2. Admissible Near-Square Family: n = Y^2 + b > 10^22 with 360360 | n (and Y prime or prime*g!)
  // Find small b >= 1 such that -b is a quadratic residue mod 360360 = 8*9*5*7*11*13!
  {
    auto is_qr_mod = [](int val, int m) {
      val = ((val % m) + m) % m;
      for (int x = 0; x < m; ++x) if ((x * x) % m == val) return true;
      return false;
    };
    std::vector<int> good_b;
    for (int b = 1; b <= 3000; ++b) {
      if (is_qr_mod(-b, 8) && is_qr_mod(-b, 9) && is_qr_mod(-b, 5) &&
          is_qr_mod(-b, 7) && is_qr_mod(-b, 11) && is_qr_mod(-b, 13)) {
        good_b.push_back(b);
      }
    }
    std::cout << "\nFound " << good_b.size() << " near-square shifts b <= 3000 with -b = sq (mod 360360), smallest 10:";
    for (size_t i = 0; i < std::min<size_t>(10, good_b.size()); ++i) std::cout << " " << good_b[i];
    std::cout << "\n" << std::flush;

    // Test both smallest admissible b (allowing gcd(b,360360)>1, e.g. Y = g*Q) AND smallest coprime b (Y prime!)
    std::vector<int> chosen_b;
    for (int b : good_b) {
      if (chosen_b.size() < 3) chosen_b.push_back(b);
    }
    for (int b : good_b) {
      if (std::gcd(b, 360360) == 1) { chosen_b.push_back(b); break; }
    }
    std::vector<FamItem> sq_items;
    for (int b : chosen_b) {
      std::vector<u64> roots;
      for (u64 r = 1; r < 360360; ++r) {
        if ((r * r + b) % 360360 == 0) roots.push_back(r);
      }
      u64 base_k = 277501ULL;
      int added = 0;
      for (u64 dk = 0; dk < 2000 && added < 200; ++dk) {
        for (u64 r : roots) {
          u64 Y = (base_k + dk) * 360360ULL + r;
          u64 g = std::gcd(Y, (u64)b);
          u64 Q = Y / g;
          if (!is_prime_u64(Q)) continue;
          u128 n128 = (u128)Y * Y + b;
          if (n128 % 17 != 0) continue; // enforce 17 | n
          mpz_set_ui(cand, Y);
          mpz_mul(cand, cand, cand);
          mpz_add_ui(cand, cand, b);
          sq_items.push_back({mpz_str(cand), "Y^2+" + std::to_string(b) + ",g=" + std::to_string(g) + ",Q=" + std::to_string(Q)});
          added++;
          if (added >= 200) break;
        }
      }
    }
    run_family("2_NearSquare_PrimeQ_17divn", sq_items, nthreads, log_out);
  }

  // 3A. Power-Boosted M47: n = 2^a * 3^b * 5^c * 7^d * M47 in [1e22, 1e25]
  {
    make_My(M, 47);
    std::vector<FamItem> items;
    for (int a = 0; a <= 10; ++a)
      for (int b = 0; b <= 6; ++b)
        for (int c = 0; c <= 4; ++c)
          for (int d = 0; d <= 3; ++d) {
            u64 mul = 1;
            bool ov = false;
            for (int i = 0; i < a; ++i) { if (mul > 5000) ov = true; mul *= 2; }
            for (int i = 0; i < b; ++i) { if (mul > 5000) ov = true; mul *= 3; }
            for (int i = 0; i < c; ++i) { if (mul > 5000) ov = true; mul *= 5; }
            for (int i = 0; i < d; ++i) { if (mul > 5000) ov = true; mul *= 7; }
            if (ov || mul < 4 || mul > 3000) continue;
            mpz_mul_ui(cand, M, mul);
            items.push_back({mpz_str(cand), "M47*2^" + std::to_string(a) + "*3^" + std::to_string(b) +
                                                "*5^" + std::to_string(c) + "*7^" + std::to_string(d)});
          }
    run_family("3A_PowerBoosted_M47", items, nthreads, log_out);
  }

  // 3B. Shifted Primorials: n = P_53# * t +/- M23 * s (or P_59# + M37 * s)
  // P_53# = 2*3*5*...*53 = 3.2589e20; take 2^4*3^2*5*7 * P_53# = M53 = 1.6425e23,
  // and test shifts M53 + M37 * s for s in [-1000, 1000] (still divisible by M37, near M53!)
  // AND bare P_59# * 2^4 * 3^2 * 5 * 7 + M41 * s!
  {
    mpz_t M53, M37z;
    mpz_inits(M53, M37z, nullptr);
    make_My(M53, 53);
    make_My(M37z, 37);
    std::vector<FamItem> items;
    for (int s = -600; s <= 600; ++s) {
      if (s == 0) continue;
      mpz_set(cand, M53);
      if (s > 0) mpz_addmul_ui(cand, M37z, (u64)s);
      else mpz_submul_ui(cand, M37z, (u64)(-s));
      items.push_back({mpz_str(cand), "M53+" + std::to_string(s) + "*M37"});
    }
    run_family("3B_ShiftedPrimorial_M53_pm_M37", items, nthreads, log_out);
    mpz_clears(M53, M37z, nullptr);
  }

  // 3C. Pure lcm(1..K) multiples for K = 49, 53, 59, 61
  {
    std::vector<FamItem> items;
    for (int K : {49, 53, 59, 61}) {
      mpz_set_ui(M, 1);
      for (int j = 2; j <= K; ++j) mpz_lcm_ui(M, M, j);
      for (u64 mult = 1; mult <= 60; ++mult) {
        mpz_mul_ui(cand, M, mult);
        if (mpz_sizeinbase(cand, 10) < 23) continue; // enforce >= 10^22
        items.push_back({mpz_str(cand), "lcm(1.." + std::to_string(K) + ")*" + std::to_string(mult)});
      }
    }
    run_family("3C_LCM_49_53_59_61_multiples", items, nthreads, log_out);
  }

  mpz_clears(M, cand, nullptr);
  return 0;
}
