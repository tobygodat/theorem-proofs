// Fast 12-threaded exact unscreened sampler at 10^22, 10^23, 10^25, 10^28 across moduli M_y
// to produce exact empirical (mean N, mean N_bulk, Var_act, Var_ind, Var_ratio, mean K14)
// for Task A scale_calibration.py.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <gmp.h>
#include <iomanip>
#include <iostream>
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
  if (mpz_probab_prime_p(m_in, 12) > 0) return 2;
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
    if (mpz_probab_prime_p(*cur, 12) > 0) {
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

int main() {
  init_primes(65536);
  const int K_full = 2500;
  const int B_full = 65521;
  const double logB = std::log((double)B_full);
  std::vector<u8> is_k14(K_full + 1, 0);
  for (int k : {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24}) is_k14[k] = 1;

  struct Config {
    std::string label;
    int exp10;
    int y;
    int samples;
  };
  std::vector<Config> cfgs = {
      {"1e22_M13", 22, 13, 240},
      {"1e22_M23", 22, 23, 240},
      {"1e22_M31", 22, 31, 240},
      {"1e22_M37", 22, 37, 240},
      {"1e22_M43", 22, 43, 240},
      {"1e23_M37", 23, 37, 240},
      {"1e23_M43", 23, 43, 240},
      {"1e25_M37", 25, 37, 240},
      {"1e25_M47", 25, 47, 240},
      {"1e28_M37", 28, 37, 240},
      {"1e28_M47", 28, 47, 240},
      {"1e28_M53", 28, 53, 240},
  };

  std::cout << "# label exp10 y logM L meanN stdN meanBulk VarBulk_act VarBulk_ind VarRatio meanK14\n";
  for (const auto& cfg : cfgs) {
    mpz_t M, X0, t0;
    mpz_inits(M, X0, t0, nullptr);
    // M_y = 2^5 * 3^3 * 5^2 * 7^2 * prod_{11<=p<=y} p
    mpz_set_ui(M, 32ULL * 27 * 25 * 49);
    for (int p : all_primes) {
      if (p < 11) continue;
      if (p > cfg.y) break;
      mpz_mul_ui(M, M, p);
    }
    mpz_ui_pow_ui(X0, 10, cfg.exp10);
    mpz_cdiv_q(t0, X0, M);

    const int S = cfg.samples;
    std::vector<int> N_tot(S), N_bulk(S), K14_pass(S);
    std::vector<std::vector<u8>> fail_mat(S, std::vector<u8>(K_full + 1, 0));

    // Spread samples across [10^exp10, 2*10^exp10] using a deterministic stride
    mpz_t range_t;
    mpz_init(range_t);
    mpz_fdiv_q(range_t, X0, M);
    mpz_t step;
    mpz_init(step);
    mpz_fdiv_q_ui(step, range_t, S + 1);
    if (mpz_cmp_ui(step, 1) < 0) mpz_set_ui(step, 1);

    const int nthreads = 12;
    std::vector<std::thread> ths;
    for (int tid = 0; tid < nthreads; ++tid) {
      ths.emplace_back([&, tid]() {
        mpz_t n, t;
        mpz_inits(n, t, nullptr);
        mpz_t* rem = new mpz_t[K_full + 1];
        for (int k = 0; k <= K_full; ++k) mpz_init(rem[k]);
        std::vector<int> tau_sm(K_full + 1);

        for (int s = tid; s < S; s += nthreads) {
          mpz_set(t, t0);
          mpz_addmul_ui(t, step, (unsigned long)(s + 1));
          mpz_mul(n, M, t);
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
          int nt = 0, nb = 0, kp = 0;
          for (int k = 1; k <= K_full; ++k) {
            bool k14 = is_k14[k];
            bool fail = false;
            if (mpz_cmp_ui(rem[k], 1) == 0) {
              fail = (tau_sm[k] > k + 2);
            } else {
              double log_r = mpz_sizeinbase(rem[k], 2) * 0.69314718056;
              int max_w = std::max(1, (int)std::floor(log_r / logB));
              int up_tau = tau_sm[k] * (1 << std::min(max_w, 20));
              if (up_tau <= k + 2 && !k14) {
                fail = false;
              } else if (tau_sm[k] * 2 > k + 2) {
                fail = true;
              } else {
                bool is_p = mpz_fits_ulong_p(rem[k]) ? is_prime_u64(mpz_get_ui(rem[k]))
                                                     : (mpz_probab_prime_p(rem[k], 10) > 0);
                if (is_p) {
                  fail = false;
                } else if (tau_sm[k] * 4 > k + 2 && !mpz_perfect_square_p(rem[k])) {
                  fail = true;
                } else {
                  int tc = tau_cofactor_mpz(rem[k]);
                  fail = (tau_sm[k] * tc > k + 2);
                }
              }
            }
            if (fail) {
              ++nt;
              if (!k14) ++nb;
              fail_mat[s][k] = 1;
            } else if (k14) {
              ++kp;
            }
          }
          N_tot[s] = nt;
          N_bulk[s] = nb;
          K14_pass[s] = kp;
        }
        for (int k = 0; k <= K_full; ++k) mpz_clear(rem[k]);
        delete[] rem;
        mpz_clears(n, t, nullptr);
      });
    }
    for (auto& th : ths) th.join();

    double meanN = 0, meanB = 0, meanK = 0;
    for (int s = 0; s < S; ++s) {
      meanN += N_tot[s];
      meanB += N_bulk[s];
      meanK += K14_pass[s];
    }
    meanN /= S;
    meanB /= S;
    meanK /= S;
    double varN = 0, varB = 0;
    for (int s = 0; s < S; ++s) {
      varN += (N_tot[s] - meanN) * (N_tot[s] - meanN);
      varB += (N_bulk[s] - meanB) * (N_bulk[s] - meanB);
    }
    varN /= S;
    varB /= S;
    double varB_ind = 0;
    for (int k = 1; k <= K_full; ++k) {
      if (is_k14[k]) continue;
      double p = 0;
      for (int s = 0; s < S; ++s) p += fail_mat[s][k];
      p /= S;
      varB_ind += p * (1.0 - p);
    }
    double logM = std::log(mpz_get_d(M));
    double L = cfg.exp10 * std::log(10.0) + std::log(1.5);
    std::cout << std::left << std::setw(10) << cfg.label << " " << cfg.exp10 << " " << std::setw(2)
              << cfg.y << " " << std::fixed << std::setprecision(3) << std::setw(6) << logM << " "
              << std::setw(6) << L << " " << std::setw(6) << meanN << " " << std::setw(5)
              << std::sqrt(varN) << " " << std::setw(6) << meanB << " " << std::setw(6) << varB
              << " " << std::setw(6) << varB_ind << " " << std::setw(5) << (varB / varB_ind) << " "
              << std::setw(5) << meanK << "\n"
              << std::flush;
    mpz_clears(M, X0, t0, range_t, step, nullptr);
  }
  return 0;
}
