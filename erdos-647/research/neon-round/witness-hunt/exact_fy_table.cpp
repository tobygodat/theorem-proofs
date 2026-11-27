// Exact finite-y segmented sieve computing exact f_y(T) = #{k in [1, K_eval] \ K14 : T * tau_y(k) > k + 2}
// and exact shift-level threshold counts c_y(ell) = #{k in [1, K_eval] \ K14 : floor(log2((k+2)/tau_y(k))) + 1 == ell}
// for y = 13..5003. Outputs JSON for scale_calibration.py.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;

int main() {
  const int PMAX = 6000;
  std::vector<bool> is_p(PMAX + 1, true);
  is_p[0] = is_p[1] = false;
  for (int i = 2; i * i <= PMAX; ++i)
    if (is_p[i])
      for (int j = i * i; j <= PMAX; j += i) is_p[j] = false;
  std::vector<int> primes;
  for (int i = 2; i <= PMAX; ++i)
    if (is_p[i]) primes.push_back(i);

  const std::vector<int> k14 = {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24};
  std::vector<bool> in_k14(25, false);
  for (int k : k14) in_k14[k] = true;

  // Test y grid from 13 to 5003.
  // For each y, K_eval is large enough to capture virtually all k with tau_y(k)*2^ell > k+2 for relevant ell.
  struct YCfg {
    int y;
    u64 K_eval;
  };
  std::vector<YCfg> cfgs = {
      {13, 2000000},   {17, 2000000},   {23, 3000000},   {29, 3000000},
      {31, 3000000},   {37, 4000000},   {41, 4000000},   {43, 4000000},
      {47, 5000000},   {53, 5000000},   {67, 6000000},   {101, 8000000},
      {151, 10000000}, {251, 15000000}, {503, 25000000}, {1009, 40000000},
      {2003, 60000000},{5003, 100000000},
  };

  constexpr u64 SEG = 1 << 18;
  std::vector<u32> tau(SEG);
  const int LMAX = 32;

  std::cout << "{\n";
  for (size_t ci = 0; ci < cfgs.size(); ++ci) {
    int y = cfgs[ci].y;
    u64 K_eval = cfgs[ci].K_eval;
    std::vector<int> py;
    for (int p : primes) {
      if (p > y) break;
      py.push_back(p);
    }
    // count_ell[ell] = number of bulk k in [1, K_eval] \ K14 that fail iff tau(u_k) >= 2^ell
    // i.e., ceil_log2_fail = floor(log2((k+2)/tau_y(k))) + 1 == ell.
    // Wait: tau_y(k) * T > k + 2 iff T > floor((k+2)/tau_y(k)).
    // For T = 2^ell (exact power of 2): 2^ell > floor((k+2)/tau_y(k)) iff ell >= bit_length(floor((k+2)/tau_y(k))).
    std::vector<u64> count_ell(LMAX, 0);
    // Also record exact f_y(T) at T_star = round(y^(2*log(2))) (the Dickman saddle point!)
    double beta0 = 2.0 * std::log(2.0);
    u64 T_star = std::max<u64>(2, (u64)std::llround(std::pow((double)y, beta0)));
    u64 fy_Tstar = 0;
    // Also record sum of k<=2500 counts separately for matching empirical_cal (which used K_full=2500!)
    std::vector<u64> count_ell_2500(LMAX, 0);

    for (u64 lo = 1; lo <= K_eval; lo += SEG) {
      u64 hi = std::min(K_eval, lo + SEG - 1);
      u64 len = hi - lo + 1;
      std::fill(tau.begin(), tau.begin() + len, 1u);
      for (int p : py) {
        u64 start = ((lo + p - 1) / p) * p;
        u64 p2 = (u64)p * p;
        for (u64 k = start; k <= hi; k += p) {
          u32 e = 2;
          if (k % p2 == 0) {
            u64 m = k / p2;
            e = 3;
            while (m % p == 0) {
              m /= p;
              ++e;
            }
          }
          tau[k - lo] *= e;
        }
      }
      for (u64 i = 0; i < len; ++i) {
        u64 k = lo + i;
        if (k <= 24 && in_k14[k]) continue;
        u64 tk = tau[i];
        if (tk * T_star > k + 2) fy_Tstar++;
        u64 ratio = (k + 2) / tk;
        int ell = (ratio == 0) ? 0 : (64 - __builtin_clzll(ratio));
        if (ell < LMAX) {
          count_ell[ell]++;
          if (k <= 2500) count_ell_2500[ell]++;
        }
      }
    }

    double c0_emp = (double)fy_Tstar / ((double)T_star * std::log((double)y));
    std::cout << "  \"" << y << "\": {\"y\": " << y << ", \"K_eval\": " << K_eval
              << ", \"T_star\": " << T_star << ", \"fy_Tstar\": " << fy_Tstar
              << ", \"c0_emp\": " << std::fixed << std::setprecision(6) << c0_emp
              << ", \"count_ell\": [";
    for (int l = 0; l < LMAX; ++l) std::cout << (l ? "," : "") << count_ell[l];
    std::cout << "], \"count_ell_2500\": [";
    for (int l = 0; l < LMAX; ++l) std::cout << (l ? "," : "") << count_ell_2500[l];
    std::cout << "]}" << (ci + 1 < cfgs.size() ? "," : "") << "\n";
  }
  std::cout << "}\n";
  return 0;
}
