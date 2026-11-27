#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using u64 = uint64_t;
using i64 = int64_t;

int main() {
    const int X = 50'000'000;
    std::vector<uint16_t> tau(X + 1, 0);
    for (int d = 1; d <= X; ++d) {
        for (int m = d; m <= X; m += d) tau[m]++;
    }

    // Difference array for exact shadow count N(n) = #{m < n : m + tau(m) - 3 >= n}
    std::vector<int32_t> diff(X + 2, 0);
    for (int m = 1; m < X; ++m) {
        int r = m + (int)tau[m] - 3;
        if (r >= m + 1) {
            diff[m + 1]++;
            if (r + 1 <= X) diff[r + 1]--;
        }
    }

    std::vector<int32_t> N(X + 1, 0);
    int32_t cur = 0;
    for (int n = 1; n <= X; ++n) {
        cur += diff[n];
        N[n] = cur;
    }

    // Exact recurrence E(n+1) = max(E(n) - 1, tau(n) - 1), E(2) = tau(1) - 1 = 0
    std::vector<int32_t> E(X + 1, 0);
    int32_t e = -1'000'000;
    for (int n = 2; n <= X; ++n) {
        e = std::max(e - 1, (int32_t)tau[n - 1] - 1);
        E[n] = e;
    }

    // Dyadic minima of E(n) and N(n)
    std::cout << "=== Dyadic Minima of E(n) and N(n) on [2^j, 2^(j+1)] ===\n";
    std::cout << "j\trange_hi\tminE\tn_minE\tN(nE)\tgcd(nE,360360)\tfirst_fail\tminN\tn_minN\tE(nN)\tgcd(nN,360360)\n";
    for (int j = 5; (1 << (j + 1)) <= X; ++j) {
        int lo = (1 << j), hi = (1 << (j + 1));
        int minE = 1e9, nE = -1;
        int minN = 1e9, nN = -1;
        for (int n = lo; n <= hi; ++n) {
            if (E[n] < minE || (E[n] == minE && N[n] < N[nE])) { minE = E[n]; nE = n; }
            if (N[n] < minN || (N[n] == minN && E[n] < E[nN])) { minN = N[n]; nN = n; }
        }
        int ff = -1;
        for (int k = 1; k < nE; ++k) {
            if (tau[nE - k] > k + 2) { ff = k; break; }
        }
        std::cout << j << "\t" << hi << "\t"
                  << minE << "\t" << nE << "\t" << N[nE] << "\t" << std::gcd(nE, 360360) << "\t" << ff << "\t"
                  << minN << "\t" << nN << "\t" << E[nN] << "\t" << std::gcd(nN, 360360) << "\n";
    }

    // Check divisibility concentration among the top 500 lowest E(n) and lowest N(n) in [X/2, X]
    int lo = X / 2, hi = X;
    std::vector<int> idxE, idxN;
    int threshE = 18, threshN = 5;
    for (int n = lo; n <= hi; ++n) {
        if (E[n] <= threshE) idxE.push_back(n);
        if (N[n] <= threshN) idxN.push_back(n);
    }
    auto report = [&](const char* label, const std::vector<int>& v) {
        std::cout << "\n=== Divisibility enrichment for " << label << " (count=" << v.size() << " in [" << lo << "," << hi << "]) ===\n";
        for (int d : {2, 3, 4, 6, 8, 12, 24, 60, 120, 360, 2520, 360360}) {
            int hits = 0;
            for (int n : v) if (n % d == 0) hits++;
            double emp = (double)hits / std::max<size_t>(1, v.size());
            double unif = 1.0 / d;
            std::cout << "  d=" << d << ": hits=" << hits << " (" << (emp * 100.0) << "% vs unif " << (unif * 100.0)
                      << "%, enrichment=" << (emp / unif) << "x)\n";
        }
    };
    report("E(n) <= 18", idxE);
    report("N(n) <= 5", idxN);

    // Also check average N(n) and E(n) on lcm(1..k) progressions in [X/2, X]
    std::cout << "\n=== Progression averages in [" << lo << ", " << hi << "] ===\n";
    u64 lcm_val = 1;
    double meanN_all = 0, meanE_all = 0;
    for (int n = lo; n <= hi; ++n) { meanN_all += N[n]; meanE_all += E[n]; }
    meanN_all /= (hi - lo + 1);
    meanE_all /= (hi - lo + 1);
    std::cout << "ALL: meanN=" << meanN_all << " meanE=" << meanE_all << "\n";
    for (int k = 2; k <= 19; ++k) {
        u64 nl = std::lcm(lcm_val, (u64)k);
        if (nl == lcm_val) continue;
        lcm_val = nl;
        if (lcm_val > (u64)hi) break;
        double sN = 0, sE = 0;
        int cnt = 0, mN = 1e9, mE = 1e9;
        for (u64 n = ((lo + lcm_val - 1) / lcm_val) * lcm_val; n <= (u64)hi; n += lcm_val) {
            sN += N[n]; sE += E[n];
            if (N[n] < mN) mN = N[n];
            if (E[n] < mE) mE = E[n];
            cnt++;
        }
        std::cout << "lcm(1.." << k << ")=" << lcm_val << " (cnt=" << cnt << "): meanN=" << (sN/cnt)
                  << " (ratio=" << (sN/cnt)/meanN_all << "), meanE=" << (sE/cnt)
                  << " (ratio=" << (sE/cnt)/meanE_all << "), minN=" << mN << ", minE=" << mE << "\n";
    }
    return 0;
}
