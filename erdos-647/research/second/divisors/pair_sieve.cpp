#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using Integer = std::int64_t;

Integer inverse(Integer a, Integer m) {
    Integer r = m, nr = a, x = 0, nx = 1;
    while (nr) {
        Integer q = r / nr, rr = r - q * nr, xx = x - q * nx;
        r = nr; nr = rr; x = nx; nx = xx;
    }
    if (r != 1) std::abort();
    return (x % m + m) % m;
}

int main(int argc, char **argv) {
    Integer limit = argc > 1 ? std::strtoll(argv[1], nullptr, 10) : 1000000000000LL;
    Integer step = argc > 2 ? std::strtoll(argv[2], nullptr, 10) : 360360;
    Integer count = limit / step;
    Integer max_d = static_cast<Integer>(std::sqrt(static_cast<long double>(limit)));
    while ((max_d + 1) * (max_d + 1) <= limit) ++max_d;
    while (max_d * max_d > limit) --max_d;
    std::vector<int> tau(max_d + 1, 0);
    for (Integer i = 1; i <= max_d; ++i)
        for (Integer d = i; d <= max_d; d += i)
            ++tau[d];
    std::vector<unsigned char> covered(count + 1, 0);
    Integer remaining = count;
    for (Integer d = 2; d <= max_d && remaining; ++d) {
        Integer g = std::gcd(d, step), mod = d / g, max_k = 2 * tau[d] - 3;
        if (g > max_k) continue;
        Integer inv = mod == 1 ? 0 : inverse(step / g % mod, mod);
        Integer before = remaining;
        for (Integer k = g; k <= max_k; k += g) {
            Integer t0 = (d * d + k) / step + 1;
            Integer root = (k / g * inv) % mod;
            Integer t = t0 + (root - t0 % mod + mod) % mod;
            for (; t <= count; t += mod) {
                if (!covered[t]) {
                    covered[t] = 1;
                    --remaining;
                }
            }
        }
        if (remaining < 5 && before > remaining)
            std::cout << "d " << d << " left " << remaining << '\n';
    }
    std::cout << "endpoint limit " << limit << " step " << step << " remaining " << remaining << '\n';
    int shown = 0;
    for (Integer t = 1; t <= count && shown < 100; ++t)
        if (!covered[t]) { std::cout << t * step << '\n'; ++shown; }
}
