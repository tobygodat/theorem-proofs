#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using i64 = std::int64_t;

struct Hit { unsigned d; int k; };

Hit first_hit(std::uint64_t n, unsigned known = 0) {
    for (unsigned limit = std::max(8u, known + 16); ; limit *= 2) {
        unsigned end = 2 * limit - 3;
        std::vector<unsigned> counts(end + 1, 0);
        for (unsigned d = 1; d <= limit; ++d) {
            unsigned k = n % d;
            for (k = k ? k : d; k <= end; k += d)
                if (++counts[k] > k / 2 + 1)
                    return {d, static_cast<int>(k)};
        }
    }
}

void dense(i64 low, i64 limit, unsigned record) {
    for (i64 base = low; base <= limit;) {
        i64 span = std::min<i64>({limit - base + 1, 1 << 19, std::max<i64>(512, base / 4)});
        i64 left = base - std::max(0, 2 * static_cast<int>(record) - 3);
        std::vector<unsigned> h(base + span - left, 0);
        for (unsigned d = 1; d <= record; ++d) {
            i64 off = ((-left % d) + d) % d;
            for (i64 i = off; i < static_cast<i64>(h.size()); i += d)
                ++h[i];
        }
        i64 reach = left;
        for (i64 n = left; n < base + span; ++n) {
            if (n >= base && reach <= n) {
                Hit hit = first_hit(n, record);
                if (hit.d > record) {
                    record = hit.d;
                    std::cout << n << ' ' << hit.d << ' ' << hit.k << '\n';
                }
            }
            reach = std::max(reach, n + 2 * static_cast<i64>(h[n - left]) - 2);
        }
        base += span;
    }
    std::cout << "dense through " << limit << " max first D " << record << '\n';
}

int main(int argc, char **argv) {
    assert(argc == 4);
    dense(std::strtoll(argv[1], nullptr, 10), std::strtoll(argv[2], nullptr, 10),
          static_cast<unsigned>(std::strtoul(argv[3], nullptr, 10)));
}
