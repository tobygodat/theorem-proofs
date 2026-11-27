#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Big = unsigned __int128;
using Index = std::uint64_t;

constexpr Index limit = 1000000000000;
constexpr unsigned period = 17160;
constexpr std::array<unsigned, 13> shifts = {1,2,3,4,5,6,8,9,10,12,18,20,24};

static Big value(Index q) {
    return 21 * (Big(q) * q * q + 1);
}

static unsigned divisors(unsigned n) {
    unsigned count = 0;
    for (unsigned i = 1; i <= n; ++i)
        count += n % i == 0;
    return count;
}

static unsigned failing_shift(Big n, const std::vector<unsigned>& primes) {
    for (unsigned k = 1; k <= 192 && k < n; ++k) {
        Big rest = n - k;
        unsigned count = 1;
        for (unsigned p : primes) {
            unsigned e = 0;
            while (rest % p == 0) {
                rest /= p;
                ++e;
            }
            count *= e+1;
            if (count * (rest == 1 ? 1u : 2u) > k+2) return k;
        }
    }
    return 0;
}

int main() {
    std::vector<unsigned> primes;
    for (unsigned p = 2; p <= 4093; ++p) {
        bool prime = true;
        for (unsigned q : primes) {
            if (q*q > p) break;
            if (p%q == 0) { prime = false; break; }
        }
        if (prime) primes.push_back(p);
    }
    std::vector<unsigned> roots;
    for (unsigned q = 0; q < period; ++q)
        if (value(q)%360360 == 0) roots.push_back(q);
    for (unsigned q = 1; value(q) <= 100000; ++q)
        if (!failing_shift(value(q), primes)) return 1;

    struct Filter { unsigned prime; std::vector<bool> bad; };
    std::vector<Filter> filters;
    for (unsigned p : primes) {
        if (p <= 13 || p > 997) continue;
        Filter f{p, std::vector<bool>(p)};
        for (unsigned k : shifts) {
            unsigned g = std::gcd(360360u,k);
            if (4*divisors(g) <= k+2 || Big(p*g)*(p*g) >= value(roots.front())-k) return 2;
            for (unsigned r = 0; r < p; ++r)
                if (value(r)%p == k%p) f.bad[r] = true;
        }
        filters.push_back(f);
    }

    // Enumerate a three-prime wheel, then check every remaining prime per parameter.
    constexpr Index wheel = 17*19*23;
    Index survived = 0;
    for (unsigned root : roots) {
        for (unsigned a = 0; a < wheel; ++a) {
            Index start = root + period*Index(a);
            if (filters[0].bad[start%17] || filters[1].bad[start%19] ||
                filters[2].bad[start%23]) continue;
            for (Index q = start; q <= limit; q += period*wheel) {
                bool rejected = false;
                for (std::size_t j = 3; j < filters.size(); ++j) {
                    if (filters[j].bad[q%filters[j].prime]) { rejected = true; break; }
                }
                if (rejected) continue;
                ++survived;
                if (!failing_shift(value(q), primes)) {
                    std::cerr << "unresolved parameter " << q << '\n';
                    return 3;
                }
            }
        }
    }
    std::cout << "q <= " << limit << ", " << roots.size() << " base roots, "
              << survived << " individual checks, zero unresolved\n";
}
