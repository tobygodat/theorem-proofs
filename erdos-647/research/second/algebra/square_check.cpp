#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Index = std::uint64_t;
using Big = unsigned __int128;
constexpr Index limit = 100000000000000;
constexpr Index wheel = 17 * 19 * 23 * 29;

unsigned divisor_count(unsigned n) {
    unsigned count = 0;
    for (unsigned i = 1; i <= n / i; ++i)
        if (n % i == 0) count += 1 + (i != n / i);
    return count;
}

std::vector<unsigned> make_primes() {
    std::vector<unsigned> result;
    for (unsigned i = 2; i <= 4093; ++i) {
        if (std::none_of(result.begin(), result.end(), [i](unsigned p) {
            return i % p == 0;
        })) result.push_back(i);
    }
    return result;
}

unsigned failure(Big n, const std::vector<unsigned>& primes) {
    for (unsigned k = 1; k <= 192 && k < n; ++k) {
        Big m = n-k;
        unsigned tau = 1;
        for (unsigned p : primes) {
            unsigned exponent = 0;
            while (m % p == 0) {
                m /= p;
                ++exponent;
            }
            tau *= exponent + 1;
            if (tau*(m == 1 ? 1 : 2) > k+2) return k;
            if (Big(p)*p > m) break;
        }
    }
    return 0;
}

struct Filter {
    unsigned prime;
    std::vector<unsigned char> accepted;
};

int scan(unsigned c, const std::vector<unsigned>& primes) {
    Index scale = 1;
    unsigned modulus = 360360 / std::gcd(360360u,c);
    for (unsigned p : primes) {
        if (modulus == 1) break;
        unsigned e = 0;
        while (modulus%p == 0) { modulus /= p; ++e; }
        for (unsigned i = 0; i < e; i += 2) scale *= p;
    }
    const Index base = c*scale*scale;
    if (modulus != 1 || base%360360 != 0) return 1;
    for (Index u = 1; c*u*u <= 100000; ++u)
        if (c*u*u > 24 && !failure(c*u*u,primes)) return 1;
    if (!failure(base,primes)) return 1;
    std::vector<unsigned> shifts;
    for (unsigned k = 1; k < 4*divisor_count(base); ++k)
        if (4*divisor_count(std::gcd<Index>(base,k)) > k+2) shifts.push_back(k);
    std::vector<Filter> filters;
    for (unsigned p : primes) {
        if (p <= 13 || p > 997) continue;
        Filter f{p, std::vector<unsigned char>(p,1)};
        for (unsigned k : shifts) {
            Index g = std::gcd<Index>(base,k);
            if ((p*g)*(p*g) >= 4*base-k) return 2;
        }
        for (unsigned r = 0; r < p; ++r) {
            unsigned u = scale*r%p;
            if (u == 1 || u == p-1) f.accepted[r] = 0;
            for (unsigned k : shifts)
                if ((c*u*u)%p == k%p) f.accepted[r] = 0;
        }
        filters.push_back(f);
    }
    Index survivors = 0;
    unsigned largest = 0;
    for (Index r = 0; r < wheel; ++r) {
        if (!filters[0].accepted[r%17] || !filters[1].accepted[r%19] ||
            !filters[2].accepted[r%23] || !filters[3].accepted[r%29]) continue;
        for (Index t = r ? r : wheel; t <= limit/scale; t += wheel) {
            if (t == 1) continue;
            auto bad = std::find_if(filters.begin()+4, filters.end(), [t](const Filter& f) {
                return !f.accepted[t%f.prime];
            });
            if (bad != filters.end()) continue;
            ++survivors;
            Big u = scale*t;
            unsigned k = failure(c*u*u,primes);
            if (!k) {
                std::cerr << "unresolved t=" << t << '\n';
                return 3;
            }
            largest = std::max(largest,k);
        }
    }
    std::cout << "c=" << c << ", u <= " << limit << ", scale " << scale
              << ", structural parameters " << limit/scale
              << ", survivors " << survivors << ", largest shift " << largest
              << ", zero unresolved" << std::endl;
    return 0;
}

int main() {
    const auto primes = make_primes();
    for (unsigned c : std::array<unsigned,6>{7,14,15,21,30,42}) {
        int status = scan(c,primes);
        if (status) return status;
    }
}
