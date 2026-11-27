#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Integer = std::uint64_t;
using Pair = std::pair<int, int>;
constexpr int coefficient = 360360;
constexpr int window = 320;
constexpr Integer divisorLimit = 10000000000ULL;
constexpr std::array<int, 14> primeShifts{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24};

Integer powerMod(Integer base, unsigned exponent, Integer modulus) {
    Integer value = 1;
    while (exponent > 0) {
        if (exponent % 2 == 1) value = value * base % modulus;
        base = base * base % modulus;
        exponent /= 2;
    }
    return value;
}

std::vector<int> primesTo(int bound) {
    std::vector<bool> composite(bound + 1);
    std::vector<int> primes;
    for (int p = 2; p <= bound; ++p) {
        if (composite[p]) continue;
        primes.push_back(p);
        if (p <= bound / p)
            for (int n = p*p; n <= bound; n += p) composite[n] = true;
    }
    return primes;
}

struct Divisor {
    Integer value = 1;
    int count = 1;

    void include(int p, int exponent) {
        int used = 0;
        while (used < exponent && value <= divisorLimit / p) {
            value *= p;
            ++used;
        }
        count *= 1 + used;
    }
};

struct PrimePower {
    int prime;
    int exponent;
    Integer modulus;
    std::vector<unsigned> twos;
    std::vector<unsigned> threes;
};

std::vector<unsigned> powers(int base, Integer first, Integer modulus, int length) {
    std::vector<unsigned> values(length);
    for (auto &value : values) {
        value = static_cast<unsigned>(first);
        first = base * first % modulus;
    }
    return values;
}

std::vector<PrimePower> periodicPowers(int period, const std::vector<int> &primes) {
    std::vector<PrimePower> result;
    for (int p : primes) {
        if (p < 5) continue;
        if (p > 20000) break;
        Integer mod = 1;
        int e = 0;
        while (mod * p <= 2000000 && powerMod(2, period, mod*p) == 1 &&
               powerMod(3, period, mod*p) == 1) {
            mod *= p;
            ++e;
        }
        if (coefficient % p == 0) {
            mod *= p;
            ++e;
        }
        if (mod == 1) continue;
        result.push_back({p, e, mod, powers(2, coefficient % mod, mod, period),
                          powers(3, 1, mod, period)});
    }
    return result;
}

std::array<Divisor, window + 1> smallParts() {
    std::array<Divisor, window + 1> result;
    for (int k = 1; k <= window; ++k) {
        int remaining = k;
        for (int p : {2, 3}) {
            int e = 0;
            while (remaining % p == 0) {
                remaining /= p;
                ++e;
            }
            result[k].include(p, e);
        }
    }
    return result;
}

bool pairedFailure(int a, int b, const std::vector<PrimePower> &local) {
    static const auto initial = smallParts();
    auto divisors = initial;
    for (const auto &data : local) {
        Integer residue = static_cast<Integer>(data.twos[a]) * data.threes[b] % data.modulus;
        int first = static_cast<int>(residue % data.prime);
        for (int k = first ? first : data.prime; k <= window; k += data.prime) {
            Integer difference = (residue + data.modulus - k % data.modulus) % data.modulus;
            int e = 0;
            while (e < data.exponent && difference % data.prime == 0) {
                ++e;
                difference /= data.prime;
            }
            divisors[k].include(data.prime, e);
            if (2 * divisors[k].count > k+2) return true;
        }
    }
    return false;
}

void individualSieve(std::vector<Pair> &pairs, int bound, const std::vector<int> &primes) {
    std::vector<unsigned> twos(bound + 1), threes(bound + 1);
    std::vector<int> stamp2(bound + 1), stamp3(bound + 1);
    for (int p : primes) {
        if (p < 17) continue;
        if (pairs.empty()) break;
        bool dense = pairs.size() > static_cast<std::size_t>(bound / 8);
        if (dense) {
            twos[0] = coefficient % p;
            threes[0] = 1;
            for (int i = 1; i <= bound; ++i) {
                twos[i] = 2 * twos[i-1] % p;
                threes[i] = 3 * threes[i-1] % p;
            }
        }
        std::vector<bool> forbidden(p);
        for (int k : primeShifts)
            if (k != 16) forbidden[k % p] = true;
        auto stop = std::remove_if(pairs.begin(), pairs.end(), [&](Pair pair) {
            auto [a,b] = pair;
            if (!dense && stamp2[a] != p) {
                twos[a] = static_cast<unsigned>(coefficient * powerMod(2, a, p) % p);
                stamp2[a] = p;
            }
            if (!dense && stamp3[b] != p) {
                threes[b] = static_cast<unsigned>(powerMod(3, b, p));
                stamp3[b] = p;
            }
            unsigned r = static_cast<Integer>(twos[a]) * threes[b] % p;
            return forbidden[r] || (a > 0 && r == 16U);
        });
        pairs.erase(stop, pairs.end());
    }
}

Pair findFailure(int a, int b, const std::vector<int> &primes) {
    std::array<Divisor, window+1> divisors;
    for (int p : primes) {
        Integer mod = p;
        int maxExponent = 1;
        while (mod * p <= 2000000) {
            mod *= p;
            ++maxExponent;
        }
        Integer residue = coefficient * powerMod(2, a, mod) % mod * powerMod(3, b, mod) % mod;
        int first = static_cast<int>(residue % p);
        for (int k = first ? first : p; k <= window; k += p) {
            Integer difference = (residue + mod - k % mod) % mod;
            int e = 0;
            while (e < maxExponent && difference % p == 0) {
                ++e;
                difference /= p;
            }
            divisors[k].include(p, e);
            if (2 * divisors[k].count > k+2) {
                std::cout << "a=" << a << " b=" << b << " k=" << k << " divisor="
                          << divisors[k].value << " tau=" << divisors[k].count << '\n';
                return {k, divisors[k].count};
            }
        }
    }
    return {0, 0};
}

int main(int argc, char **argv) {
    int bound = argc > 1 ? std::stoi(argv[1]) : 1000000;
    if (bound < 10 || bound > 1000000) throw std::invalid_argument("exponent bound must be in [10,1000000]");
    const auto primes = primesTo(200000);
    int oldPeriod = 1;
    std::vector<Pair> classes{{0,0}};
    for (int period : {360, 720, 5040, 55440}) {
        auto local = periodicPowers(period, primes);
        std::vector<Pair> next;
        for (auto [i,j] : classes)
            for (int a = i; a < period; a += oldPeriod)
                for (int b = j; b < period; b += oldPeriod)
                    if (!pairedFailure(a, b, local)) next.emplace_back(a,b);
        classes.swap(next);
        oldPeriod = period;
        std::cout << "period " << period << " remaining classes " << classes.size() << std::endl;
    }
    std::vector<Pair> pairs;
    for (auto [i,j] : classes)
        for (int a = i; a <= bound; a += oldPeriod)
            for (int b = j; b <= bound; b += oldPeriod)
                if (a >= 9 && b >= 6) pairs.emplace_back(a,b);
    std::cout << "interior pairs for individual tests " << pairs.size() << std::endl;
    for (int a = 0; a < 9; ++a)
        for (int b = 0; b <= bound; ++b) pairs.emplace_back(a,b);
    for (int a = 9; a <= bound; ++a)
        for (int b = 0; b < 6; ++b) pairs.emplace_back(a,b);
    individualSieve(pairs, bound, primes);
    std::cout << "remaining after single-prime tests " << pairs.size() << std::endl;
    int open = 0;
    for (auto [a,b] : pairs) {
        if (findFailure(a, b, primes).first == 0) {
            std::cout << "UNRESOLVED " << a << ' ' << b << '\n';
            ++open;
        }
    }
    std::cout << "unresolved with n > 10^22: " << open << '\n';
    return open != 0;
}
