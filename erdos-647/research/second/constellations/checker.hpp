#pragma once
// Test the complete fourteen-shift condition on reverse-generated integers.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

using std::uint64_t;
using Mask = unsigned;
constexpr std::array<int, 13> original{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24};
constexpr std::array<int, 3> extras{16, 56, 120};
constexpr std::array<int, 6> base_primes{2, 3, 5, 7, 11, 13};
constexpr std::array<int, 4> oddcols{1, 3, 5, 9};
int bits(Mask x) { return __builtin_popcount(x); }

struct Filter {
    int p;
    std::array<std::vector<Mask>, 3> bad;
};

struct Checker {
    int tolerance;
    uint64_t input = 0, above = 0, invalid_two = 0, sieved = 0;
    std::array<uint64_t, 15> anchors{}, finishes{};
    std::vector<Filter> filters;
    mpz_class q, exponent, power, two = 2;
    mpz_class threshold{"10000000000000000000000"};

    explicit Checker(int t) : tolerance(t) {
        if (t < 0 || t > 14)
            throw std::invalid_argument("tolerance out of range");
        for (int p = 17; p <= 251; ++p) {
            bool prime = true;
            for (int d = 2; d * d <= p; ++d)
                if (p % d == 0)
                    prime = false;
            if (!prime)
                continue;
            Filter f;
            f.p = p;
            for (int b = 0; b < 3; ++b) {
                f.bad[b].resize(p);
                for (int i = 0; i < 13; ++i)
                    f.bad[b][original[i] % p] |= 1u << i;
                f.bad[b][extras[b] % p] |= 1u << 13;
            }
            filters.push_back(std::move(f));
        }
    }

    int check(const mpz_class &n, Mask anchor, bool emit = true) {
        ++input;
        above += n > threshold;
        ++anchors[bits(anchor)];
        if (n <= 100000000 || !mpz_divisible_ui_p(n.get_mpz_t(), 360360))
            throw std::invalid_argument("generator passed invalid domain");
        unsigned r = mpz_fdiv_ui(n.get_mpz_t(), 128);
        int branch = 0;
        if (r % 16) {
            if (r == 56)
                branch = 1;
            else if (r == 120)
                branch = 2;
            else {
                ++invalid_two;
                return -1;
            }
        }
        Mask bad = 0;
        for (const auto &f : filters) {
            bad |= f.bad[branch][mpz_fdiv_ui(n.get_mpz_t(), f.p)];
            if (bits(bad) > tolerance)
                return -1;
        }
        ++sieved;
        for (int i = 0; i < 14; ++i) {
            if (bad >> i & 1)
                continue;
            int k = i < 13 ? original[i] : extras[branch];
            mpz_divexact_ui(q.get_mpz_t(), n.get_mpz_t(), k);
            q -= 1;
            int st = 1, rem = k;
            for (int p : base_primes) {
                if (rem % p)
                    continue;
                int e = 0;
                do {
                    rem /= p;
                    ++e;
                } while (rem % p == 0);
                while (mpz_divisible_ui_p(q.get_mpz_t(), p)) {
                    mpz_divexact_ui(q.get_mpz_t(), q.get_mpz_t(), p);
                    ++e;
                }
                st *= e + 1;
            }
            if (rem != 1)
                throw std::logic_error("unsupported shift");
            bool fails = 2 * st > k + 2 || q < 2;
            if (!fails) {
                exponent = q - 1;
                mpz_powm(power.get_mpz_t(), two.get_mpz_t(), exponent.get_mpz_t(), q.get_mpz_t());
                fails = power != 1;
            }
            if (fails)
                bad |= 1u << i;
            if (bits(bad) > tolerance)
                return -1;
        }
        int passed = 14 - bits(bad);
        ++finishes[passed];
        if (emit)
            std::cout << n << ' ' << extras[branch] << ' ' << anchor << ' ' << (16383u ^ bad) << '\n';
        return passed;
    }

    void report() const {
        std::cerr << "indices " << input << " above_1e22 " << above << " invalid_2adic "
                  << invalid_two << " reached_modular_powers " << sieved << " anchors";
        for (auto x : anchors)
            std::cerr << ' ' << x;
        std::cerr << " finished_by_passing_count";
        for (auto x : finishes)
            std::cerr << ' ' << x;
        std::cerr << '\n';
    }
};
