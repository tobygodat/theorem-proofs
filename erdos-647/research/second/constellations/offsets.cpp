// Recover new targets from prime factors at arbitrary nearby source positions.
#include "checker.hpp"
#include <unordered_map>
#include <map>
using U = unsigned __int128;
using I = __int128;
using u64 = uint64_t;
struct Hash {
    size_t operator()(U n) const {
        return uint64_t(n) ^ (uint64_t(n >> 64) * 11400714819323198485ull);
    }
};
std::string str(U n) {
    std::string s;
    do {
        s.push_back('0' + n % 10);
        n /= 10;
    } while (n);
    std::reverse(s.begin(), s.end());
    return s;
}
U parse(std::string s) {
    U n = 0;
    for (auto c : s) {
        if (c < '0' || c > '9' || n > (~U(0) - (c - '0')) / 10)
            throw std::invalid_argument("bad number");
        n = 10 * n + c - '0';
    }
    return n;
}
constexpr unsigned M = 360360;
struct Image {
    unsigned k, d;
};
struct Anchor {
    Mask matched = 0;
    bool affine = false;
    unsigned first_offset = 0;
};
int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: offsets J B SHAPES < seed_numbers\n";
        return 2;
    }
    int J = std::stoi(argv[1]), B = std::stoi(argv[2]);
    if (J < 1 || J > 4000000 || B < 13 || B > 65521)
        return 2;
    std::vector<int> primes;
    for (int p = 2; p <= B; ++p) {
        bool good = true;
        for (int q : primes) {
            if (q * q > p)
                break;
            if (p % q == 0) {
                good = false;
                break;
            }
        }
        if (good)
            primes.push_back(p);
    }
    std::vector<Image> forms;
    FILE *f = fopen(argv[3], "r");
    if (!f)
        return 2;
    unsigned k, d;
    while (fscanf(f, "%u%u", &k, &d) == 2)
        forms.push_back({k, d});
    fclose(f);
    if (forms.size() != 47)
        return 2;
    std::vector<std::vector<Image>> by_residue(M);
    for (auto f : forms)
        for (unsigned r = 0; r < M; ++r)
            if ((u64(f.d) * r + f.k) % M == 0)
                by_residue[r].push_back(f);
    std::vector<U> rest(J + 1);
    U low = parse("10000000000000000000000");
    Checker checker(1);
    uint64_t seeds = 0, sites = 0, screened = 0, claims = 0, images = 0, translated = 0, multiple = 0,
             multi_affine = 0;
    std::map<unsigned, u64> multiplicity;
    std::string line;
    mpz_class z, e, result, two = 2, zn;
    while (std::cin >> line) {
        U N = parse(line);
        if (N % M || N <= unsigned(J) || N > (~U(0) - 120) / 245760)
            throw std::invalid_argument("unsupported seed");
        for (int j = 1; j <= J; ++j)
            rest[j] = N - j;
        for (int p : primes) {
            int at = N % p;
            if (!at)
                at = p;
            for (int j = at; j <= J; j += p) {
                do {
                    rest[j] /= p;
                } while (rest[j] % p == 0);
            }
        }
        std::unordered_map<U, Anchor, Hash> hits;
        for (int j = 1; j <= J; ++j) {
            U q = rest[j];
            if (q <= low / 245760 - 1)
                continue;
            auto &fs = by_residue[q % M];
            if (fs.empty())
                continue;
            bool useful = false;
            for (auto t : fs) {
                U x = t.d * q + t.k;
                if (x > low && x != N) {
                    useful = true;
                    break;
                }
            }
            if (!useful)
                continue;
            ++screened;
            const u64 limbs[2] = {u64(q), u64(q >> 64)};
            mpz_import(z.get_mpz_t(), limbs[1] ? 2 : 1, -1, sizeof(u64), 0, 0, limbs);
            e = z - 1;
            mpz_powm(result.get_mpz_t(), two.get_mpz_t(), e.get_mpz_t(), z.get_mpz_t());
            if (result != 1)
                continue;
            U E = (N - j) / q;
            for (auto t : fs) {
                U x = t.d * q + t.k;
                if (x <= low || x == N)
                    continue;
                unsigned index = 13;
                for (unsigned i = 0; i < original.size(); ++i)
                    if (original[i] == int(t.k))
                        index = i;
                if (index == 13) {
                    unsigned r = x % 128;
                    int extra = r % 16 == 0 ? 16 : r == 56 ? 56 : r == 120 ? 120 : 0;
                    if (extra != int(t.k))
                        continue;
                }
                auto &h = hits[x];
                h.matched |= 1u << index;
                h.affine |= E * t.k != U(t.d) * j;
                if (!h.first_offset)
                    h.first_offset = j;
                ++claims;
            }
        }
        for (const auto &entry : hits) {
            auto x = entry.first;
            auto h = entry.second;
            unsigned count = bits(h.matched);
            ++images;
            translated += h.affine;
            multiple += count >= 2;
            multi_affine += count >= 2 && h.affine;
            ++multiplicity[count];
            if (count >= 2 && h.affine)
                std::cerr << "AFFINE " << str(N) << ' ' << str(x) << ' ' << h.first_offset << ' '
                          << h.matched << '\n';
            const u64 limbs[2] = {u64(x), u64(x >> 64)};
            mpz_import(zn.get_mpz_t(), limbs[1] ? 2 : 1, -1, sizeof(u64), 0, 0, limbs);
            checker.check(zn, h.matched);
        }
        ++seeds;
        sites += J;
    }
    std::cerr << "sources " << seeds << " shifted_positions " << sites << " tested_residuals "
              << screened << " claims " << claims << " source_image_pairs " << images
              << " nonzero_translation " << translated << " multiple_forms " << multiple
              << " multiple_nonzero_translation " << multi_affine << " multiplicities";
    for (auto [m, n] : multiplicity)
        std::cerr << ' ' << m << '=' << n;
    std::cerr << '\n';
    checker.report();
}
