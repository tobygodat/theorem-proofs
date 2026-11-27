// Reverse every small-prime obstruction at each iterate of an integer affine map.
#include "checker.hpp"
#include <fstream>
#include <map>
using Word = uint64_t;
using Tile = std::array<Word, 4>;
constexpr unsigned HORIZON = 256;
int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "usage: integer_rays MAPS < eligible_seeds\n";
        return 2;
    }
    std::ifstream input(argv[1]);
    std::vector<std::pair<long, long>> maps;
    long a, c;
    while (input >> a >> c)
        maps.emplace_back(a, c);
    if (!input.eof() || maps.empty())
        return 2;
    std::vector<unsigned> primes;
    for (unsigned p = 17; p <= 5003; ++p) {
        bool prime = true;
        for (unsigned q = 2; q * q <= p; ++q)
            if (p % q == 0)
                prime = false;
        if (prime)
            primes.push_back(p);
    }
    std::vector<mpz_class> seeds;
    mpz_class n;
    std::vector<std::vector<uint16_t>> residues;
    while (std::cin >> n) {
        if (n <= mpz_class("10000000000000000000000") || !mpz_divisible_ui_p(n.get_mpz_t(), 360360))
            throw std::invalid_argument("invalid seed");
        seeds.push_back(n);
        residues.emplace_back();
        for (auto p : primes)
            residues.back().push_back(mpz_fdiv_ui(n.get_mpz_t(), p));
    }
    if (!std::cin.eof() || seeds.empty())
        return 2;
    Checker checker(0);
    uint64_t screened = 0;
    for (auto [scale, offset] : maps) {
        if (scale <= 1 || scale % 128 != 0 || (offset % 128 + 128) % 128 != 120 ||
            offset % 360360 != 0)
            throw std::invalid_argument("unsupported affine map");
        std::vector<std::vector<Tile>> deny;
        for (auto p : primes) {
            deny.emplace_back(p, Tile{});
            unsigned aa = scale % p, cc = (offset % long(p) + p) % p;
            unsigned inv = 1;
            while (inv < p && inv * aa % p != 1)
                ++inv;
            if (inv == p)
                throw std::logic_error("noninvertible");
            for (unsigned j = 0; j < 14; ++j) {
                unsigned r = (j < 13 ? original[j] : 120) % p;
                for (unsigned t = 0; t < HORIZON; ++t) {
                    r = (r + p - cc) * inv % p;
                    deny.back()[r][t >> 6] |= Word(1) << (t & 63);
                }
            }
        }
        uint64_t local = 0;
        for (unsigned i = 0; i < seeds.size(); ++i) {
            Tile left;
            left.fill(~Word(0));
            for (unsigned j = 0; j < primes.size(); ++j) {
                const auto &row = deny[j][residues[i][j]];
                for (unsigned k = 0; k < 4; ++k)
                    left[k] &= ~row[k];
                if (!(left[0] | left[1] | left[2] | left[3]))
                    break;
            }
            for (unsigned k = 0; k < 4; ++k)
                for (Word w = left[k]; w; w &= w - 1) {
                    unsigned t = k * 64 + __builtin_ctzll(w) + 1;
                    mpz_class p;
                    mpz_ui_pow_ui(p.get_mpz_t(), scale, t);
                    mpz_class x = p * seeds[i] + offset * ((p - 1) / (scale - 1));
                    ++local;
                    checker.check(x, 0);
                }
        }
        screened += local;
        std::cerr << "map " << scale << ' ' << offset << " survivors " << local << '\n';
    }
    std::cerr << "seeds " << seeds.size() << " maps " << maps.size() << " positive_iterations "
              << HORIZON << " total_input_map_exponents "
              << uint64_t(seeds.size()) * maps.size() * HORIZON << " after_trial_division "
              << screened << '\n';
    checker.report();
}
