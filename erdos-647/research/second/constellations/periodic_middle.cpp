// Sieve whole exponent classes using divisor-count lower bounds at every short shift.
#include "checker.hpp"
#include <map>
#include <sstream>
#include <limits>

constexpr unsigned POWER_LIMIT = 65536;
unsigned power_mod(unsigned a, uint64_t e, unsigned m) {
    uint64_t v = 1, b = a % m;
    while (e) {
        if (e & 1)
            v = v * b % m;
        b = b * b % m;
        e >>= 1;
    }
    return v;
}
struct Prime {
    unsigned p, cap, mod, physical;
    std::vector<unsigned> powers;
    unsigned rem = 0;
};

struct Cover {
    uint64_t L;
    unsigned base, B, H, mult;
    int offset;
    std::vector<Prime> primes;
    std::vector<unsigned> tau;
    std::map<unsigned, uint64_t> obstructions;
    uint64_t inputs = 0, classes = 0, closed = 0, unresolved = 0;
    Cover(unsigned b, uint64_t period, unsigned bound, unsigned window, bool points)
        : L(period), base(b), B(bound), H(window), mult(b == 2 ? 1 : 2), offset(b == 2 ? 8 : -9),
          tau(H + 1) {
        if ((b != 2 && b != 3) || !L || !H || B < 17 || B > 50000 || H > 1000)
            throw std::invalid_argument("unsupported range");
        for (unsigned p = 2; p <= B; ++p) {
            bool prime = true;
            for (unsigned j = 2; j * j <= p; ++j)
                if (p % j == 0)
                    prime = false;
            if (!prime)
                continue;
            unsigned e = 0, q = 1;
            while (q <= POWER_LIMIT / p) {
                unsigned new_q = q * p, D = new_q * (p == 2 ? mult : 1);
                if (!points && p != base && power_mod(power_mod(base, 60, D), L, D) != 1)
                    break;
                ++e;
                q = new_q;
            }
            if (!e)
                continue;
            Prime t{p, e, q, q * (p == 2 ? mult : 1), {}, 0};
            unsigned g = power_mod(base, 60, t.physical), v = p == base ? 0 : 1;
            do {
                t.powers.push_back(v);
                v = uint64_t(v) * g % t.physical;
            } while (v != t.powers.front());
            if (!points && L % t.powers.size())
                throw std::logic_error("incorrect orbit period");
            primes.push_back(std::move(t));
        }
        mpz_class lower{"10000000000000000000000"}, G, pbound;
        mpz_ui_pow_ui(G.get_mpz_t(), base, 60 * 257);
        lower = ((mult * lower + offset) * G - offset) / mult - H;
        mpz_ui_pow_ui(pbound.get_mpz_t(), B, H + 1);
        if (lower <= pbound)
            throw std::invalid_argument("t >= 257 tail bound too small");
    }
    unsigned first_failure(uint64_t a) {
        std::fill(tau.begin(), tau.end(), 1u);
        for (const auto &row : primes) {
            unsigned p = row.p, mod = row.mod, phys = row.physical;
            int residue = (uint64_t(row.rem) * row.powers[a % row.powers.size()]) % phys;
            residue = (residue - offset) % int(phys);
            if (residue < 0)
                residue += phys;
            if (mult == 2) {
                if (p == 2) {
                    if (residue % 2)
                        throw std::logic_error("incorrect parity");
                    residue /= 2;
                } else {
                    if (residue % 2)
                        residue += phys;
                    residue /= 2;
                }
            }
            unsigned start = residue % p;
            if (!start)
                start = p;
            for (unsigned k = start; k <= H; k += p) {
                unsigned diff = (residue + mod - (k % mod)) % mod, e = 0;
                if (!diff)
                    e = row.cap;
                else
                    do {
                        diff /= p;
                        ++e;
                    } while (diff % p == 0);
                tau[k] *= 1 + e;
                if (2 * tau[k] > k + 2)
                    return k;
            }
        }
        return 0;
    }
    void run(const mpz_class &n, const std::vector<uint64_t> &starts, uint64_t previous,
             unsigned factor, bool output_residues, bool points) {
        if (n <= mpz_class("10000000000000000000000") || !mpz_divisible_ui_p(n.get_mpz_t(), 360360) ||
            starts.empty())
            throw std::invalid_argument("invalid input");
        mpz_class c = mult * n + offset;
        for (auto &row : primes)
            row.rem = mpz_fdiv_ui(c.get_mpz_t(), row.physical);
        uint64_t left = 0;
        ++inputs;
        for (auto r : starts) {
            if (r >= previous)
                throw std::invalid_argument("invalid starting residue");
            for (unsigned j = 0; j < factor; ++j) {
                uint64_t t = r + previous * j;
                if (points && r < 257)
                    t += previous * ((257 - r + previous - 1) / previous);
                ++classes;
                unsigned k = first_failure(t);
                if (k)
                    ++obstructions[k];
                else {
                    if (output_residues) {
                        if (!left)
                            std::cout << n;
                        std::cout << ' ' << t;
                    }
                    ++left;
                }
            }
        }
        if (!left)
            ++closed;
        unresolved += left;
        if (left) {
            if (!output_residues)
                std::cout << n << ' ' << left;
            std::cout << '\n';
        }
    }
};
int main(int argc, char **argv) {
    if (argc != 5 && argc != 7) {
        std::cerr << "usage: periodic_middle BASE OLD_PERIOD B H [hex|sparse|points FACTOR]\n";
        return 2;
    }
    uint64_t previous = std::stoull(argv[2]);
    unsigned factor = argc == 7 ? std::stoul(argv[6]) : 1;
    std::string mode = argc == 7 ? argv[5] : "hex";
    if (!factor || !previous || previous > std::numeric_limits<uint64_t>::max() / factor ||
        (mode != "hex" && mode != "sparse" && mode != "points"))
        return 2;
    Cover cover(std::stoul(argv[1]), previous * factor, std::stoul(argv[3]), std::stoul(argv[4]),
                mode == "points");
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream input(line);
        mpz_class n, mask;
        if (!(input >> n))
            return 2;
        std::vector<uint64_t> residues;
        if (mode == "hex") {
            std::string hex, tail;
            if (!(input >> hex) || input >> tail || mask.set_str(hex, 16) != 0 || mask < 1 ||
                mpz_sizeinbase(mask.get_mpz_t(), 2) > previous)
                throw std::invalid_argument("bad mask");
            for (auto t = mpz_scan1(mask.get_mpz_t(), 0); t < previous;
                 t = mpz_scan1(mask.get_mpz_t(), t + 1))
                residues.push_back(t);
        } else {
            uint64_t r;
            while (input >> r)
                residues.push_back(r);
            if (!input.eof())
                return 2;
        }
        cover.run(n, residues, previous, factor, argc == 7, mode == "points");
    }
    if (!std::cin.eof())
        return 2;
    if (mode == "points") {
        std::cerr << "sampled_rays " << cover.inputs << " explicit_exponents " << cover.classes
                  << " rays_with_no_surviving_sample " << cover.closed << " surviving_integers "
                  << cover.unresolved;
    } else {
        std::cerr << "open_input_rays " << cover.inputs << " input_classes " << cover.classes
                  << " additional_closed_rays " << cover.closed << " surviving_classes "
                  << cover.unresolved;
    }
    std::cerr << " usable_primes " << cover.primes.size() << " obstruction_shifts";
    for (auto [k, c] : cover.obstructions)
        std::cerr << ' ' << k << '=' << c;
    std::cerr << '\n';
}
