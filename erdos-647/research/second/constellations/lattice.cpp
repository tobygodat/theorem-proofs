// Reverse index for the multiplicative components n=h*2^a*3^b*5^c*7^d.
#include "checker.hpp"
#include <limits>
#include <unordered_map>

using u64 = unsigned long;
static_assert(sizeof(u64) == 8);
using u16 = std::uint16_t;

u64 one_word(const mpz_class &z) {
    if (!mpz_fits_ulong_p(z.get_mpz_t()) || sizeof(unsigned long) != 8)
        throw std::invalid_argument("multiplicative height exceeds the 64-position tile");
    return z.get_ui();
}

u64 floor_bits(u64 q) { return q ? ~u64(0) >> __builtin_clzll(q) : 0; }

struct Odd {
    u64 value;
    std::array<int, 6> parent{};
    std::vector<u16> residues;
};
constexpr std::array<int, 6> parts{1, 3, 5, 9, 7, 15};
constexpr std::array<int, 13> col_id{0, 0, 1, 0, 2, 1, 0, 3, 2, 1, 3, 2, 1};
constexpr std::array<int, 13> two_exp{0, 1, 0, 2, 0, 1, 3, 0, 1, 2, 1, 2, 3};

struct Orbit {
    const mpz_class lo, hi;
    const int tolerance;
    Checker checker;
    std::vector<Odd> odd;
    std::vector<int> primes;
    std::vector<std::vector<u64>> prime_masks, relative;
    std::vector<u64> good, known, passes;
    uint64_t inputs = 0, raw = 0, invalid = 0, coarse = 0, fermat_evals = 0, reused = 0;
    mpz_class v, z, e, result, two = 2;

    Orbit(mpz_class low, mpz_class high, u64 max_factor, int tol)
        : lo(low), hi(high), tolerance(tol), checker(tol) {
        if (tol < 0 || tol > 2)
            throw std::invalid_argument("lattice tolerances are 0,1,2");
        for (int p = 17; p <= 251; ++p) {
            bool prime = true;
            for (int d = 2; d * d <= p; ++d)
                if (p % d == 0)
                    prime = false;
            if (!prime)
                continue;
            primes.push_back(p);
            std::vector<u64> row(p);
            for (int r = 0; r < p; ++r) {
                int x = r;
                for (int a = 0; a < 64; ++a) {
                    if (x != 1)
                        row[r] |= u64(1) << a;
                    x = (x * 2) % p;
                }
            }
            prime_masks.push_back(row);
            relative.emplace_back(p);
        }
        auto extend = [&](auto &&self, u64 x, int i) -> void {
            if (i == 3) {
                odd.push_back({x, {}, {}});
                return;
            }
            int p = (i == 0 ? 3 : i == 1 ? 5 : 7);
            for (;;) {
                self(self, x, i + 1);
                if (x > max_factor / p)
                    break;
                x *= p;
            }
        };
        extend(extend, 1, 0);
        std::sort(odd.begin(), odd.end(),
                  [](const Odd &a, const Odd &b) { return a.value < b.value; });
        std::unordered_map<u64, int> index;
        for (unsigned i = 0; i < odd.size(); ++i) {
            auto &o = odd[i];
            index[o.value] = i;
            for (unsigned c = 0; c < parts.size(); ++c)
                o.parent[c] = (o.value % parts[c] == 0 ? index.at(o.value / parts[c]) : -1);
            for (int p : primes)
                o.residues.push_back(o.value % p);
        }
        good.resize(odd.size());
        known.resize(odd.size());
        passes.resize(odd.size());
    }

    bool prime_cell(const mpz_class &h, int i, int a) {
        u64 bit = u64(1) << a;
        if (!(good[i] & bit))
            return false;
        if (known[i] & bit) {
            ++reused;
            return (passes[i] & bit) != 0;
        }
        known[i] |= bit;
        ++fermat_evals;
        z = h * odd[i].value;
        mpz_mul_2exp(z.get_mpz_t(), z.get_mpz_t(), a);
        --z;
        for (int p : {2, 3, 5, 7})
            while (mpz_divisible_ui_p(z.get_mpz_t(), p))
                mpz_divexact_ui(z.get_mpz_t(), z.get_mpz_t(), p);
        if (z < 2)
            return false;
        e = z - 1;
        mpz_powm(result.get_mpz_t(), two.get_mpz_t(), e.get_mpz_t(), z.get_mpz_t());
        if (result != 1)
            return false;
        passes[i] |= bit;
        return true;
    }

    void run(const mpz_class &h) {
        if (!mpz_divisible_ui_p(h.get_mpz_t(), 143) || mpz_gcd_ui(nullptr, h.get_mpz_t(), 210) != 1)
            throw std::invalid_argument("invalid rough core");
        ++inputs;
        u64 top = one_word(hi / h), bottom = one_word(lo / h);
        for (unsigned j = 0; j < primes.size(); ++j) {
            int p = primes[j], r = mpz_fdiv_ui(h.get_mpz_t(), p);
            for (int x = 0; x < p; ++x)
                relative[j][x] = prime_masks[j][x * r % p];
        }
        int h16 = mpz_fdiv_ui(h.get_mpz_t(), 16);
        for (unsigned i = 0; i < odd.size() && odd[i].value <= top; ++i) {
            const auto &o = odd[i];
            u64 mask = ~u64(0);
            for (unsigned j = 0; j < primes.size(); ++j)
                mask &= relative[j][o.residues[j]];
            good[i] = mask;
            known[i] = passes[i] = 0;
            if (o.value % 315)
                continue;
            u64 range = floor_bits(top / o.value) & ~floor_bits(bottom / o.value) & ~u64(7);
            if (!range)
                continue;
            raw += __builtin_popcountll(range);
            int residue = (o.value % 16) * h16 % 16;
            bool use56 = residue == 7;
            if ((range & 8) && residue != 7 && residue != 15) {
                ++invalid;
                range &= ~u64(8);
            }
            u64 r0 = range, r1 = range, r2 = range;
            auto join = [&](u64 column) {
                r2 = (r2 & column) | r1;
                r1 = (r1 & column) | r0;
                r0 &= column;
            };
            for (int f = 0; f < 13; ++f)
                join(good[o.parent[col_id[f]]] << two_exp[f]);
            int side = o.parent[use56 ? 4 : 5];
            u64 extra = (good[i] << 4) | ((good[side] & 1) << 3);
            join(extra);
            u64 live = tolerance == 0 ? r0 : tolerance == 1 ? r1 : r2;
            coarse += __builtin_popcountll(live);
            for (; live; live &= live - 1) {
                int a = __builtin_ctzll(live), bad = 0;
                for (int f = 0; f < 13 && bad <= tolerance; ++f)
                    bad += !prime_cell(h, o.parent[col_id[f]], a - two_exp[f]);
                if (bad > tolerance)
                    continue;
                bad += !prime_cell(h, a == 3 ? side : int(i), a == 3 ? 0 : a - 4);
                if (bad <= tolerance) {
                    v = h * o.value;
                    mpz_mul_2exp(v.get_mpz_t(), v.get_mpz_t(), a);
                    checker.check(v, 0);
                }
            }
        }
    }

    void report() const {
        std::cerr << "cores " << inputs << " raw " << raw << " invalid_2adic " << invalid
                  << " coarse_join " << coarse << " distinct_Fermat_cells " << fermat_evals
                  << " cached_uses " << reused << "\n";
        checker.report();
    }
};

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: lattice EXCLUSIVE_LO INCLUSIVE_HI TOLERANCE < core_list\n";
        return 2;
    }
    mpz_class lo(argv[1]), hi(argv[2]);
    std::vector<mpz_class> cores;
    mpz_class h;
    while (std::cin >> h)
        if (h <= hi / 2520)
            cores.push_back(h);
    if (!std::cin.eof() || cores.empty())
        return 2;
    std::sort(cores.begin(), cores.end());
    if (std::adjacent_find(cores.begin(), cores.end()) != cores.end())
        throw std::invalid_argument("duplicate core");
    Orbit orbit(lo, hi, one_word(hi / cores.front()), std::stoi(argv[3]));
    for (const auto &core : cores)
        orbit.run(core);
    orbit.report();
}
