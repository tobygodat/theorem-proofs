// Prime-sharing paths through integers outside all admissible congruence classes.
#include "checker.hpp"
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>

using Word = uint64_t;
struct Form {
    unsigned k, d, i;
};
struct Map {
    unsigned a, b;
    int c;
    Word from;
};
struct SieveRow {
    unsigned p;
    std::vector<unsigned> bad;
};
constexpr std::array<int, 16> shifts{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24, 16, 56, 120};

struct Hunt {
    std::vector<Form> forms;
    std::vector<Map> maps;
    std::array<std::map<unsigned, int>, 16> lookup;
    std::array<Word, 16> per_shift{};
    std::vector<SieveRow> sieve;
    static constexpr int cache_size = 1 << 17;
    std::vector<mpz_class> numbers = std::vector<mpz_class>(cache_size);
    std::vector<unsigned char> values = std::vector<unsigned char>(cache_size);
    std::set<mpz_class> seen;
    mpz_class q, e, power, two = 2, smallest = 0, highest = 0;
    mpz_class varying_slope_limit;
    uint64_t prps = 0, reuses = 0, irregular = 0, low_checks = 0;
    std::map<unsigned, uint64_t> eligible_scores;
    std::map<unsigned, uint64_t> depth_counts;

    Hunt(const char *path) {
        std::ifstream f(path);
        unsigned k, d;
        while (f >> k >> d) {
            unsigned i = std::find(shifts.begin(), shifts.end(), int(k)) - shifts.begin();
            if (i >= shifts.size())
                throw std::invalid_argument("unknown shift");
            lookup[i][d] = forms.size();
            per_shift[i] |= Word(1) << forms.size();
            forms.push_back({k, d, i});
        }
        if (!f.eof() || forms.size() != 47)
            throw std::invalid_argument("expected 47 shapes");
        std::map<std::tuple<unsigned, unsigned, int>, Word> raw;
        for (unsigned s = 0; s < forms.size(); ++s)
            for (const auto &t : forms) {
                const auto &v = forms[s];
                unsigned g = std::gcd(v.d, t.d), a = t.d / g, b = v.d / g;
                int c = int(b * t.k) - int(a * v.k);
                if (a == 1 && b == 1 && c == 0)
                    continue;
                raw[{a, b, c}] |= Word(1) << s;
            }
        for (const auto &[key, mask] : raw) {
            unsigned count = 0;
            for (auto group : per_shift)
                count += (group & mask) != 0;
            if (count < 2)
                continue;
            auto [a, b, c] = key;
            maps.push_back({a, b, c, mask});
        }
        if (maps.size() != 50)
            throw std::logic_error("map mismatch");
        const mpz_class m = 245760;
        varying_slope_limit = 360 * m * m;
        for (int p = 17; p <= 251; ++p) {
            bool prime = true;
            for (int j = 2; j * j <= p; ++j)
                if (p % j == 0)
                    prime = false;
            if (!prime)
                continue;
            SieveRow row{unsigned(p), std::vector<unsigned>(p)};
            for (unsigned i = 0; i < shifts.size(); ++i)
                row.bad[shifts[i] % p] |= 1u << i;
            sieve.push_back(std::move(row));
        }
    }

    bool possible_prime() {
        uint64_t hash = 1469598103934665603ull;
        for (size_t i = 0; i < mpz_size(q.get_mpz_t()); ++i)
            hash = (hash ^ mpz_getlimbn(q.get_mpz_t(), i)) * 1099511628211ull;
        hash ^= hash >> 32;
        size_t slot = hash & (cache_size - 1);
        if (numbers[slot] == q) {
            ++reuses;
            return values[slot];
        }
        ++prps;
        e = q - 1;
        mpz_powm(power.get_mpz_t(), two.get_mpz_t(), e.get_mpz_t(), q.get_mpz_t());
        numbers[slot] = q;
        values[slot] = power == 1;
        return values[slot];
    }

    void visit(const mpz_class &n, unsigned depth, std::vector<mpz_class> &next) {
        if (!smallest || n < smallest)
            smallest = n;
        if (n > highest)
            highest = n;
        ++depth_counts[depth];
        unsigned bad = 0;
        if (n > 100000000)
            for (const auto &s : sieve)
                bad |= s.bad[mpz_fdiv_ui(n.get_mpz_t(), s.p)];
        Word good = 0;
        unsigned active = 0;
        bool small = n <= varying_slope_limit;
        std::set<mpz_class> qs;
        for (unsigned i = 0; i < shifts.size(); ++i) {
            unsigned k = shifts[i];
            if ((bad >> i & 1) || n <= k || !mpz_divisible_ui_p(n.get_mpz_t(), k))
                continue;
            q = n - k;
            unsigned d = 1;
            for (int p : base_primes)
                while (mpz_divisible_ui_p(q.get_mpz_t(), p)) {
                    mpz_divexact_ui(q.get_mpz_t(), q.get_mpz_t(), p);
                    if (d <= 245760)
                        d *= p;
                }
            auto it = lookup[i].find(d);
            if (it == lookup[i].end() || q < 17 || !possible_prime())
                continue;
            good |= Word(1) << it->second;
            active |= 1u << i;
            if (small)
                qs.insert(q);
        }
        unsigned r = mpz_fdiv_ui(n.get_mpz_t(), 128);
        int extra = r % 16 == 0 ? 13 : r == 56 ? 14 : r == 120 ? 15 : -1;
        bool eligible = extra >= 0 && mpz_divisible_ui_p(n.get_mpz_t(), 360360);
        if (eligible) {
            unsigned score = bits(active & 8191u) + ((active >> extra) & 1);
            ++eligible_scores[score];
            if (score >= 13)
                std::cout << n << ' ' << depth << ' ' << score << '\n';
        } else
            ++irregular;
        if (small) {
            ++low_checks;
            std::map<mpz_class, unsigned> possible;
            for (const auto &z : qs) {
                std::set<mpz_class> images;
                for (const auto &f : forms)
                    images.insert(f.d * z + f.k);
                for (const auto &x : images)
                    if (!seen.count(x))
                        ++possible[x];
            }
            for (const auto &[x, matches] : possible)
                if (matches >= 2 && seen.insert(x).second)
                    next.push_back(x);
            return;
        }
        for (const auto &m : maps) {
            if (__builtin_popcountll(good & m.from) < 2)
                continue;
            mpz_class x = n * m.a + m.c;
            if (!mpz_divisible_ui_p(x.get_mpz_t(), m.b))
                throw std::logic_error("inexact image");
            mpz_divexact_ui(x.get_mpz_t(), x.get_mpz_t(), m.b);
            if (seen.insert(x).second)
                next.push_back(x);
        }
    }

    void run() {
        std::vector<mpz_class> layer(seen.begin(), seen.end()), next;
        for (unsigned depth = 0; !layer.empty(); ++depth) {
            next.clear();
            for (const auto &n : layer)
                visit(n, depth, next);
            layer.swap(next);
        }
        std::cerr << "visited " << seen.size() << " ineligible " << irregular << " min " << smallest
                  << " max " << highest << " direct_small_vertices " << low_checks
                  << " modular_powers " << prps << " cache_hits " << reuses << " eligible_scores";
        for (const auto &[s, c] : eligible_scores)
            std::cerr << ' ' << s << '=' << c;
        std::cerr << " depths";
        for (const auto &[j, c] : depth_counts)
            std::cerr << ' ' << j << '=' << c;
        std::cerr << '\n';
    }
};
int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "usage: unrestricted SHAPES < seeds\n";
        return 2;
    }
    Hunt hunt(argv[1]);
    mpz_class n;
    while (std::cin >> n) {
        if (n < 1)
            throw std::invalid_argument("nonpositive seed");
        hunt.seen.insert(n);
    }
    if (!std::cin.eof() || hunt.seen.empty())
        return 2;
    hunt.run();
}
