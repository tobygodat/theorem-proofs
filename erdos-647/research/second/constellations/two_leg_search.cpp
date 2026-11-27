// Include every admissible image of two single-prime transfers, regardless of intermediate modulus.
#include "checker.hpp"
#include <fstream>
#include <map>
#include <set>

struct Map {
    long a, b, c, required;
};
int exact_small(unsigned n) {
    unsigned r = n % 128;
    int extra = r % 16 == 0 ? 16 : r == 56 ? 56 : r == 120 ? 120 : 0;
    if (!extra)
        return -1;
    int score = 0;
    for (unsigned i = 0; i < 14; ++i) {
        unsigned k = i < 13 ? original[i] : extra, x = n - k, tau = 1;
        for (int p : base_primes) {
            unsigned e = 0;
            while (x % p == 0) {
                x /= p;
                ++e;
            }
            tau *= e + 1;
        }
        bool prime = x >= 2;
        for (unsigned p = 2; p * p <= x && prime; ++p)
            if (x % p == 0)
                prime = false;
        score += prime && 2 * tau <= k + 2;
    }
    return score;
}
int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: two_leg_search MINIMUM_SCORE MAPS < seeds\n";
        return 2;
    }
    int minimum = std::stoi(argv[1]);
    if (minimum < 6 || minimum > 14)
        return 2;
    Checker checker(14 - minimum);
    std::ifstream data(argv[2]);
    std::vector<Map> all;
    long a, b, c;
    while (data >> a >> b >> c) {
        if (c % 360360 || a < 1 || b < 1)
            throw std::invalid_argument("invalid reduced map");
        if (a == 1 && b == 1 && c == 0)
            continue;
        mpz_class inv, az = a, bz = b;
        if (b != 1 && !mpz_invert(inv.get_mpz_t(), az.get_mpz_t(), bz.get_mpz_t()))
            throw std::invalid_argument("map slope not reduced");
        mpz_class residue = inv * (-c / 360360);
        all.push_back({a, b, c, long(mpz_fdiv_ui(residue.get_mpz_t(), b))});
    }
    if (!data.eof() || all.empty())
        return 2;
    std::set<mpz_class> expanded;
    mpz_class n;
    while (std::cin >> n) {
        if (n <= 100000 || !mpz_divisible_ui_p(n.get_mpz_t(), 360360))
            throw std::invalid_argument("invalid seed");
        expanded.insert(n);
    }
    if (!std::cin.eof() || expanded.empty())
        return 2;
    std::vector<mpz_class> layer(expanded.begin(), expanded.end()), next;
    uint64_t images = 0, translated = 0, small = 0;
    mpz_class low = 0, high = 0;
    std::map<std::pair<int, bool>, uint64_t> new_scores;
    for (unsigned depth = 0; !layer.empty(); ++depth) {
        next.clear();
        for (const auto &src : layer) {
            mpz_class t = src / 360360;
            for (const auto &f : all) {
                if (mpz_fdiv_ui(t.get_mpz_t(), f.b) != unsigned(f.required))
                    continue;
                mpz_class x = (t * f.a + f.c / 360360) / f.b * 360360;
                if (x <= 100000 || x == src)
                    continue;
                ++images;
                translated += f.c != 0;
                if (!low || x < low)
                    low = x;
                if (x > high)
                    high = x;
                if (expanded.count(x))
                    continue;
                int score;
                if (x <= 100000000) {
                    ++small;
                    score = exact_small(x.get_ui());
                } else
                    score = checker.check(x, 0, false);
                if (score < minimum)
                    continue;
                expanded.insert(x);
                ++new_scores[{score, f.c != 0}];
                if (score >= 12)
                    std::cout << x << ' ' << score << ' ' << depth + 1 << ' ' << src << ' ' << f.a
                              << ' ' << f.b << ' ' << f.c << '\n';
                next.push_back(x);
            }
        }
        std::cerr << "depth " << depth << " sources " << layer.size() << " new " << next.size()
                  << " cumulative_images " << images << '\n';
        layer.swap(next);
    }
    std::cerr << "maps " << all.size() << " expanded " << expanded.size() << " image_occurrences "
              << images << " translated_occurrences " << translated << " exact_small_inspections "
              << small << " min " << low << " max " << high << " new_scores";
    for (auto [k, v] : new_scores)
        std::cerr << ' ' << k.first << (k.second ? "t" : "s") << '=' << v;
    std::cerr << '\n';
}
