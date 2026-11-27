// Explore every allowed nonidentity dilation, recursively retaining high-scoring images.
#include "checker.hpp"
#include <fstream>
#include <map>
#include <set>

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: walk TOLERANCE RATIO_FILE < seed_numbers\n";
        return 2;
    }
    Checker checker(std::stoi(argv[1]));
    std::ifstream factors(argv[2]);
    std::vector<std::pair<int, int>> ratios;
    int a, b;
    while (factors >> a >> b)
        ratios.emplace_back(a, b);
    if (!factors.eof() || ratios.size() != 76)
        return 2;
    std::set<mpz_class> layer, expanded, evaluated;
    mpz_class n;
    while (std::cin >> n) {
        if (n <= 100000000 || !mpz_divisible_ui_p(n.get_mpz_t(), 360360))
            throw std::invalid_argument("unsupported seed");
        layer.insert(n);
    }
    if (!std::cin.eof() || layer.empty())
        return 2;
    expanded = layer;
    std::map<int, uint64_t> scores;
    auto score = [&](const mpz_class &x, unsigned depth) {
        int s = checker.check(x, 0, false);
        if (s >= 0) {
            std::cout << x << ' ' << depth << ' ' << s << '\n';
            ++scores[s];
        }
        return s;
    };
    for (const auto &x : layer) {
        evaluated.insert(x);
        score(x, 0);
    }
    for (unsigned depth = 0; !layer.empty(); ++depth) {
        std::set<mpz_class> next;
        for (const auto &source : layer) {
            mpz_class t = source / 360360;
            for (auto [aa, bb] : ratios) {
                if (!mpz_divisible_ui_p(t.get_mpz_t(), bb))
                    continue;
                mpz_class x = (t / bb) * aa * 360360;
                if (!evaluated.insert(x).second)
                    continue;
                if (score(x, depth + 1) >= 0 && expanded.insert(x).second)
                    next.insert(x);
            }
        }
        std::cerr << "depth " << depth << " sources " << layer.size() << " next " << next.size()
                  << " distinct_examined " << evaluated.size() << '\n';
        layer.swap(next);
    }
    std::cerr << "expansion_complete " << expanded.size() << " scores";
    for (auto [s, c] : scores)
        std::cerr << ' ' << s << '=' << c;
    std::cerr << '\n';
    checker.report();
}
