#define main original_box_main
#include "../../exponent-box.cpp"
#undef main

int main() {
    const auto primes = primesTo(20000);
    std::vector<Pair> cells{{0, 0}};
    int before = 1;
    for (int period : {360, 720, 5040, 55440}) {
        const auto local = periodicPowers(period, primes);
        std::vector<Pair> next;
        for (auto [i, j] : cells)
            for (int a = i; a < period; a += before)
                for (int b = j; b < period; b += before)
                    if (!pairedFailure(a, b, local)) next.emplace_back(a, b);
        cells.swap(next);
        before = period;
        std::cerr << period << ' ' << cells.size() << '\n';
    }
    if (cells.size() != 4362) return 1;
    std::sort(cells.begin(), cells.end());
    for (auto [a,b] : cells) std::cout << a << ' ' << b << '\n';
}
