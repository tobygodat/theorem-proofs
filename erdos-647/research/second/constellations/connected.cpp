// Enumerate the graph whose edges share at least the requested number of cofactors.
#include "checker.hpp"
#include <fstream>
#include <map>
#include <set>

struct Shape {
    unsigned k, d, index;
};
int branch(const mpz_class &n) {
    unsigned r = mpz_fdiv_ui(n.get_mpz_t(), 128);
    return r % 16 == 0 ? 16 : r == 56 || r == 120 ? int(r) : 0;
}
bool compatible(const Shape &form, int extra) {
    if (!extra || (form.index == 13 && form.k != unsigned(extra)))
        return false;
    if (form.k == 8 || form.k == 24)
        return (form.k == form.d) == (extra == 16);
    return true;
}

struct Graph {
    unsigned minimum;
    std::vector<Shape> forms;
    std::map<std::pair<unsigned, unsigned>, std::vector<Shape>> links;
    Checker sieve{0};
    uint64_t processed = 0, edge_tests = 0, components = 0, seed_count = 0, modular_powers = 0,
             reused_powers = 0;
    static constexpr size_t cache_size = 1u << 17;
    std::vector<mpz_class> cached_number = std::vector<mpz_class>(cache_size);
    std::vector<unsigned char> cached_verdict = std::vector<unsigned char>(cache_size);
    size_t largest = 0;
    unsigned max_depth = 0;
    std::map<int, uint64_t> scores;
    std::map<unsigned, uint64_t> depths;
    mpz_class q, exponent, power, two = 2, smallest = 0, largest_n = 0;

    Graph(const char *path, unsigned bound) : minimum(bound) {
        std::ifstream f(path);
        unsigned k, d;
        while (f >> k >> d) {
            auto it = std::find(original.begin(), original.end(), int(k));
            forms.push_back({k, d, unsigned(it - original.begin())});
        }
        if (!f.eof() || forms.size() != 47 || minimum < 1 || minimum > 10)
            throw std::invalid_argument("unsupported shape table or threshold");
        for (const auto &source : forms)
            for (const auto &to : forms)
                if (source.k != to.k && source.k * to.d == source.d * to.k)
                    links[{source.k, source.d}].push_back(to);
    }

    bool possible_prime() {
        uint64_t hash = 1469598103934665603ull;
        for (size_t i = 0; i < mpz_size(q.get_mpz_t()); ++i)
            hash = (hash ^ mpz_getlimbn(q.get_mpz_t(), i)) * 1099511628211ull;
        hash ^= hash >> 32;
        const size_t pos = hash & (cache_size - 1);
        if (cached_number[pos] == q) {
            ++reused_powers;
            return cached_verdict[pos];
        }
        ++modular_powers;
        exponent = q - 1;
        mpz_powm(power.get_mpz_t(), two.get_mpz_t(), exponent.get_mpz_t(), q.get_mpz_t());
        cached_number[pos] = q;
        cached_verdict[pos] = power == 1;
        return cached_verdict[pos];
    }

    void visit(const mpz_class &n, unsigned depth, std::set<mpz_class> &seen,
               std::vector<mpz_class> &next) {
        ++processed;
        if (!smallest || n < smallest)
            smallest = n;
        if (n > largest_n)
            largest_n = n;
        ++depths[depth];
        int extra = branch(n);
        if (!extra) {
            ++scores[-1];
            return;
        }
        int b = extra == 16 ? 0 : extra == 56 ? 1 : 2;
        Mask bad = 0;
        for (const auto &f : sieve.filters)
            bad |= f.bad[b][mpz_fdiv_ui(n.get_mpz_t(), f.p)];
        std::map<mpz_class, Mask> images;
        int score = 0;
        for (unsigned i = 0; i < 14; ++i) {
            if (bad >> i & 1)
                continue;
            unsigned k = i < 13 ? original[i] : extra;
            mpz_divexact_ui(q.get_mpz_t(), n.get_mpz_t(), k);
            --q;
            unsigned d = k, tau = 1, r = k;
            for (int p : base_primes) {
                if (r % p)
                    continue;
                int e = 0;
                do {
                    r /= p;
                    ++e;
                } while (r % p == 0);
                while (mpz_divisible_ui_p(q.get_mpz_t(), p)) {
                    mpz_divexact_ui(q.get_mpz_t(), q.get_mpz_t(), p);
                    if (d <= 245760)
                        d *= p;
                    ++e;
                }
                tau *= e + 1;
            }
            if (2 * tau > k + 2 || q < 2 || d > 245760)
                continue;
            if (!compatible({k, d, i}, extra))
                continue;
            if (!possible_prime())
                continue;
            ++score;
            for (const auto &to : links[{k, d}]) {
                mpz_class x = q * to.d + to.k;
                if (!mpz_divisible_ui_p(x.get_mpz_t(), 360360) || !compatible(to, branch(x)))
                    continue;
                if (seen.count(x))
                    continue;
                images[x] |= 1u << to.index;
            }
        }
        ++scores[score];
        if (score >= 12)
            std::cout << n << ' ' << depth << ' ' << score << '\n';
        for (const auto &[x, mask] : images) {
            ++edge_tests;
            if (unsigned(bits(mask)) >= minimum && seen.insert(x).second)
                next.push_back(x);
        }
    }

    void run(const std::vector<mpz_class> &seeds) {
        std::vector<mpz_class> layer = seeds, next;
        std::set<mpz_class> seen(layer.begin(), layer.end());
        seed_count += seen.size();
        unsigned depth = 0;
        for (; !layer.empty(); ++depth) {
            next.clear();
            for (const auto &n : layer)
                visit(n, depth, seen, next);
            layer.swap(next);
        }
        max_depth = std::max(max_depth, depth - 1);
        largest = std::max(largest, seen.size());
        ++components;
    }
};

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: connected MINIMUM_SHARED SHAPES < seeds\n";
        return 2;
    }
    Graph graph(argv[2], std::stoul(argv[1]));
    std::map<mpz_class, std::set<mpz_class>> cores;
    mpz_class n;
    while (std::cin >> n) {
        if (n <= 100000000 || !mpz_divisible_ui_p(n.get_mpz_t(), 360360))
            throw std::invalid_argument("unsupported seed");
        mpz_class h = n;
        for (int p : {2, 3, 5, 7})
            while (mpz_divisible_ui_p(h.get_mpz_t(), p))
                mpz_divexact_ui(h.get_mpz_t(), h.get_mpz_t(), p);
        if (h * 2520 <= 100000000)
            throw std::invalid_argument("small component needs separate exact handling");
        cores[h].insert(n);
    }
    if (!std::cin.eof() || cores.empty())
        return 2;
    for (const auto &[h, group] : cores)
        graph.run({group.begin(), group.end()});
    std::cerr << "min_integer " << graph.smallest << " max_integer " << graph.largest_n << '\n';
    std::cerr << "invariant_cores " << graph.components << " seeds " << graph.seed_count
              << " visited " << graph.processed << " largest_per_core " << graph.largest
              << " max_depth " << graph.max_depth << " other_unvisited_images " << graph.edge_tests
              << " modular_powers " << graph.modular_powers << " cached_powers "
              << graph.reused_powers << " scores";
    for (auto [s, v] : graph.scores)
        std::cerr << ' ' << s << '=' << v;
    std::cerr << " depths";
    for (auto [d, v] : graph.depths)
        std::cerr << ' ' << d << '=' << v;
    std::cerr << '\n';
}
