#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;

struct Filter { unsigned period, count; std::vector<unsigned char> passes; };
struct Hit { unsigned d, k; };
struct Wheel { unsigned period = 1; std::vector<unsigned> residues{0}; };

u128 parse(const char *s) {
    u128 n = 0;
    for (; *s; ++s) { assert(*s >= '0' && *s <= '9'); n = 10 * n + (*s - '0'); }
    return n;
}

std::string decimal(u128 n) {
    if (n == 0) return "0";
    std::string s;
    while (n) { s.push_back('0' + n % 10); n /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

u128 gcd128(u128 a, u128 b) {
    while (b) {
        u128 r = a % b;
        a = b; b = r;
    }
    return a;
}

std::vector<unsigned> divisors(u128 n, unsigned cap = std::numeric_limits<unsigned>::max()) {
    std::vector<unsigned> ds{1};
    auto extend = [&](u64 p, unsigned e) {
        size_t old = ds.size();
        for (size_t i = 0; i < old; ++i) {
            u64 x = ds[i];
            for (unsigned j = 0; j < e && x <= cap / p; ++j) {
                x *= p;
                ds.push_back(static_cast<unsigned>(x));
            }
        }
    };
    for (u64 p = 2; p <= n / p; ++p) {
        if (n % p) continue;
        unsigned e = 0;
        do { n /= p; ++e; } while (n % p == 0);
        extend(p, e);
    }
    if (n > 1 && n <= cap) extend(static_cast<u64>(n), 1);
    std::sort(ds.begin(), ds.end());
    return ds;
}

template<class Integer> Hit prefix_inner(Integer n, unsigned D, unsigned max_k) {
    std::vector<unsigned> counts(max_k + 1, 0);
    for (unsigned d = 1; d <= D; ++d) {
        unsigned r = n % d;
        for (unsigned k = r ? r : d; k <= max_k; k += d)
            if (++counts[k] > k / 2 + 1)
                return {d, k};
    }
    return {0, 0};
}

Hit prefix(u128 n, unsigned D, unsigned max_k) {
    if (n <= std::numeric_limits<u64>::max())
        return prefix_inner(static_cast<u64>(n), D, max_k);
    return prefix_inner(n, D, max_k);
}

Hit first(u128 n, unsigned D) {
    for (;;) {
        Hit h = prefix(n, D, 2 * D - 3);
        if (h.d) return h;
        if (D >= 200000) {
            std::cout << "CHECK FULL ENDPOINT " << decimal(n) << " passed " << D << std::endl;
            std::exit(3);
        }
        D = std::min(2 * D, 200000u);
    }
}

Filter prime_filter(u128 step, u128 intercept, unsigned p, unsigned D,
                    const std::vector<std::vector<unsigned>> &base) {
    Filter f{p, p, std::vector<unsigned char>(p, 1)};
    unsigned inv = 1;
    while ((step % p * inv) % p != 1) ++inv;
    for (unsigned k = 1; k < base.size(); ++k) {
        const auto &g = base[k];
        unsigned h = std::upper_bound(g.begin(), g.end(), D) - g.begin();
        h += std::upper_bound(g.begin(), g.end(), D / p) - g.begin();
        if (2 * h > k + 2) {
            unsigned r = (k % p + p - intercept % p) * inv % p;
            if (f.passes[r]) { f.passes[r] = 0; --f.count; }
        }
    }
    return f;
}

Filter power_filter(u128 step, u128 intercept, unsigned q, unsigned D) {
    auto base = divisors(step, D);
    auto extra = divisors(q, D);
    std::vector<unsigned> ds;
    for (unsigned b : base)
        for (unsigned e : extra)
            if (b <= D / e) ds.push_back(b*e);
    std::sort(ds.begin(), ds.end());
    ds.erase(std::unique(ds.begin(), ds.end()), ds.end());
    unsigned end = 2 * ds.size() - 3;
    Filter f{q, q, std::vector<unsigned char>(q, 1)};
    for (unsigned r = 0; r < q; ++r) {
        std::vector<unsigned> counts(end + 1, 0);
        for (unsigned d : ds) {
            unsigned kr = (step % d * r + intercept % d) % d;
            for (unsigned k = kr ? kr : d; k <= end; k += d)
                if (++counts[k] > k / 2 + 1) {
                    f.passes[r] = 0;
                    break;
                }
            if (!f.passes[r]) { --f.count; break; }
        }
    }
    return f;
}

Wheel combine(std::vector<Filter> &filters) {
    Wheel w;
    std::vector<Filter> rest;
    for (Filter &f : filters) {
        if (static_cast<u64>(w.period) * f.period > 12000000 ||
            static_cast<u64>(w.residues.size()) * f.count > 240000) {
            rest.push_back(std::move(f)); continue;
        }
        std::vector<unsigned> next;
        for (unsigned j = 0; j < f.period; ++j)
            for (unsigned r : w.residues) {
                unsigned t = r + j * w.period;
                if (f.passes[t % f.period]) next.push_back(t);
            }
        w.residues.swap(next);
        w.period *= f.period;
    }
    filters.swap(rest);
    return w;
}

unsigned inverse(unsigned a, unsigned modulus) {
    std::int64_t r = a, next_r = modulus, t = 1, next_t = 0;
    while (next_r) {
        auto q = r / next_r;
        auto rr = r - q * next_r, tt = t - q * next_t;
        r = next_r; next_r = rr; t = next_t; next_t = tt;
    }
    assert(r == 1);
    return (t % modulus + modulus) % modulus;
}

template<class F> void two_wheels(const Wheel &w, Wheel v, u64 length, F visit) {
    unsigned inv = inverse(w.period % v.period, v.period);
    for (unsigned &a : v.residues) a = static_cast<u64>(a) * inv % v.period;
    std::sort(v.residues.begin(), v.residues.end());
    for (unsigned r : w.residues) {
        if (r >= length) break;
        u64 last = (length - 1 - r) / w.period;
        unsigned shift = static_cast<u64>(r) * inv % v.period;
        // r + W*j survives the second wheel iff j + shift lies in this sorted list modulo V.
        for (u64 base = 0; base <= last + shift; base += v.period) {
            unsigned low = base >= shift ? 0 : shift - base;
            unsigned high = std::min<u64>(v.period - 1, last + shift - base);
            auto it = std::lower_bound(v.residues.begin(), v.residues.end(), low);
            while (it != v.residues.end() && *it <= high) {
                visit(r + (base + *it - shift) * w.period);
                ++it;
            }
        }
    }
}

int main(int argc, char **argv) {
    // Endpoints are step*t + intercept, with start <= t < start+length.
    assert(argc >= 5 && argc <= 8);
    u128 step = parse(argv[1]);
    u128 start = parse(argv[2]);
    u64 length = std::strtoull(argv[3], nullptr, 10);
    unsigned record = std::strtoul(argv[4], nullptr, 10), initial = record;
    unsigned prime_cap = argc >= 6 ? std::strtoul(argv[5], nullptr, 10) : 997;
    u128 intercept = argc >= 7 ? parse(argv[6]) : 0;
    std::string mode = argc == 8 ? argv[7] : "";
    bool square = mode == "square";
    bool emit = mode == "emit" || square;
    bool fast = mode == "fast" || square;
    assert(mode.empty() || emit || fast);
    assert(square || intercept < step);
    u128 constant = square ? (intercept + 1) % step : intercept;
    assert(step > 0 && record >= 4 && record <= 1000000 && prime_cap <= 30000);
    std::vector<Filter> filters;
    for (unsigned q : {32, 27, 25, 49, 11, 13}) {
        if (std::gcd(q, static_cast<unsigned>(step % q)) == 1) continue;
        auto f = power_filter(step, constant, q, record);
        if (square) {
            auto old = f.passes;
            f.count = 0;
            u128 c = (static_cast<u128>(intercept) + 1 - constant) / step;
            for (unsigned t = 0; t < q; ++t) {
                unsigned index = (step % q * t*t + 2*t + c % q) % q;
                f.count += f.passes[t] = old[index];
            }
        }
        filters.push_back(std::move(f));
    }
    unsigned max_k = std::min<size_t>(2 * record - 3, 4 * divisors(step, record).size() - 3);
    std::vector<std::vector<unsigned>> base(max_k + 1);
    for (unsigned k = 1; k <= max_k; ++k)
        base[k] = divisors(gcd128(step, constant >= k ? constant - k : k - constant), record);
    for (unsigned k = 1; k < base.size(); ++k) {
        if (2 * base[k].size() > k + 2) {
            std::cout << "entire progression fails at cutoff " << record << " shift " << k << '\n';
            return 0;
        }
    }
    for (unsigned p = 2; p <= (square ? prime_cap : std::min(prime_cap, record)); ++p) {
        bool prime = true;
        for (unsigned d = 2; d * d <= p; ++d)
            if (p % d == 0) { prime = false; break; }
        if (prime && step % p != 0) {
            auto f = prime_filter(step, constant, p, record, base);
            if (square) {
                auto old = f.passes;
                unsigned inv = inverse(step % p, p);
                std::vector<bool> compulsory(p);
                for (unsigned k : {1,2,3,4,5,6,8,9,10,12,16,18,20,24}) compulsory[k % p] = true;
                f.count = 0;
                for (unsigned t = 0; t < p; ++t) {
                    unsigned root = (step % p * t + 1) % p;
                    unsigned m = (root*root + intercept % p) % p;
                    unsigned index = (m + p - constant % p) * inv % p;
                    f.count += f.passes[t] = root && !compulsory[m] && old[index];
                }
            }
            filters.push_back(std::move(f));
        }
    }
    std::sort(filters.begin(), filters.end(), [](const Filter &a, const Filter &b) {
        return a.count * b.period < b.count * a.period;
    });
    // For an index interval starting beyond 2^64, translate residues once.
    for (Filter &f : filters) {
        auto saved = f.passes;
        unsigned shift = start % f.period;
        for (unsigned r = 0; r < f.period; ++r)
            f.passes[r] = saved[(r + shift) % f.period];
    }
    Wheel first_wheel = combine(filters);
    u64 passed_filters = 0, passed_short = 0, passed_middle = 0;
    std::vector<std::pair<u64, Hit>> candidates;
    auto visit = [&](u64 offset) {
            for (const Filter &f : filters)
                if (!f.passes[offset % f.period]) return;
            ++passed_filters;
            u128 n = (start + offset) * step + intercept;
            u128 root = 0;
            if (square) {
                root = (start + offset) * step + 1;
                assert(root <= std::numeric_limits<u64>::max());
                n = root*root + intercept;
                assert(n >= root*root);
            }
            if (prefix(n, std::min(record, 251u), 80).d) return;
            ++passed_short;
            if (prefix(n, record, 80).d) return;
            ++passed_middle;
            if (emit) {
                if (!prefix(n, record, 2 * record - 3).d) {
                    std::cout << "pass " << decimal(n);
                    if (square) std::cout << ' ' << decimal(root);
                    std::cout << '\n';
                }
                return;
            }
            Hit hit = first(n, record);
            if (hit.d > record) {
                if (fast) { candidates.emplace_back(offset, hit); return; }
                record = hit.d;
                std::cout << decimal(n) << ' ' << hit.d << ' ' << hit.k << std::endl;
            }
    };
    if (fast) {
        Wheel second_wheel = combine(filters);
        std::cout << "second wheel " << second_wheel.period << " residues " << second_wheel.residues.size() << std::endl;
        two_wheels(first_wheel, std::move(second_wheel), length, visit);
        std::sort(candidates.begin(), candidates.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
        for (auto [off, hit] : candidates) {
            if (hit.d <= record) continue;
            record = hit.d;
            std::cout << decimal((start + off) * step + intercept) << ' ' << hit.d << ' ' << hit.k << '\n';
        }
    } else {
        for (u64 block = 0; block < length; block += first_wheel.period) {
            for (unsigned r : first_wheel.residues) {
                if (block + r >= length) break;
                visit(block + r);
            }
        }
    }
    std::cout << "step " << decimal(step) << " intercept " << decimal(intercept) << " start " << decimal(start) << " count " << length
              << " initial " << initial << " maximum " << record << " wheel " << first_wheel.period
              << " residues " << first_wheel.residues.size() << " filters " << passed_filters
              << " short " << passed_short << " middle " << passed_middle << '\n';
}
