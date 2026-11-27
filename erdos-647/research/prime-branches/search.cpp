// Read rows M R start count. Sieve n=R+Mt on the lifted shift-20/120 branch.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using u64 = std::uint64_t;
using u128 = unsigned __int128;
using std::size_t;
constexpr std::array<int, 14> K{1,2,3,4,5,6,8,9,10,12,18,20,24,120};
constexpr std::array<int, 14> D{1,2,3,4,5,6,16,9,10,12,18,100,96,9600};

std::string decimal(u128 n) {
    std::string s;
    do { s.push_back(char('0' + n % 10)); n /= 10; } while (n);
    std::reverse(s.begin(), s.end());
    return s;
}

int inv(int a, int p) {
    int v = 1;
    for (int e = p - 2; e; e /= 2) {
        if (e & 1) v = v * a % p;
        a = a * a % p;
    }
    return v;
}

constexpr int words_per_block = 2048;

struct Mask {
    int p, inv_m, inv64;
    std::vector<u64> words;
};

class Sieve {
    const u64 m;
    const int count_forms, dense_cutoff, report_prefix;
    const bool fermat;
    std::vector<Mask> masks;
    std::vector<int> small;
    std::array<u64, 15> passed{};
    u64 survivors = 0, rows = 0, total = 0;
    mpz_t candidate, two, exponent, result;

    void test(u128 n) {
        ++survivors;
        int flags = 0, prefix = 0, failures = 0;
        for (int i = 0; i < 14; ++i) {
            u128 q = (n - K[i]) / D[i];
            const std::array<u64, 2> limbs{u64(q),u64(q >> 64)};
            mpz_import(candidate, limbs[1] ? 2 : 1, -1, sizeof(u64), 0, 0, limbs.data());
            bool passes;
            if (fermat) {
                mpz_sub_ui(exponent,candidate,1);
                mpz_powm(result,two,exponent,candidate);
                passes=mpz_cmp_ui(result,1)==0;
            } else {
                passes=mpz_probab_prime_p(candidate,0)!=0;
            }
            if (passes) {
                flags |= 1 << i;
                if (prefix == i) ++prefix;
            } else {
                ++failures;
                if (failures >= 2 && prefix < report_prefix) break;
            }
        }
        ++passed[prefix];
        if (prefix >= report_prefix || __builtin_popcount(unsigned(flags)) >= 12)
            std::cout << decimal(n) << ' ' << flags << '\n';
    }

public:
    Sieve(u64 mod, int cutoff, int forms, int dense, int emit, bool use_fermat): m(mod), count_forms(forms), dense_cutoff(dense), report_prefix(emit), fermat(use_fermat) {
        if (emit < 1 || emit > 13 || !m || cutoff < 41 || cutoff > 16000 || (forms != 13 && forms != 14))
            throw std::invalid_argument("bad modulus, cutoff or number of forms");
        std::vector<bool> composite(cutoff+1);
        for (int p=2; p<=cutoff; ++p) {
            if (composite[p]) continue;
            for (int j=p*p; j<=cutoff; j+=p) composite[j] = true;
            if (m % p == 0) {
                small.push_back(p);
                continue;
            }
            if (p < 17) throw std::invalid_argument("missing base prime");
            int inverse = inv(m % p,p);
            std::vector<int> good(p,1);
            for (int i=0; i<forms; ++i) good[K[i] * inverse % p] = 0;
            Mask mask{p,inverse,inv(64%p,p),std::vector<u64>(p)};
            int t=0;
            for (auto& word : mask.words) for (int b=0; b<64; ++b) {
                word |= u64(good[t]) << b;
                if (++t == p) t=0;
            }
            mask.words.resize(p + words_per_block);
            for (int j=p; j<p+words_per_block; ++j) mask.words[j] = mask.words[j-p];
            masks.push_back(std::move(mask));
        }
        mpz_inits(candidate,two,exponent,result,nullptr);
        mpz_set_ui(two,2);
    }

    ~Sieve() { mpz_clears(candidate,two,exponent,result,nullptr); }

    void scan(u64 r, u64 start, u64 count) {
        if (r >= m || !count || start > std::numeric_limits<u64>::max() - count)
            throw std::invalid_argument("bad CRT row");
        for (int i=0; i<14; ++i) {
            if (m % D[i] || (u128(m)+r-K[i]) % D[i]) throw std::invalid_argument("nonintegral form");
            for (auto p : small) {
                if ((m / D[i]) % p || ((u128(m)+r-K[i])/D[i]) % p == 0)
                    throw std::invalid_argument("unprotected form at modulus prime");
            }
        }
        if (u128(m)*start + r <= u128(9600)*16000 + 120) throw std::invalid_argument("sieve range too low");
        std::vector<const u64*> late;
        late.reserve(masks.size());
        std::array<u64, words_per_block> bag;
        std::vector<int> phases;
        for (const auto& mask : masks) {
            int p = mask.p;
            int shift = ((r%p)*mask.inv_m + start%p) % p;
            phases.push_back(shift * mask.inv64 % p);
        }
        const u64 words = 1 + (count-1)/64;
        for (u64 block=0; block<words; block+=words_per_block) {
            int len = std::min<u64>(words_per_block, words-block);
            std::fill_n(bag.data(), len, ~u64(0));
            late.clear();
            for (size_t j=0; j<masks.size(); ++j) {
                const auto& mask = masks[j];
                const u64* row = mask.words.data() + phases[j];
                if (mask.p <= dense_cutoff) {
                    for (int w=0; w<len; ++w) bag[w] &= row[w];
                } else {
                    late.push_back(row);
                }
                phases[j]=(phases[j]+len) % mask.p;
            }
            if (block+len == words && count%64) bag[len-1] &= (u64(1) << (count%64)) - 1;
            for (int w=0; w<len; ++w) {
                u64 bits = bag[w];
                size_t h=0;
                for (; bits && h+3<late.size(); h+=4)
                    bits &= late[h][w] & late[h+1][w] & late[h+2][w] & late[h+3][w];
                for (; bits && h<late.size(); ++h) bits &= late[h][w];
                for (; bits; bits&=bits-1) {
                    const u64 t=start + 64*(block+w) + __builtin_ctzll(bits);
                    test(u128(m)*t+r);
                }
            }
        }
        total+=count;
        ++rows;
    }

    void report() const {
        std::cerr << "rows " << rows << " indices " << total << " after_sieve " << survivors
                  << " sieve_forms " << count_forms << " oracle " << (fermat ? "fermat2" : "gmp")
                  << " counts_by_passing_prefix";
        for (u64 c : passed) std::cerr << ' ' << c;
        std::cerr << '\n';
    }
};

int main(int argc, char** argv) {
    if (argc<3 || argc>6) {
        std::cerr << "usage: search PRIME_CUTOFF NUMBER_OF_SIEVED_FORMS [DENSE_CUTOFF [REPORT_PREFIX [gmp|fermat]]] < rows\n";
        return 2;
    }
    u64 m,r,start,count;
    if (!(std::cin >> m >> r >> start >> count)) return 2;
    const u64 modulus=m;
    std::string oracle = argc == 6 ? argv[5] : "gmp";
    if (oracle != "gmp" && oracle != "fermat") throw std::invalid_argument("unknown test");
    Sieve sieve(m, std::stoi(argv[1]), std::stoi(argv[2]), argc >= 4 ? std::stoi(argv[3]) : 16000, argc >= 5 ? std::stoi(argv[4]) : 8, oracle == "fermat");
    do {
        if (m != modulus) throw std::invalid_argument("mixed moduli");
        sieve.scan(r,start,count);
    } while (std::cin >> m >> r >> start >> count);
    if (!std::cin.eof()) throw std::invalid_argument("malformed row");
    sieve.report();
}
