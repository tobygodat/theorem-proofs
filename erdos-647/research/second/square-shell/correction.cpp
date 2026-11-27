#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using U = std::uint64_t;
using Big = unsigned __int128;
constexpr U M = 360360;

Big power(U x, unsigned e) {
    Big result = 1;
    for (unsigned j = 0; j < e; ++j) result *= x;
    return result;
}

U root(Big x, unsigned e, U hi) {
    U lo = 0;
    while (lo < hi) {
        U mid = lo + (hi-lo+1)/2;
        if (power(mid,e) <= x) lo = mid;
        else hi = mid-1;
    }
    return lo;
}

struct Factors {
    std::array<U,16> prime{};
    std::array<unsigned,16> exponent{};
    unsigned size = 0;
    bool squarefree() const {
        for (unsigned i=0; i<size; ++i) if (exponent[i]!=1) return false;
        return true;
    }
    void append(U p, unsigned e) {
        if (size == prime.size()) std::abort();
        prime[size] = p;
        exponent[size++] = e;
    }
};

class FactorTable {
    U limit;
    std::vector<std::uint16_t> least;
    std::vector<unsigned> trials;
public:
    explicit FactorTable(U bound) : limit(bound), least(bound/2+1) {
        for (U p=3; p*p<=bound; p+=2) if (!least[p/2])
            for (U m=p*p; m<=bound; m+=2*p) if (!least[m/2]) least[m/2]=p;
        for (unsigned p=3; p<=100000; p+=2) if (!least[p/2]) trials.push_back(p);
    }
    Factors factor(U n) const {
        Factors f;
        auto remove = [&](U p) {
            unsigned e = 0;
            do { n/=p; ++e; } while (n%p==0);
            f.append(p,e);
        };
        if (n%2==0) remove(2);
        if (n>limit) for (U p : trials) {
            if (p*p>n || n<=limit) break;
            if (n%p==0) remove(p);
        }
        while (1<n && n<=limit && least[n/2]) remove(least[n/2]);
        if (n>1) f.append(n,1);
        return f;
    }
};

int main(int argc, char** argv) {
    unsigned exponent = argc==2 ? std::atoi(argv[1]) : 30;
    if (exponent < 6 || exponent > 30) return 2;
    const Big bound = power(10,exponent);
    const U max_a = root(bound,3,10000000000ULL);
    const FactorTable table(std::min<U>(max_a,50000000)<100000 ? 100000 :
                            std::min<U>(max_a,50000000));
    U parameters=0, modular=0;
    for (U b=1; power(b,8)<=bound; b+=2) {
        const Factors bf = table.factor(b);
        if (!bf.squarefree()) continue;
        Big b8 = power(b,8);
        U bmod = b8%M;
        U cap = root(bound/b8,3,max_a);
        auto inspect = [&](U a) {
            if (((a%3==0 || b%3==0) ? 1u : 0u) != bf.size%2) return;
            if (power(a,3)*b8 < 1024) return;
            ++parameters;
            Factors af = table.factor(a);
            U tau=1;
            auto multiply = [&](U factor) {
                if (tau > UINT64_MAX/factor) std::abort();
                tau *= factor;
            };
            for (unsigned i=0; i<af.size; ++i)
                multiply(6*af.exponent[i] + (b%af.prime[i]==0 ? 17 : 1));
            for (unsigned i=0; i<bf.size; ++i) if (a%bf.prime[i]) multiply(17);
            U dmod = U(power(a%M,3)%M)*bmod%M;
            if ((dmod*dmod+tau%M+M-2)%M) return;
            ++modular;
            std::cout << a << ' ' << b << ' ' << tau << '\n';
        };
        if (b%7==2 || b%7==5) {
            for (U a=1; a<=cap; a+=2) inspect(a);
        } else {
            // Outside the primes of b, a singleton exponent forces 7|tau.
            std::vector<U> divisors{1};
            for (unsigned i=0; i<bf.size; ++i) {
                auto count=divisors.size();
                for (std::size_t j=0; j<count; ++j) divisors.push_back(divisors[j]*bf.prime[i]);
            }
            for (U z : divisors) for (U y=1; power(y,3)*z<=cap; y+=2) {
                if (std::gcd(y,z)!=1 || !table.factor(y).squarefree()) continue;
                U base = U(power(y,3))*z;
                for (U x=1; x*x<=cap/base; x+=2) {
                    if (std::gcd(x,z)==1) inspect(x*x*base);
                }
            }
        }
    }
    std::cerr << "1024 <= D <= 10^" << exponent << ", odd parameters after 3 and 7 restrictions "
              << parameters << ", n divisible by 360360 " << modular << '\n';
}
