#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using U = std::uint64_t;
using Wide = unsigned __int128;
constexpr U cap = U(1) << 60;
constexpr unsigned box = 1000000;
constexpr unsigned c = 5005;

int bits(Wide x) {
    int n = 0;
    while (x) { x >>= 1; ++n; }
    return n;
}

U power(U x, U e, U m) {
    U y = 1;
    while (e) {
        if (e & 1) y = y*x % m;
        x = x*x % m;
        e >>= 1;
    }
    return y;
}

std::vector<unsigned> primes(unsigned limit) {
    std::vector<bool> composite(limit+1);
    std::vector<unsigned> out;
    for (unsigned p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        out.push_back(p);
        if (p <= limit/p)
            for (unsigned m = p*p; m <= limit; m += p) composite[m] = true;
    }
    return out;
}

std::vector<unsigned> divisors(unsigned n) {
    std::vector<unsigned> out;
    for (unsigned i = 1; i <= n/i; ++i) {
        if (n%i) continue;
        out.push_back(i);
        if (i != n/i) out.push_back(n/i);
    }
    std::sort(out.begin(), out.end());
    return out;
}

unsigned val(unsigned x, unsigned p) {
    unsigned e = 0;
    while (x && x%p == 0) { ++e; x /= p; }
    return e;
}

unsigned truncatedVal(unsigned x, unsigned p, unsigned bound) {
    return x ? std::min(val(x,p),bound) : bound;
}

struct Shift { unsigned r, s; Wide k; unsigned kbits; };
struct Hit { unsigned index, value; };
struct Local {
    unsigned p, e, mod, bitp;
    std::vector<unsigned> twos, threes;
    std::unordered_map<unsigned,std::vector<Hit>> roots;
};

std::vector<unsigned> cycle(unsigned base, unsigned mod) {
    std::vector<unsigned> out;
    U x = 1;
    do { out.push_back(x); x = x*base % mod; } while (x != 1);
    return out;
}

struct Certificate { char kind; unsigned index, d; };

class Search {
public:
    unsigned t, primeLimit, h, maxr, maxs;
    std::vector<Shift> shifts;
    std::vector<Local> local;
    std::map<unsigned, std::vector<std::pair<unsigned,unsigned>>> sub;
    std::map<unsigned, std::array<unsigned,4>> splitCount;
    std::vector<unsigned> t2, t3, ordinary, endpoint, dbits;
    std::vector<U> fixedTau;

    Search(unsigned period, unsigned pmax, unsigned window, unsigned rmax, unsigned smax):
        t(period), primeLimit(pmax), h(window), maxr(rmax), maxs(smax), t2(h+1), t3(h+1), ordinary(h+1) {
        if (!t || !h || !pmax || rmax > 50 || smax > 36 || h > 30000 || pmax > 2000000 ||
            U(bits(pmax))*(h+1)+1 >= box) throw std::invalid_argument("range");
        for (unsigned k=1; k<=h; ++k) { t2[k]=val(k,2); t3[k]=val(k,3); }
        for (unsigned r=0; r<=maxr; ++r) {
            Wide k = Wide(c)<<r;
            for (unsigned s=0; s<=maxs; ++s, k*=3) shifts.push_back({r,s,k,unsigned(bits(k))});
        }
        fixedTau.resize(shifts.size()); dbits.resize(shifts.size());
        for (unsigned g : divisors(t)) {
            auto factors=divisors(g);
            std::array<unsigned,4> split{};
            for (unsigned d : factors) {
                sub[g].emplace_back(d,divisors(d).size());
                split[0]+=d%2==1;
                split[1]+=d%8==4;
                split[2]+=d%12==6;
                split[3]+=d%24==12;
            }
            splitCount[g]=split;
        }
        for (unsigned p : primes(pmax)) {
            if (p<5) continue;
            U m=1; unsigned e=0;
            while (m*p <= 2000000 && power(2,t,m*p)==1 && power(3,t,m*p)==1) { m*=p; ++e; }
            if (!e && c%p) continue;
            Local f{p,e,unsigned(m),unsigned(bits(p)),{},{},{}};
            if (e) {
                f.twos=cycle(2,m); f.threes=cycle(3,m);
                for (unsigned i=0; i<shifts.size(); ++i) {
                    const auto &z=shifts[i];
                    unsigned v=U(f.twos[z.r%f.twos.size()])*f.threes[z.s%f.threes.size()]%m;
                    f.roots[v%p].push_back({i,v});
                }
            }
            local.push_back(std::move(f));
        }
        endpoint.resize(local.size());
    }

    unsigned shortFailure(unsigned minA,unsigned minB) {
        for (unsigned k=1; k<=h; ++k) ordinary[k]=(std::min(t2[k],minA)+1)*(std::min(t3[k],minB)+1);
        for (unsigned j=0; j<local.size(); ++j) {
            const auto &f=local[j];
            const unsigned extra=c%f.p==0;
            const unsigned m=f.mod*(extra ? f.p : 1);
            const unsigned v=U(c)*endpoint[j]%m;
            unsigned first=v%f.p;
            for (unsigned k=first?first:f.p; k<=h; k+=f.p) {
                unsigned dif=v>=k%m ? v-k%m : k%m-v;
                ordinary[k]*=truncatedVal(dif,f.p,f.e+extra)+1;
                if (2*ordinary[k]>k+2) return k;
            }
        }
        return 0;
    }

    Certificate test(unsigned a, unsigned b, unsigned minA, unsigned minB, bool withOrdinary, bool ordinaryFirst=false) {
        const U A=U(a)+3, B=U(b)+2;
        for (unsigned j=0; j<local.size(); ++j) {
            const auto &f=local[j];
            endpoint[j]=f.e ? U(f.twos[A%f.twos.size()])*f.threes[B%f.threes.size()]%f.mod : 0;
        }
        if (withOrdinary && ordinaryFirst) {
            unsigned k=shortFailure(minA,minB);
            if (k) return {'O',k,0};
        }
        for (unsigned i=0; i<shifts.size(); ++i) {
            fixedTau[i]=16*(shifts[i].r+1)*(shifts[i].s+1);
            dbits[i]=0;
        }
        for (unsigned j=0; j<local.size(); ++j) {
            const auto &f=local[j];
            if (!f.e) continue;
            const auto it=f.roots.find(endpoint[j]%f.p);
            if (it==f.roots.end()) continue;
            for (auto hit : it->second) {
                const unsigned dif=endpoint[j]>=hit.value ? endpoint[j]-hit.value : hit.value-endpoint[j];
                unsigned e=truncatedVal(dif,f.p,f.e);
                U &m=fixedTau[hit.index];
                if (c%f.p==0) m=std::min(cap,(m/2)*(e+2));
                else m=std::min(cap,m*(e+1));
                dbits[hit.index]+=e*f.bitp;
            }
        }
        for (unsigned i=0; i<shifts.size(); ++i) {
            auto z=shifts[i];
            if (z.r>minA || z.s>minB) continue;
            unsigned g=std::gcd(std::gcd(t,unsigned((A+t-z.r%t)%t)),unsigned((B+t-z.s%t)%t));
            const auto &choices=sub.at(g);
            auto enough=[&](unsigned tau) {return tau>=128 || Wide(fixedTau[i])>((z.k+2)>>tau);};
            auto extras=[&](unsigned d) {
                const auto &all=splitCount.at(d);
                if ((t/d)%2==1) return *std::min_element(all.begin(),all.end());
                unsigned u=((A+2*U(t)-z.r)/(U(d)))%2, v=((B+2*U(t)-z.s)/(U(d)))%2;
                return all[u+2*v];
            };
            if (!enough(2*choices.back().second)) continue;
            for (auto [d,td] : choices) {
                if (U(d)*(z.kbits+2*dbits[i]+3)+std::max(z.r,z.s)>box) continue;
                if (enough(td)) return {'C',i,d};
                if (U(d)*(2*(z.kbits+2*dbits[i])+8)+std::max(z.r,z.s)<=box && enough(td+extras(d)))
                    return {'A',i,d};
            }
        }
        if (withOrdinary && !ordinaryFirst) {
            unsigned k=shortFailure(minA,minB);
            if (k) return {'O',k,0};
        }
        return {'-',0,0};
    }
};

int main(int argc,char **argv) {
    if (argc!=10) {
        std::cerr<<"scan prior-period period prime-limit ordinary-window max-r max-s cells survivors leaf-certificates\n";
        return 2;
    }
    unsigned old=std::stoul(argv[1]), period=std::stoul(argv[2]);
    if (!old || period%old) return 2;
    Search search(period,std::stoul(argv[3]),std::stoul(argv[4]),std::stoul(argv[5]),std::stoul(argv[6]));
    std::ifstream input(argv[7]); std::ofstream live(argv[8]), leaves(argv[9]);
    if (!input || !live || !leaves) return 2;
    U count=0,survive=0,cyclo=0,aurif=0,ordinary=0; unsigned i,j;
    std::map<unsigned,U> degrees;
    while (input>>i>>j) {
        for (unsigned a=i;a<period;a+=old) for (unsigned b=j;b<period;b+=old) {
            ++count;
            const unsigned minA=a+(a<9 ? period : 0)+3;
            const unsigned minB=b+(b<6 ? period : 0)+2;
            auto result=search.test(a,b,minA,minB,true);
            if (result.kind=='-') { ++survive; live<<a<<' '<<b<<'\n'; }
            if (result.kind=='O') { ++ordinary; leaves<<a<<' '<<b<<" O "<<result.index<<'\n'; }
            if (result.kind=='C' || result.kind=='A') {
                if (result.kind=='C') ++cyclo; else ++aurif; ++degrees[result.d]; auto z=search.shifts[result.index];
                leaves<<a<<' '<<b<<' '<<result.kind<<' '<<z.r<<' '<<z.s<<' '<<result.d<<'\n';
            }
        }
    }
    std::cerr<<"period "<<period<<" primes "<<search.local.size()<<" examined "<<count<<" cyclotomic "<<cyclo
             <<" aurifeuillean "<<aurif<<" ordinary "<<ordinary<<" live "<<survive<<'\n';
    for (auto [d,v]:degrees) std::cerr<<"degree "<<d<<' '<<v<<'\n';
    return 0;
}
