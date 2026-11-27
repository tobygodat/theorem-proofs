#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using u64 = uint64_t;
using u128 = __uint128_t;
constexpr std::array<int,13> shifts{1,2,3,4,5,6,8,9,10,12,18,20,24};

std::string decimal(u128 x) {
    std::string s;
    do { s.push_back('0' + x % 10); x /= 10; } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}

u128 read_decimal(const std::string& text) {
    u128 n=0;
    for (char c:text) {
        if (c<'0' || c>'9' || n>(~u128(0)-(c-'0'))/10) throw std::invalid_argument("bad decimal");
        n=10*n+(c-'0');
    }
    return n;
}

std::vector<int> primes_to(int limit) {
    std::vector<bool> composite(limit+1);
    std::vector<int> primes;
    for (int p=2; p<=limit; ++p) if (!composite[p]) {
        primes.push_back(p);
        if (p<=limit/p) for (int j=p*p; j<=limit; j+=p) composite[j]=true;
    }
    return primes;
}

int inverse(int a, int p) {
    int x=1, e=p-2;
    while (e) {
        if (e&1) x=int64_t(x)*a%p;
        a=int64_t(a)*a%p;
        e>>=1;
    }
    return x;
}

struct PrimeMask {
    int prime, inv_modulus, inv_word;
    std::vector<u64> words;
};

struct Sieve {
    const int B, forms, cutoff, branch, emit;
    const std::vector<int> primes;
    u128 modulus=64*9*5;
    std::vector<PrimeMask> masks;
    std::array<u64,14> passed{};
    mpz_t z;

    Sieve(int b, int f, int c, int r, int extra, int output_forms):
        B(b), forms(f), cutoff(c), branch(r), emit(output_forms), primes(primes_to(c)) {
        if (B<13 || B>67 || cutoff<B || cutoff>65536 || forms<1 || forms>13 || emit<1 || emit>forms ||
            (branch!=0 && branch!=56 && branch!=-1) || (extra!=1 && extra!=7) ||
            (branch==-1 && (B!=23 || extra!=1)))
            throw std::invalid_argument("unsupported sieve configuration");
        for (int p:primes) if (p>2 && p<=B) modulus*=p;
        modulus*=extra;
        if (branch==-1) modulus=u128(64)*243*125*7*11*13*17*19*23;
        for (int p:primes) if (p>B) {
            int inv=inverse(modulus%p,p);
            PrimeMask mask{p,inv,inverse(64%p,p),std::vector<u64>(p)};
            std::vector<int> allowed(p,1);
            for (int i=0;i<forms;++i) allowed[int64_t(shifts[i])*inv%p]=0;
            // The mask for 64 consecutive t repeats every p words.
            for (int j=0,t=0;j<p;++j) for (int bit=0;bit<64;++bit) {
                mask.words[j]|=u64(allowed[t])<<bit;
                if (++t==p) t=0;
            }
            masks.push_back(std::move(mask));
        }
        mpz_init(z);
    }

    ~Sieve() { mpz_clear(z); }

    int divisor(int k) const {
        if (branch==56 && k==8) return 16;
        if (branch==56 && k==24) return 96;
        return k;
    }

    void scan(u128 residue, u64 start, u64 count) {
        bool residue_ok=branch==-1 ? residue%360360==0 : residue%64==branch && residue%675==0;
        if (residue>=modulus || !residue_ok || !count ||
            start>std::numeric_limits<u64>::max()-count ||
            (~u128(0)-residue)/modulus < start+count-1)
            throw std::invalid_argument("invalid progression or overflow");
        if (modulus*start+residue <= (branch==-1 ? std::max(u128(62520),u128(162)*cutoff+24) : u128(96)*cutoff+24))
            throw std::invalid_argument("range is too low for sieve");
        std::array<int,13> denoms{};
        for (int i=0;i<forms;++i) {
            const int k=shifts[i];
            int d=divisor(k);
            if (branch==-1) {
                u64 x=static_cast<u64>(modulus+residue-k);
                int smooth_tau=1;
                d=1;
                for (int p:{2,3,5}) if (k%p==0) {
                    int a=0;
                    while (x%p==0) { x/=p; ++a; }
                    smooth_tau*=a+1;
                    if (2*smooth_tau>k+2) throw std::invalid_argument("profile exceeds divisor budget");
                    for (int e=0;e<a;++e) d*=p;
                }
            }
            denoms[i]=d;
            if ((modulus+residue-k)%d!=0 || modulus%d!=0)
                throw std::logic_error("the form is not integral");
            for (int p:primes) {
                if (p>B) break;
                if ((modulus/d)%p!=0 || ((modulus+residue-k)/d)%p==0)
                    throw std::invalid_argument("form may have a small fixed prime divisor");
            }
        }
        constexpr int block_words=4096;
        std::vector<u64> words(block_words);
        std::vector<int> phase;
        for (const auto& mask:masks) {
            int p=mask.prime;
            u64 shift=(residue%p*mask.inv_modulus+start%p)%p;
            phase.push_back(shift*mask.inv_word%p);
        }
        u64 nw=1+(count-1)/64;
        for (u64 j=0;j<nw;j+=block_words) {
            int len=std::min<u64>(block_words,nw-j);
            std::fill_n(words.data(),len,~u64(0));
            for (size_t pi=0;pi<masks.size();++pi) {
                const auto& mask=masks[pi];
                int p=mask.prime, at=phase[pi], used=0;
                while (used<len) {
                    int step=std::min(p-at,len-used);
                    for (int i=0;i<step;++i) words[used+i]&=mask.words[at+i];
                    used+=step;
                    at+=step;
                    if (at==p) at=0;
                }
                phase[pi]=at;
            }
            if (j+len==nw && count%64) words[len-1]&=(u64(1)<<(count%64))-1;
            for (int w=0;w<len;++w) for (u64 alive=words[w];alive;alive&=alive-1) {
                u64 t=start+64*(j+w)+__builtin_ctzll(alive);
                u128 n=modulus*t+residue;
                ++passed[0];
                int i=0;
                for (;i<forms;++i) {
                    int k=shifts[i];
                    u128 q=(n-k)/denoms[i];
                    std::array<u64,2> limbs{u64(q),u64(q>>64)};
                    mpz_import(z,2,-1,sizeof(u64),0,0,limbs.data());
                    if (mpz_probab_prime_p(z,1)==0) break;
                    ++passed[i+1];
                }
                if (i>=emit) {
                    std::cout<<decimal(n)<<" "<<t;
                    if (emit!=forms) std::cout<<" "<<i;
                    std::cout<<"\n"<<std::flush;
                }
            }
        }
    }

    void report() const {
        std::cerr<<"survivors_of_sieve_and_each_form";
        for (int i=0;i<=forms;++i) std::cerr<<" "<<passed[i];
        std::cerr<<"\n";
    }
};

int main(int argc,char** argv) {
    if (argc!=7 && (argc!=8 || std::string(argv[1])!="--batch")) {
        std::cerr<<"usage: search B start count active_forms sieve_bound branch(56|0)\n"
                 <<"   or: search --batch B active_forms sieve_bound branch(56|0|-1) extra_factor(1|7) [emit_after], stdin rows: residue start count\n";
        return 2;
    }
    if (std::string(argv[1])=="--batch") {
        Sieve engine(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),std::stoi(argv[argc==8 ? 7 : 3]));
        std::string residue;
        u64 start=0,count=0,classes=0,tested=0;
        while (std::cin>>residue>>start>>count) {
            engine.scan(read_decimal(residue),start,count);
            ++classes;
            tested+=count;
        }
        if (!std::cin.eof() || !classes) throw std::invalid_argument("invalid or empty class list");
        std::cerr<<"classes "<<classes<<" multipliers "<<tested<<" modulus "<<decimal(engine.modulus)<<"\n";
        engine.report();
        return 0;
    }
    Sieve engine(std::stoi(argv[1]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),1,std::stoi(argv[4]));
    if (engine.branch==-1) throw std::invalid_argument("general profiles require --batch");
    u64 start=std::stoull(argv[2]),count=std::stoull(argv[3]);
    u128 residue=0;
    while (residue%64!=engine.branch) residue+=engine.modulus/64;
    engine.scan(residue,start,count);
    std::cerr<<"base "<<engine.B<<" modulus "<<decimal(engine.modulus)<<" residue "<<decimal(residue)<<" t ["<<start<<","<<start+count<<") n ["<<decimal(engine.modulus*start+residue)<<","<<decimal(engine.modulus*(start+count-1)+residue)<<"] forms "<<engine.forms<<" primes_through "<<engine.cutoff<<" branch "<<engine.branch<<"\n";
    engine.report();
}
