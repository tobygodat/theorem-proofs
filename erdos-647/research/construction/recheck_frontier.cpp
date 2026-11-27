// Independent replay: a different CRT wheel, bytewise progression crossing,
// and only Fermat witnesses of compositeness after trial division.
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>
#include <gmp.h>

using U=uint64_t;
using Big=__uint128_t;
constexpr int K[]={1,2,3,4,5,6,8,9,10,12,18,20,24};
constexpr Big origin=Big(100000000000ULL)*100000000000ULL;
constexpr int segment=65536, limit=401;

struct Strike {
    int p, inv;
    std::array<int,13> next;
};

int main(int argc,char** argv) {
    if (argc!=3 && argc!=5) {
        std::cerr<<"usage: recheck_frontier SHARD PARTS [OFFSET WIDTH]\n";
        return 2;
    }
    int shard=std::stoi(argv[1]),parts=std::stoi(argv[2]);
    if (shard<0 || shard>=parts) return 2;
    U offset=0, width=1000000000000000000ULL;
    if (argc==5) {
        auto integer=[](std::string_view s,U& value) {
            const char* end=s.data()+s.size();
            auto result=std::from_chars(s.data(),end,value);
            return result.ec==std::errc{} && result.ptr==end;
        };
        if (!integer(argv[3],offset) || !integer(argv[4],width) || width==0) return 2;
        std::cout<<"offset "<<offset<<" width "<<width<<"\n";
    }
    const Big low=origin+offset+1, high=low-1+width;
    std::vector<U> residues{0};
    U M=360360;
    for (int p:{17,19,23,29,31}) {
        std::vector<U> more;
        for (U r:residues) for (int a=0;a<p;++a) {
            U x=r+M*a;
            bool banned=false;
            for (int k:K) if (x%p==k%p) { banned=true; break; }
            if (!banned) more.push_back(x);
        }
        residues.swap(more);
        M*=p;
    }
    assert(residues.size()==152064);
    std::vector<Strike> strikes;
    for (int p=37;p<=limit;++p) {
        bool prime=true;
        for (int f=2;f*f<=p;++f) if (p%f==0) { prime=false; break; }
        if (!prime) continue;
        int inv=1;
        while ((M%p)*inv%p!=1) ++inv;
        strikes.push_back({p,inv,{}});
    }
    std::array<uint8_t,segment> alive;
    U total=0,rough=0,full=0,classes=0;
    mpz_t q,e,value,two;
    mpz_inits(q,e,value,two,nullptr);
    mpz_set_ui(two,2);
    for (size_t row=shard;row<residues.size();row+=parts) {
        U r=residues[row], t0=(low-r+M-1)/M, stop=(high-r)/M+1;
        Big first=Big(M)*t0+r;
        ++classes;
        total+=stop-t0;
        for (auto& s:strikes) {
            int z=first%s.p;
            for (int i=0;i<13;++i)
                s.next[i]=((s.p+K[i]-z)*s.inv)%s.p;
        }
        for (U start=t0;start<stop;start+=segment) {
            int len=std::min<U>(segment,stop-start);
            std::fill_n(alive.begin(),len,1);
            for (auto& s:strikes) for (auto& off:s.next) {
                int j=off;
                for (;j<len;j+=s.p) alive[j]=0;
                off=j-len;
            }
            for (int j=0;j<len;++j) if (alive[j]) {
                Big n=Big(M)*(start+j)+r;
                ++rough;
                bool possible=true;
                for (int k:K) {
                    Big c=n-k;
                    int tau=1;
                    for (int p:{2,3,5}) if (k%p==0) {
                        int a=0;
                        while (c%p==0) { c/=p; ++a; }
                        tau*=a+1;
                    }
                    if (2*tau>k+2) { possible=false; break; }
                    U limbs[2]={U(c),U(c>>64)};
                    mpz_import(q,2,-1,sizeof(U),0,0,limbs);
                    mpz_sub_ui(e,q,1);
                    mpz_powm(value,two,e,q);
                    if (mpz_cmp_ui(value,1)!=0) { possible=false; break; }
                }
                if (possible) {
                    ++full;
                    U limbs[2]={U(n),U(n>>64)};
                    mpz_import(q,2,-1,sizeof(U),0,0,limbs);
                    gmp_printf("survivor %Zd\n",q);
                }
            }
        }
    }
    mpz_clears(q,e,value,two,nullptr);
    std::cout<<"classes "<<classes<<" multipliers "<<total<<" survive_trial "<<rough<<" survive_fermat "<<full<<"\n";
}
