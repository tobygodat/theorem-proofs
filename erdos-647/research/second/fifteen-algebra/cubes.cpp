#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using U = std::uint64_t;
using U128 = unsigned __int128;
constexpr unsigned M = 360360;
constexpr unsigned W = 17*19*23*29*31;
constexpr std::array<unsigned,6> shifts{7,14,15,30,21,42};

unsigned tau(unsigned x) {
    unsigned result=0;
    for (unsigned d=1; d*d<=x; ++d) if (x%d==0) result+=(d*d==x?1:2);
    return result;
}

U cube_mod(U q, U p) {
    return (q%p)*(q%p)%p*(q%p)%p;
}

int main(int argc,char** argv) {
    U limit=argc==2 ? std::strtoull(argv[1],nullptr,10) : 10000000000000ULL;
    if (!limit || limit>1000000000000000ULL) return 2;
    std::vector<unsigned> primes, labels;
    for (unsigned p=17; p<1000; ++p) if (tau(p)==2) primes.push_back(p);
    for (unsigned k=1; k<4*tau(M); ++k) if (4*tau(std::gcd(M,k))>k+2) labels.push_back(k);
    const U128 lower=U128(100000000000ULL)*100000000000ULL;
    for (unsigned h : shifts) {
        U floor_q=1, top=100000000;
        while(floor_q<top) {
            U mid=(floor_q+top)/2;
            if (h*(U128(mid)*mid*mid+1)>lower) top=mid;
            else floor_q=mid+1;
        }
        unsigned period=M/h;
        unsigned inv=1;
        while (U(inv)*period%W!=1) ++inv;
        std::vector<unsigned> roots;
        for (unsigned t=0;t<period;++t) if ((cube_mod(t,period)+1)%period==0) roots.push_back(t);
        std::vector<std::vector<unsigned char>> bad;
        std::vector<unsigned char> wheel(W,1);
        for (unsigned p:primes) {
            std::vector<unsigned char> block(p);
            for (unsigned t=0;t<p;++t) {
                unsigned res=h*(cube_mod(t,p)+1)%p;
                block[t]=(t==0);
                for (unsigned k:labels) if (res==k%p) block[t]=1;
                if (W%p==0 && block[t]) for (unsigned i=t;i<W;i+=p) wheel[i]=0;
            }
            bad.push_back(block);
        }
        std::vector<unsigned> allowed;
        for (unsigned i=0;i<W;++i) if(wheel[i]) allowed.push_back(i);
        U tested=0, survivors=0, total=0;
        U step=U(period)*W;
        for (unsigned r: roots) {
            if (r<=limit) total+=(limit-r)/period+1;
            if (r<floor_q) total-=(floor_q-1-r)/period+1;
            for (unsigned a:allowed) {
                U t=U((a+W-r%W)%W)*inv%W;
                U q=r+U(period)*t;
                if (q<floor_q) q+=((floor_q-q+step-1)/step)*step;
                for (;q<=limit;q+=step) {
                    ++tested;
                    bool rejected=false;
                    for (std::size_t j=5;j<primes.size();++j) if (bad[j][q%primes[j]]) {rejected=true;break;}
                    if (!rejected) {++survivors;std::cout<<h<<' '<<q<<'\n';}
                }
            }
        }
        std::cerr<<h<<" roots "<<roots.size()<<" roots in range "<<total<<" wheel kept "<<tested<<" trial candidates "<<survivors<<'\n';
    }
}
