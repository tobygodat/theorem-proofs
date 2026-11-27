#define main rect_main
#include "scan.cpp"
#undef main

std::string decimal(Wide k) {
    std::string digits;
    do { digits.push_back('0'+k%10); k/=10; } while (k);
    std::reverse(digits.begin(),digits.end());
    return digits;
}
int main() {
    constexpr unsigned t=55440, h=4000, pbits=20;
    Search s(t,400000,h,35,24);
    unsigned a,b;
    while (std::cin>>a>>b) {
        U A=a+3,B=b+2;
        unsigned minA=A+(a<9?t:0),minB=B+(b<6?t:0);
        if (s.test(a,b,minA,minB,false).kind!='-') return 1;
        std::cout<<a<<' '<<b;
        for (unsigned k=1;k<=h;++k) s.ordinary[k]=(1+std::min(s.t2[k],minA))*(1+std::min(s.t3[k],minB));
        for (unsigned j=0;j<s.local.size();++j) {
            const auto &f=s.local[j]; unsigned extra=c%f.p==0;
            unsigned m=f.mod*(extra?f.p:1),v=U(c)*s.endpoint[j]%m;
            for (unsigned k=v%f.p?v%f.p:f.p;k<=h;k+=f.p) {
                unsigned d=v>=k%m ? v-k%m : k%m-v;
                s.ordinary[k]*=truncatedVal(d,f.p,f.e+extra)+1;
            }
        }
        for (unsigned k=1;k<=h;++k) if (4*s.ordinary[k]>k+2) std::cout<<' '<<k;
        for (unsigned i=0;i<s.shifts.size();++i) {
            auto z=s.shifts[i];if (z.r>minA || z.s>minB) continue;
            unsigned g=std::gcd(std::gcd(t,unsigned((A+t-z.r%t)%t)),unsigned((B+t-z.s%t)%t));
            for (auto [d,td]:s.sub.at(g)) {
                unsigned size=z.kbits+2*(s.dbits[i]+pbits);
                if (U(d)*(size+3)+std::max(z.r,z.s)>box) continue;
                unsigned extra=0;
                if (U(d)*(2*size+8)+std::max(z.r,z.s)<=box) {
                    const auto &all=s.splitCount.at(d);
                    if ((t/d)%2) extra=*std::min_element(all.begin(),all.end());
                    else extra=all[((A+2*t-z.r)/d%2)+2*((B+2*t-z.s)/d%2)];
                }
                if (td+extra+1>=128 || Wide(s.fixedTau[i])>((z.k+2)>>(td+extra+1))) {
                    std::cout<<' '<<decimal(z.k);break;
                }
            }
        }
        std::cout<<'\n';
    }
}
