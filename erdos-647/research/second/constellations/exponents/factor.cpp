#include <gmpxx.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
using Z=mpz_class;
std::vector<unsigned> sieve(unsigned n){std::vector<bool> mark(n+1);std::vector<unsigned> out;for(unsigned p=2;p<=n;++p)if(!mark[p]){out.push_back(p);if(p<=n/p)for(unsigned i=p*p;i<=n;i+=p)mark[i]=true;}return out;}
Z pm1(const Z& n,const std::vector<unsigned>&p,unsigned bound,unsigned seed){
    Z x=seed,g=1;unsigned count=0;
    for(unsigned q:p){if(q>bound)break;unsigned e=q;while(e<=bound/q)e*=q;
        mpz_powm_ui(x.get_mpz_t(),x.get_mpz_t(),e,n.get_mpz_t());
        if(++count%32==0 || count==1){Z v=x-1;mpz_gcd(g.get_mpz_t(),v.get_mpz_t(),n.get_mpz_t());if(g>1)return g;}}
    Z v=x-1;mpz_gcd(g.get_mpz_t(),v.get_mpz_t(),n.get_mpz_t());return g;
}
Z rho(const Z& n,unsigned c,unsigned limit){
    Z x=c+3,y=x,q=1,g=1,delta;unsigned run=1,used=0;
    auto step=[&](Z& a){a*=a;a+=c;mpz_mod(a.get_mpz_t(),a.get_mpz_t(),n.get_mpz_t());};
    while(g==1 && used<limit){x=y;for(unsigned z=0;z<run;++z)step(y);used+=run;
        for(unsigned k=0;k<run && g==1;k+=64){q=1;unsigned block=std::min(64U,run-k);
            for(unsigned j=0;j<block;++j){step(y);delta=x-y;q*=delta;mpz_mod(q.get_mpz_t(),q.get_mpz_t(),n.get_mpz_t());}
            used+=block;mpz_gcd(g.get_mpz_t(),q.get_mpz_t(),n.get_mpz_t());}run*=2;
    }return g;
}
void split(const Z& n,const std::vector<unsigned>& primes,std::vector<Z>& out){
    if(mpz_probab_prime_p(n.get_mpz_t(),12)>0){out.push_back(n);return;}
    Z f=1;
    for(unsigned b:{10000U,120000U,600000U}){f=pm1(n,primes,b,2);if(f>1&&f<n)break;}
    for(unsigned c=1;(f<=1||f>=n)&&c<=3;++c)f=rho(n,c,200000);
    if(f<=1||f>=n){out.push_back(n);return;}
    split(f,primes,out);split(n/f,primes,out);
}
int main(){std::ifstream in("factor-input.txt");unsigned h,i;Z n;auto p=sieve(600000);
    while(in>>h>>i>>n){std::vector<Z> fs;split(n,p,fs);std::cout<<h<<' '<<i;for(const auto& f:fs)std::cout<<' '<<f;std::cout<<std::endl;}return 0;}
