#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;using U=uint64_t;
bool issquare(U n){U a=sqrt((long double)n);while(a*a>n)--a;while((a+1)*(a+1)<=n)++a;return a*a==n;}
int main(int argc,char**argv){
    unsigned limit=argc==2?stoul(argv[1]):300000;
    unsigned top=28*limit;vector<unsigned> spf(top+1);
    for(unsigned p=2;p<=top;p++)if(!spf[p]){
        spf[p]=p;
        if(p<=top/p)for(unsigned i=p*p;i<=top;i+=p)if(!spf[i])spf[i]=p;
    }
    const array<unsigned,14>K{1,2,3,4,5,6,8,9,10,12,16,18,20,24};
    const array<unsigned,16> target{7,11,13,14,15,17,19,21,22,25,26,27,28,30,32,35};
    set<pair<U,U>> seen;
    for(U A=1;A<=limit;A++){
        unsigned x=28*A;vector<unsigned> ds{1};
        while(x>1){
            unsigned p=spf[x],pow=1;size_t size=ds.size();
            while(x%p==0){x/=p;pow*=p;for(size_t j=0;j<size;j++)ds.push_back(ds[j]*pow);}
        }
        for(unsigned d:ds){
            unsigned e=28*A/d;if(e<=d||((e-d)&1))continue;
            U B=(e-d)/2;
            U b2=B*B;
            // Try the five earliest non-compulsory offsets before expensive bookkeeping.
            unsigned essential=0;
            for(unsigned h:{7u,11u,13u,14u,15u})essential+=issquare(b2+4*A*h);
            if(essential<2)continue;
            if(any_of(K.begin(),K.end(),[&](auto k){return issquare(b2+4*A*k);}))continue;
            U g=gcd(A,b2);
            if(!seen.emplace(A/g,b2/g).second)continue;
            cout<<A<<" "<<B<<" "<<essential;
            for(auto h:target)if(issquare(b2+4*A*h))cout<<" "<<h;
            cout<<"\n";
        }
    }
}
