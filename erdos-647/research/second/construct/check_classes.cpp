#include <algorithm>
#include <cstdint>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using Divisor=pair<U,unsigned>;
vector<Divisor> make_divisors(U M){
    vector<Divisor> ds{{1,1}};
    for(U p=2;p<=M;p++) {
        if(M%p)continue;
        unsigned e=0;do{M/=p;e++;}while(M%p==0);
        size_t n=ds.size();U pp=1;
        for(unsigned a=1;a<=e;a++){pp*=p;for(size_t j=0;j<n;j++) ds.push_back({ds[j].first*pp,ds[j].second*(a+1)});}
    }
    return ds;
}
int main(int argc,char**argv){
    const unsigned alpha=argc==1?4:stoul(argv[1]);
    U m=0,r,M;unsigned ex,cap;
    vector<Divisor> ds;
    while(cin>>M>>r>>ex>>cap){
        if(M!=m){ds=make_divisors(M);m=M;}
        set<unsigned> K{1,2,3,4,5,6,8,9,10,12,18,20,24,ex},bad;
        for(auto [d,t]:ds){
            U upper=alpha*t-3, k=r%d;if(!k)k=d;
            for(;k<=upper;k+=d) if(!K.count(k))bad.insert(k);
            if(bad.size()>cap)break;
        }
        if(bad.size()<=cap){cout<<r<<" "<<bad.size();for(auto k:bad)cout<<" "<<k;cout<<"\n";}
    }
}
