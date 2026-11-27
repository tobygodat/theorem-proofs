#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main() {
    constexpr array<unsigned,12> primes{2,3,5,7,11,13,17,19,23,29,31,37};
    constexpr array<unsigned,12> exps{7,3,2,2,1,1,1,1,1,1,1,1};
    unsigned maxtau=1;
    for(auto e:exps)maxtau*=e+1;
    unsigned last=4*maxtau-3;
    vector<unsigned> tau(last+1);
    uint64_t r;unsigned branch,seen=0;
    while(cin>>branch>>r){
        array<unsigned,14> essential{1,2,3,4,5,6,8,9,10,12,18,20,24,branch};
        sort(essential.begin(),essential.end());
        fill(tau.begin(),tau.end(),1);
        for(size_t i=0;i<primes.size();i++){
            unsigned p=primes[i],e=exps[i];
            // Successive congruences replace the old (j)-factor by (j+1).
            unsigned q=1;
            for(unsigned j=1;j<=e;j++){
                q*=p;
                unsigned start=r%q;if(start==0)start=q;
                for(unsigned k=start;k<=last;k+=q)tau[k]=tau[k]/j*(j+1);
            }
        }
        size_t j=0;
        for(unsigned k=1;k<=last;k++)if(4*tau[k]>k+2){
            if(j>=essential.size() || essential[j]!=k){
                cerr<<"wrong shift "<<r<<" "<<k<<"\n";return 1;
            }
            ++j;
        }
        if(j!=essential.size())return 2;
        ++seen;
    }
    if(!cin.eof())return 3;
    cout<<seen<<" classes, every integer shift through "<<last<<"\n";
}
