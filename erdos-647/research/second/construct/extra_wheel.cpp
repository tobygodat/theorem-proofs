#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr U M=149602080797769600ULL;
constexpr array<unsigned,3> newP{41,43,47};
vector<pair<U,unsigned>> divisors(){
    vector<pair<U,unsigned>> d{{1,1}};
    constexpr array<unsigned,12> p{2,3,5,7,11,13,17,19,23,29,31,37},es{7,3,2,2,1,1,1,1,1,1,1,1};
    for(size_t i=0;i<p.size();i++){auto n=d.size();U q=1;for(unsigned e=1;e<=es[i];e++){q*=p[i];for(size_t j=0;j<n;j++)d.push_back({d[j].first*q,d[j].second*(e+1)});}}
    return d;
}
int main(int argc,char**argv){
    unsigned axes=argc==1?3:stoul(argv[1]);
    if(axes<1||axes>3)return 2;
    unsigned ex;U r;const auto D=divisors();unsigned high=1;
    for(unsigned j=0;j<axes;j++)high*=newP[j];
    while(cin>>ex>>r){
        set<unsigned> K{1,2,3,4,5,6,8,9,10,12,18,20,24,ex};
        map<unsigned,unsigned> caps;
        for(auto [d,t]:D){
            unsigned top=(4*t<<axes)-3;U h=r%d;if(!h)h=d;
            for(;h<=top;h+=d){
                if(K.count(h))continue;
                unsigned j=0;
                while((4*t<<j)<=h+2)++j;
                assert(j>=1 && j<=axes);
                auto [it,inserted]=caps.emplace(h,j);
                if(!inserted)it->second=min(it->second,j);
            }
        }
        vector<uint8_t> bad(high);
        // Each high residue represents an assignment of all three coordinates.
        // A simultaneous residue hit at any forbidden subset excludes that assignment.
        auto forbid=[&](unsigned h,unsigned subset){
            unsigned q=1;for(unsigned i=0;i<axes;i++)if(subset>>i&1)q*=newP[i];
            for(unsigned v=h%q;v<high;v+=q)bad[v]=1;
        };
        for(auto h:K)for(unsigned j=0;j<axes;j++)forbid(h,1u<<j);
        for(auto [h,need]:caps)for(unsigned bits=1;bits<(1u<<axes);bits++)if(__builtin_popcount(bits)==need)forbid(h,bits);
        unsigned good=count(bad.begin(),bad.end(),0);
        cout<<ex<<" "<<r<<" "<<good;
        for(unsigned j=0;j<high;j++)if(!bad[j])cout<<" "<<j;
        cout<<"\n";
    }
}
