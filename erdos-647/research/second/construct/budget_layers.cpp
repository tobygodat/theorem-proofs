#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
struct Div {U d;unsigned tau;};
const array<unsigned,12> small{2,3,5,7,11,13,17,19,23,29,31,37},expn{7,3,2,2,1,1,1,1,1,1,1,1};
const array<unsigned,3> large{41,43,47};
vector<Div> divisors(){
    vector<Div> v{{1,1}};
    for(size_t i=0;i<small.size();i++){
        U q=1;auto old=v.size();
        for(unsigned e=1;e<=expn[i];e++){q*=small[i];for(size_t j=0;j<old;j++)v.push_back({q*v[j].d,(e+1)*v[j].tau});}
    }
    return v;
}
int coefficient(int need,int m){
    // Indicator of at least j matches, expanded by intersections of size m.
    if(m<need)return 0;
    int v=1;
    for(int i=1;i<need;i++)v=v*(m-i)/i;
    return (m-need)%2?-v:v;
}
int main(int argc,char**argv){
    int axes=argc>1?stoi(argv[1]):3;if(axes<0||axes>3)return 2;
    int masks=1<<axes;constexpr int first=3,last=6;
    array<unsigned,8> step{1};for(int m=1;m<masks;m++){int j=__builtin_ctz(m);step[m]=large[j]*step[m^(1<<j)];}
    const auto D=divisors();const unsigned upper=(73728u<<(last+axes))-3;
    vector<uint8_t> b(upper+1,255);vector<unsigned> touched;
    unsigned ex,ncode;U r;
    while(cin>>ex>>r>>ncode){
        bool skip[121]{};for(unsigned h:{1u,2u,3u,4u,5u,6u,8u,9u,10u,12u,18u,20u,24u,ex})skip[h]=true;
        for(auto z:D){
            U h=r%z.d;if(!h)h=z.d;
            unsigned top=(z.tau<<(last+axes))-3;
            for(;h<=top;h+=z.d){
                if(h<=120&&skip[h])continue;
                unsigned v=31-__builtin_clz(unsigned(h+2)/z.tau);
                if(b[h]==255)touched.push_back(h);b[h]=min<unsigned>(b[h],v);
            }
        }
        array<int,last-first+1> base{};
        array<array<vector<int>,8>,last-first+1> delta;
        for(auto &d:delta)for(int m=1;m<masks;m++)d[m].resize(step[m]);
        for(auto h:touched){
            for(int s=first;s<=last;s++){
                int need=int(b[h])-s+1;
                if(need<=0){base[s-first]++;continue;}
                if(need>axes)continue;
                for(int m=1;m<masks;m++)delta[s-first][m][h%step[m]]+=coefficient(need,__builtin_popcount(m));
            }
            b[h]=255;
        }
        touched.clear();
        for(unsigned j=0,c;j<ncode;j++){
            cin>>c;auto v=base;
            for(int s=first;s<=last;s++)for(int m=1;m<masks;m++)v[s-first]+=delta[s-first][m][c%step[m]];
            cout<<r<<" "<<c;for(auto n:v)cout<<" "<<n;cout<<"\n";
        }
    }
}
