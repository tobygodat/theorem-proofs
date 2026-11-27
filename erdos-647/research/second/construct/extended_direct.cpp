#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char**argv){
    unsigned alpha=argc>1?stoul(argv[1]):4;bool list=argc>2;
    const array<unsigned,15> p{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47},es{7,3,2,2,1,1,1,1,1,1,1,1,1,1,1};
    uint64_t r;unsigned ex,axes,high;
    while(cin>>ex>>axes>>r>>high){
        if(axes>3)return 2;
        unsigned lim=12+axes,maxtau=1;
        for(unsigned j=0;j<lim;j++)maxtau*=es[j]+1;
        unsigned last=alpha*maxtau-3;vector<unsigned> t(last+1,1);
        for(unsigned j=0;j<lim;j++){
            unsigned power=1;
            for(unsigned e=1;e<=es[j];e++){
                power*=p[j];
                unsigned start=(j<12?r:high)%power;if(start==0)start=power;
                for(unsigned k=start;k<=last;k+=power)t[k]=t[k]/e*(e+1);
            }
        }
        set<unsigned>K{1,2,3,4,5,6,8,9,10,12,18,20,24,ex};
        unsigned found=0,first=0;vector<unsigned> hits;
        for(unsigned k=1;k<=last;k++)if(alpha*t[k]>k+2&&!K.count(k)){if(!found)first=k;++found;if(list)hits.push_back(k);}
        cout<<ex<<" "<<axes<<" "<<r<<" "<<high<<" "<<found<<" "<<first<<" "<<last;for(auto h:hits)cout<<" "<<h;cout<<"\n";
    }
}
