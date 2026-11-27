#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using Big=__uint128_t;
using U=uint64_t;
constexpr unsigned Res=128, NS=4097, Window=1024, B=4001;
using namespace std;

Big parse(const string& s) {
    Big n=0;
    for(char c:s){if(c<'0'||c>'9')throw runtime_error("invalid decimal");n=n*10+c-'0';}
    return n;
}
int main(int argc,char**argv) {
    if(argc!=2)return 2;
    vector<double> cdf(33*NS);
    ifstream data(argv[1],ios::binary);
    if(!data.read((char*)cdf.data(),cdf.size()*sizeof(double)))throw runtime_error("missing probability table");
    vector<unsigned> primes;
    vector<bool> composite(B+1);
    for(unsigned p=2;p<=B;p++) if(!composite[p]){
        primes.push_back(p);
        if(p<=B/p)for(unsigned q=p*p;q<=B;q+=p)composite[q]=true;
    }
    vector<Big> powers{1};
    while(powers.back()<=(~Big(0))/(B+1)) powers.push_back(powers.back()*(B+1));
    mpz_t z;mpz_init(z);
    string decimal;unsigned prime_mask;
    while(cin>>decimal>>prime_mask) {
        Big n=parse(decimal);
        unsigned extra=n%16==0?16:n%128;
        if(extra!=16&&extra!=56&&extra!=120)throw runtime_error("wrong branch");
        array<bool,Window+1> mandatory{};
        for(unsigned k:{1,2,3,4,5,6,8,9,10,12,18,20,24})mandatory[k]=true;
        mandatory[extra]=true;
        array<Big,Window+1> co;
        array<unsigned,Window+1> tau;
        for(unsigned k=1;k<=Window;k++){co[k]=n-k;tau[k]=1;}
        for(unsigned p:primes){
            unsigned r=n%p;
            for(unsigned k=r?r:p;k<=Window;k+=p){
                Big v=co[k]; unsigned e=0;
                do {v/=p;++e;}while(v%p==0);
                co[k]=v;tau[k]*=(e+1);
            }
        }
        double loss=0;unsigned certain=0;
        for(unsigned k=1;k<=Window;k++) {
            if(mandatory[k])continue;
            Big v=co[k]; unsigned budget=(k+2)/tau[k];
            if(v==1){if(!budget){loss+=1;++certain;} continue;}
            if(budget<2){loss+=1;++certain;continue;}
            unsigned cap=upper_bound(powers.begin(),powers.end(),v)-powers.begin()-1;
            if((1u<<cap)<=budget)continue;
            U limbs[]={U(v),U(v>>64)};
            mpz_import(z,limbs[1]?2:1,-1,sizeof(U),0,0,limbs);
            if(mpz_probab_prime_p(z,1))continue;
            if(budget<4) {
                if(budget>=3 && mpz_perfect_square_p(z)){loss+=0.5;continue;}
                loss+=1;++certain;continue;
            }
            unsigned h=31-__builtin_clz(budget);
            unsigned ui=min(NS-1,unsigned(llround(log(double(v))/log(double(B))*Res)));
            double risk=(1-cdf[h*NS+ui])/(1-cdf[NS+ui]);
            loss+=clamp(risk,0.,1.);
        }
        cout<<decimal<<" "<<prime_mask<<" "<<fixed<<setprecision(6)<<loss<<" "<<certain<<"\n";
    }
    mpz_clear(z);
}
