#define main previous_modular_main
#include "modular.cpp"
#undef main
constexpr unsigned K[]={1,2,3,4,5,6,8,9,10,12,16,18,20,24};
struct LocalP{unsigned p,f;std::unordered_map<unsigned,unsigned> logs;};
int main(int argc,char**argv){if(argc!=6)return 2;std::ifstream in(argv[1]);std::ofstream out(argv[2]);unsigned N=std::stoul(argv[3]),P=std::stoul(argv[4]),F=std::stoul(argv[5]);constexpr U t=1664863200ULL;
    std::vector<LocalP> local;std::vector<unsigned> rest;auto ps=sieve(P);
    for(unsigned p:ps){if(p<17)continue;unsigned x=power(2,t,p),f=order(x,p,factors(p-1));
        if(f>F){rest.push_back(p);continue;}LocalP item{p,f,{}};item.logs.reserve(f);U y=1;
        for(unsigned j=0;j<f;++j){item.logs.emplace(y,j);y=y*x%p;}local.push_back(std::move(item));}
    U total=0,rough=0,early=0;unsigned a;
    while(in>>a){std::vector<unsigned char> alive(N,1);
        for(const auto &p:local){
            unsigned den=U(power(3,13,p.p))*power(U(5005)*power(2,a,p.p)%p.p,p.p-2,p.p)%p.p;
            for(unsigned k:K){auto it=p.logs.find(U(k)*den%p.p);if(it==p.logs.end())continue;for(unsigned z=it->second;z<N;z+=p.f)alive[z]=0;}}
        for(unsigned j=0;j<N;++j)if(alive[j]){++early;U e=a+t*j;bool ok=true;
            for(unsigned p:rest){unsigned n=U(5005)*power(2,e,p)%p*power(power(3,13,p),p-2,p)%p;
                if(std::any_of(std::begin(K),std::end(K),[&](unsigned k){return k%p==n;})){ok=false;break;}}
            if(ok){++rough;out<<e<<' '<<a<<' '<<j<<'\n';}}
        total+=N;
    }
    std::cerr<<"tested "<<total<<" small-order primes "<<local.size()<<" large-order primes "<<rest.size()<<" after first sieve "<<early<<" all shifts rough through "<<P<<' '<<rough<<'\n';return 0;}
