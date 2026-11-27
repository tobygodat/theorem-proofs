#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using U=std::uint64_t;
using Wide=unsigned __int128;
constexpr unsigned T=55440;

std::vector<unsigned> sieve(unsigned n) {
    std::vector<bool> mark(n+1);std::vector<unsigned> out;
    for (unsigned p=2;p<=n;++p) if (!mark[p]) {
        out.push_back(p); if (p<=n/p) for (unsigned j=p*p;j<=n;j+=p) mark[j]=true;
    }
    return out;
}
unsigned power(U b,U e,unsigned p) {
    U r=1;
    while(e) { if(e&1)r=r*b%p;b=b*b%p;e>>=1; }
    return r;
}
std::vector<unsigned> factors(unsigned n) {
    std::vector<unsigned> f;
    for (unsigned p=2;p<=n/p;++p) if (n%p==0) {
        f.push_back(p);while(n%p==0) n/=p;
    }
    if(n>1) f.push_back(n);
    return f;
}
unsigned order(unsigned x,unsigned p,const std::vector<unsigned>& fac) {
    unsigned f=p-1;
    for (unsigned q:fac) while (f%q==0 && power(x,f/q,p)==1) f/=q;
    return f;
}
struct Prime {
    unsigned p,f,stage,li,lj;
    std::unordered_map<unsigned,unsigned> log;
};
struct Rule { unsigned f,li,lj,p; std::vector<unsigned char> bad; };

class Cover {
public:
    std::vector<unsigned> qs;
    std::vector<U> modulus{1};
    std::vector<Prime> primes;
    std::vector<std::vector<Rule>> rules;
    std::vector<Wide> ks;
    U visits=0,limit,ti=0,tj=0;
    unsigned maxDepth=0;
    Cover(std::vector<unsigned> multipliers,unsigned pmax,unsigned fmax,U budget):qs(std::move(multipliers)),limit(budget) {
        rules.resize(qs.size());
        for (unsigned q:qs) { if (modulus.back()>UINT64_MAX/q) throw std::runtime_error("period overflow");modulus.push_back(modulus.back()*q); }
        for (unsigned p:sieve(pmax)) {
            if(p<17)continue;
            unsigned u=power(2,T,p),v=power(3,T,p);
            if(u==1 && v==1) continue;
            auto fac=factors(p-1);unsigned f=std::lcm(order(u,p,fac),order(v,p,fac));
            if(f>fmax || modulus.back()%f)continue;
            unsigned stage=0;while(modulus[stage+1]%f)++stage;
            unsigned gen=1;auto ff=factors(f);
            for(unsigned base=2;gen==1;++base) {
                unsigned x=power(base,(p-1)/f,p);
                if(std::all_of(ff.begin(),ff.end(),[&](unsigned q){return power(x,f/q,p)!=1;}))gen=x;
            }
            Prime pr{p,f,stage,0,0,{}};
            pr.log.reserve(f);unsigned x=1;
            for(unsigned i=0;i<f;++i) {pr.log.emplace(x,i);x=U(x)*gen%p;}
            pr.li=pr.log.at(u);pr.lj=pr.log.at(v);primes.push_back(std::move(pr));
        }
    }
    void prepare(unsigned a,unsigned b) {
        for(auto &s:rules)s.clear();
        for(const auto &p:primes) {
            unsigned n=U(5005)*power(2,a+3,p.p)%p.p*power(3,b+2,p.p)%p.p;
            unsigned inv=power(n,p.p-2,p.p);std::vector<unsigned> ban;
            for(Wide k:ks) {
                unsigned r=U(k%p.p)*inv%p.p;
                auto it=p.log.find(r);if(it!=p.log.end())ban.push_back(it->second);
            }
            if(ban.empty())continue;
            Rule rule{p.f,p.li,p.lj,p.p,std::vector<unsigned char>(p.f)};
            for(unsigned r:ban)rule.bad[r]=1;
            rules[p.stage].push_back(std::move(rule));
        }
        visits=0;maxDepth=0;
    }
    // A leaf at depth d fixes i,j modulo modulus[d]. Exhaustion returns zero.
    int solve(unsigned depth,U i,U j) {
        if(depth==qs.size()) {ti=i;tj=j;return 1;}
        if(visits>=limit)return -1;
        ++visits;maxDepth=std::max(maxDepth,depth+1);
        unsigned q=qs[depth];U m=modulus[depth];
        std::vector<unsigned char> blocked(q*q);
        for(const auto &p:rules[depth]) {
            unsigned z=(U(p.li)*(i%p.f)+U(p.lj)*(j%p.f))%p.f;
            unsigned dx=U(p.li)*(m%p.f)%p.f,dy=U(p.lj)*(m%p.f)%p.f;
            for(unsigned x=0;x<q;++x) {
                unsigned v=z;
                for(unsigned y=0;y<q;++y) {
                    blocked[x*q+y]|=p.bad[v];v+=dy;if(v>=p.f)v-=p.f;
                }
                z+=dx;if(z>=p.f)z-=p.f;
            }
        }
        for(unsigned x=0;x<q;++x)for(unsigned y=0;y<q;++y) if(!blocked[x*q+y]) {
            int status=solve(depth+1,i+m*x,j+m*y);if(status)return status;
        }
        return 0;
    }
};
int main(int argc,char**argv) {
    if(argc<7){std::cerr<<"modular vulnerable-file output prime-limit max-order visit-budget multipliers...\n";return 2;}
    std::vector<unsigned> qs;for(int i=6;i<argc;++i)qs.push_back(std::stoul(argv[i]));
    Cover c(qs,std::stoul(argv[3]),std::stoul(argv[4]),std::stoull(argv[5]));
    std::cerr<<"primes "<<c.primes.size()<<" modulus "<<c.modulus.back()<<'\n';
    std::ifstream f(argv[1]);std::ofstream out(argv[2]);if(!f||!out) return 1;
    std::string l;std::map<int,unsigned> stats;U maxVisits=0;
    while(std::getline(f,l)){
        std::istringstream is(l);unsigned a,b;is>>a>>b;c.ks.clear();std::string word;
        while(is>>word){Wide k=0;for(char ch:word)k=10*k+(ch-'0');c.ks.push_back(k);}
        c.prepare(a,b);int s=c.solve(0,0,0);++stats[s];maxVisits=std::max(maxVisits,c.visits);
        out<<a<<' '<<b<<' '<<s<<' '<<c.maxDepth<<' '<<c.visits;
        if(s==1)out<<' '<<c.ti<<' '<<c.tj;
        out<<'\n';
    }
    std::cerr<<"closed "<<stats[0]<<" finite survivors "<<stats[1]<<" budget "<<stats[-1]<<" max node visits "<<maxVisits<<'\n';
    return 0;
}
