#define main affine_modular_main
#include "modular.cpp"
#undef main

struct Term {unsigned var; std::vector<unsigned> values;};
struct ShadowRule {unsigned f; std::vector<unsigned char> bad; std::vector<Term> terms;};
class Shadows {
public:
    std::vector<unsigned> vars;unsigned H;bool negative;
    std::vector<Prime> primes;std::vector<std::vector<ShadowRule>> rules;
    std::vector<std::vector<std::pair<int,int>>> dom;
    std::vector<unsigned> choices; U visits=0,limit;unsigned maxDepth=0;
    Shadows(std::vector<unsigned> v,unsigned bound,bool neg,unsigned pmax,unsigned fmax,U budget):vars(std::move(v)),H(bound),negative(neg),limit(budget) {
        rules.resize(vars.size());dom.resize(vars.size());choices.resize(vars.size());
        for(unsigned p:sieve(pmax)) {
            if(p<17)continue;
            unsigned u=power(2,T,p),w=power(3,T,p);if(u==1&&w==1)continue;
            auto fac=factors(p-1);unsigned f=std::lcm(order(u,p,fac),order(w,p,fac));if(f>fmax)continue;
            unsigned rem=f,stage=0;
            for(unsigned j=0;j<vars.size();++j)if(rem%vars[j]==0){stage=j;while(rem%vars[j]==0)rem/=vars[j];}
            if(rem>1)continue;
            unsigned gen=1;auto ff=factors(f);
            for(unsigned base=2;gen==1;++base){unsigned x=power(base,(p-1)/f,p);
                if(std::all_of(ff.begin(),ff.end(),[&](unsigned q){return power(x,f/q,p)!=1;}))gen=x;}
            Prime pr{p,f,stage,0,0,{}};pr.log.reserve(f);unsigned x=1;
            for(unsigned j=0;j<f;++j){pr.log.emplace(x,j);x=U(x)*gen%p;}
            pr.li=pr.log.at(u);pr.lj=pr.log.at(w);primes.push_back(std::move(pr));
        }
    }
    static unsigned part(unsigned n,unsigned q){unsigned x=1;while(n%q==0){x*=q;n/=q;}return x;}
    static unsigned mod(int64_t x,unsigned q){int64_t y=x%int64_t(q);return y<0?y+q:y;}
    bool prepare(unsigned a,unsigned b,const std::vector<Wide>& ks) {
        unsigned A=a+3,B=b+2;visits=0;maxDepth=0;
        for(unsigned i=0;i<vars.size();++i){dom[i].clear();rules[i].clear();unsigned base=part(T,vars[i]);
            int top=negative?-1:int(H);
            for(int x=-int(H);x<=top;++x)if(mod(x,base)==A%base)
                for(int y=-int(H);y<=top;++y)if(mod(y,base)==B%base && std::min(x,y)<0)dom[i].emplace_back(x,y);
            if(dom[i].empty())return false;
        }
        for(const auto &p:primes){
            unsigned n=U(5005)*power(2,A,p.p)%p.p*power(3,B,p.p)%p.p;
            unsigned inv=power(n,p.p-2,p.p);std::vector<unsigned> bad;
            for(Wide k:ks){auto it=p.log.find(U(k%p.p)*inv%p.p);if(it!=p.log.end())bad.push_back(it->second);}
            if(bad.empty())continue;
            ShadowRule z{p.f,std::vector<unsigned char>(p.f),{}};for(unsigned h:bad)z.bad[h]=1;
            for(unsigned i=0;i<vars.size();++i){
                unsigned q=vars[i],m=part(p.f,q);if(m==1)continue;
                unsigned t=part(T,q),phi=m-m/q;
                unsigned invert=power((T/t)%m,phi-1,m);
                unsigned id=(p.f/m)*power((p.f/m)%m,phi-1,m);
                Term term{i,{}};
                for(auto [x,y]:dom[i]){
                    int64_t dx=(int64_t(x)-A)/t,dy=(int64_t(y)-B)/t;
                    unsigned h=(U(p.li)*mod(dx,m)+U(p.lj)*mod(dy,m))%m;
                    term.values.push_back(U(h)*invert%m*id%p.f);
                }
                z.terms.push_back(std::move(term));
            }
            rules[p.stage].push_back(std::move(z));
        }
        return true;
    }
    int solve(unsigned depth){
        if(depth==vars.size())return 1;
        if(visits>=limit)return -1;
        ++visits;maxDepth=std::max(maxDepth,depth+1);
        std::vector<unsigned char> blocked(dom[depth].size());
        for(const auto &z:rules[depth]){
            unsigned first=0;
            for(unsigned i=0;i+1<z.terms.size();++i){const auto &s=z.terms[i];first+=s.values[choices[s.var]];if(first>=z.f)first-=z.f;}
            const auto &last=z.terms.back().values;
            for(unsigned x=0;x<last.size();++x){unsigned loc=first+last[x];if(loc>=z.f)loc-=z.f;blocked[x]|=z.bad[loc];}
        }
        for(unsigned i=0;i<blocked.size();++i) if(!blocked[i]){choices[depth]=i;int status=solve(depth+1);if(status)return status;}
        return 0;
    }
};
int main(int argc,char**argv){
    if(argc<9){std::cerr<<"shadows vulnerable-file output H negative-only prime-limit max-order budget input-primes...\n";return 2;}
    std::vector<unsigned> vs;for(int i=8;i<argc;++i)vs.push_back(std::stoul(argv[i]));
    Shadows s(vs,std::stoul(argv[3]),std::stoul(argv[4]),std::stoul(argv[5]),std::stoul(argv[6]),std::stoull(argv[7]));
    std::cerr<<"primes "<<s.primes.size()<<'\n';std::ifstream in(argv[1]);std::ofstream out(argv[2]);if(!in||!out)return 1;
    std::string l;std::map<int,unsigned> counts;U maxVisits=0;
    while(std::getline(in,l)){
        std::istringstream is(l);unsigned a,b;is>>a>>b;std::vector<Wide> ks;std::string word;
        while(is>>word){Wide k=0;for(char ch:word)k=k*10+(ch-'0');ks.push_back(k);}
        int status=s.prepare(a,b,ks)?s.solve(0):0;++counts[status];maxVisits=std::max(maxVisits,s.visits);
        out<<a<<' '<<b<<' '<<status<<' '<<s.maxDepth<<' '<<s.visits;
        if(status==1)for(unsigned i=0;i<vs.size();++i){auto [x,y]=s.dom[i][s.choices[i]];out<<' '<<x<<','<<y;}
        out<<'\n';
    }
    std::cerr<<"closed "<<counts[0]<<" live "<<counts[1]<<" budget "<<counts[-1]<<" max visits "<<maxVisits<<'\n';return 0;
}
