#define main rectangle_main
#include "scan.cpp"
#undef main
#include <memory>
#include <sstream>

struct Proof {unsigned t,a,b;char kind;unsigned r,s,d;};
class Stage {
public:
    Search search;unsigned q,t;
    struct Degree {unsigned d;std::array<unsigned,4> lower;};
    std::vector<Degree> degrees;
    std::array<std::array<unsigned,30>,30> limit{};
    Stage(unsigned per,unsigned mult):search(per,200000,2400,24,16),q(mult),t(per) {
        for(unsigned r=0;r<30;++r){Wide k=Wide(c)<<r;for(unsigned s=0;s<30;++s,k*=3){
            unsigned f=16*(r+1)*(s+1),h=0;while((Wide(f)<<(h+1))<=k+2)++h;limit[r][s]=h;}}
        for(const auto &[d,x]:search.splitCount){
            unsigned tau=search.sub.at(d).back().second;
            if(tau+*std::max_element(x.begin(),x.end())<=8)continue;
            std::array<unsigned,4> lb;for(unsigned i=0;i<4;++i)lb[i]=tau+x[i];degrees.push_back({d,lb});
        }
    }
    Proof normalized(unsigned a,unsigned b)const{
        U A=U(a)+3,B=U(b)+2;
        for(const auto &item:degrees){unsigned d=item.d,r0=A%d,s0=B%d;if(r0>=30||s0>=30)continue;
            bool fixed=(t/d)%2==0;unsigned low=*std::min_element(item.lower.begin()+1,item.lower.end());
            for(unsigned r=r0;r<30;r+=d)for(unsigned s=s0;s<30;s+=d){
                unsigned v=low;
                if(fixed){unsigned mask=((A+2*U(t)-r)/d%2)+2*((B+2*U(t)-s)/d%2);v=item.lower[mask];}
                if(v>limit[r][s])return {t,a,b,'G',r,s,d};
            }
        }return {t,a,b,'-',0,0,0};
    }
    Proof failure(unsigned a,unsigned b) {
        auto g=normalized(a,b);if(g.kind!='-')return g;
        unsigned minA=a+(a<9?t:0)+3,minB=b+(b<6?t:0)+2;
        auto z=search.test(a,b,minA,minB,true,true);
        if(z.kind=='O')return {t,a,b,'O',z.index,0,0};
        if(z.kind=='-')return {t,a,b,'-',0,0,0};
        auto h=search.shifts[z.index];return {t,a,b,z.kind,h.r,h.s,z.d};
    }
};
class Tree {
public:
    std::vector<std::unique_ptr<Stage>> stages;std::vector<Proof> leaves;
    U visits=0,limit;unsigned endA=0,endB=0;
    explicit Tree(U cap):limit(cap){}
    int solve(unsigned level,unsigned a,unsigned b){
        if(level==stages.size()){endA=a;endB=b;return 1;}
        Stage& st=*stages[level];unsigned old=st.t/st.q;
        for(unsigned i=0;i<st.q;++i)for(unsigned j=0;j<st.q;++j){
            if(++visits>limit)return -1;
            unsigned x=a+i*old,y=b+j*old;auto z=st.failure(x,y);
            if(z.kind!='-'){leaves.push_back(z);continue;}
            int result=solve(level+1,x,y);if(result)return result;
        }
        return 0;
    }
};
int main(int argc,char**argv){if(argc<6)return 2;Tree tree(std::stoull(argv[4]));unsigned t=55440;
    for(int i=5;i<argc;++i){unsigned q=std::stoul(argv[i]);if(U(t)*q>2000000000ULL)return 2;t*=q;tree.stages.push_back(std::make_unique<Stage>(t,q));}
    std::ifstream in(argv[1]);std::ofstream out(argv[2]),proof(argv[3]);if(!in||!out||!proof)return 2;
    unsigned a,b;std::map<int,unsigned>stats;std::map<char,unsigned>kinds;U total=0;
    while(in>>a>>b){tree.visits=0;tree.leaves.clear();int status=tree.solve(0,a,b);++stats[status];total+=tree.visits;
        out<<a<<' '<<b<<' '<<status<<' '<<tree.visits;if(status==1)out<<' '<<tree.endA<<' '<<tree.endB;out<<'\n';
        if(status==0)for(const auto& z:tree.leaves){proof<<a<<' '<<b<<' '<<z.t<<' '<<z.a<<' '<<z.b<<' '<<z.kind<<' '<<z.r<<' '<<z.s<<' '<<z.d<<'\n';++kinds[z.kind];}
    }
    std::cerr<<"period "<<t<<" closed "<<stats[0]<<" finite survivors "<<stats[1]<<" budget "<<stats[-1]<<" total visits "<<total<<'\n';for(auto [k,v]:kinds)std::cerr<<k<<' '<<v<<'\n';return 0;}
