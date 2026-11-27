#include <gmpxx.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <vector>
using Z=mpz_class;
struct Point {Z x,z;};
class Curve {
    const Z &n;Z a24;
    Z red(Z z)const{mpz_mod(z.get_mpz_t(),z.get_mpz_t(),n.get_mpz_t());return z;}
    Point twice(const Point&p)const{Z a=red((p.x+p.z)*(p.x+p.z)),b=red((p.x-p.z)*(p.x-p.z)),c=a-b;return {red(a*b),red(c*red(b+a24*c))};}
    Point plus(const Point&p,const Point&q,const Point& d)const{Z a=red((p.x+p.z)*(q.x-q.z)),b=red((p.x-p.z)*(q.x+q.z));Z u=a+b,v=a-b;return {red(d.z*red(u*u)),red(d.x*red(v*v))};}
    Point mul(const Point&p,unsigned k)const{if(k==1)return p;Point a=p,b=twice(p);
        unsigned bit=1;while(bit<=k/2)bit*=2;
        for(bit/=2;bit;bit/=2){Point s=plus(a,b,p);if(k&bit){a=std::move(s);b=twice(b);}else{b=std::move(s);a=twice(a);}}return a;}
public:
    explicit Curve(const Z& mod):n(mod){}
    Z factor(const std::vector<unsigned>&pr,unsigned b1,unsigned b2,unsigned seed){
        Z u=Z(seed)*seed-5,v=4UL*seed,up=red(u*u*u),vp=red(v*v*v),den=red(16*up*v),inv;
        if(!mpz_invert(inv.get_mpz_t(),den.get_mpz_t(),n.get_mpz_t()))return gcd(den,n);
        Z w=v-u;a24=red(w*w*w*(3*u+v)*inv);Point p{up,vp};unsigned index=0;
        for(unsigned q:pr){if(q>b1)break;unsigned k=q;while(k<=b1/q)k*=q;p=mul(p,k);
            if((++index%32)==0){Z f=gcd(p.z,n);if(f!=1)return f;}}
        Z f=gcd(p.z,n);if(f!=1)return f;
        constexpr unsigned step=210;std::vector<Point> baby(step/2+1);
        for(unsigned r=1;r<=step/2;++r)if(std::gcd(r,step)==1)baby[r]=mul(p,r);
        Point base=mul(p,step),old=base,cur=twice(base);unsigned j=2;
        Z product=1;unsigned used=0;
        for(unsigned q:pr){if(q<=b1)continue;if(q>b2)break;unsigned next=(q+step/2)/step;
            while(j<next){Point s=plus(cur,base,old);old=std::move(cur);cur=std::move(s);++j;}
            unsigned r=next*step>q ? next*step-q : q-next*step;
            Z cross=red(cur.x*baby[r].z-cur.z*baby[r].x);product=red(product*cross);
            if(++used%128==0){f=gcd(product,n);if(f!=1)return f;product=1;}}
        return gcd(product,n);
    }
};
int main(int argc,char**argv){if(argc<7)return 2;std::ifstream in(argv[1]);unsigned b1=std::stoul(argv[2]),b2=std::stoul(argv[3]),start=std::stoul(argv[4]),count=std::stoul(argv[5]);std::set<unsigned> wanted;
    for(int i=6;i<argc;++i)wanted.insert(std::stoul(argv[i]));std::vector<bool> mark(b2+1);std::vector<unsigned> pr;
    for(unsigned k=2;k<=b2;++k)if(!mark[k]){pr.push_back(k);if(k<=b2/k)for(unsigned j=k*k;j<=b2;j+=k)mark[j]=true;}
    std::string row;while(std::getline(in,row)){std::istringstream stream(row);unsigned h,idx;stream>>h>>idx;std::vector<Z> fs;Z z;
        while(stream>>z)fs.push_back(z);
        if(wanted.count(h))for(unsigned i=0;i<fs.size();++i){Z n=fs[i];if(mpz_probab_prime_p(n.get_mpz_t(),12)>0)continue;
            for(unsigned s=start;s<start+count;++s){Z f=Curve(n).factor(pr,b1,b2,s);if(f<=1||f>=n)continue;
                fs[i]=f;fs.push_back(n/f);std::cerr<<"order "<<h<<" curve "<<s<<" split "<<f.get_str().size()<<' '<<fs.back().get_str().size()<<'\n';--i;break;}}
        std::cout<<h<<' '<<idx;for(const Z& f:fs)std::cout<<' '<<f;std::cout<<std::endl;}
}
