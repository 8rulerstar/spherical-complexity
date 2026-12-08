// Tensor Gauss bounds for exp(P(t)+P(u)+dtu), with adaptive complex Cauchy remainder.
#include "directed.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <vector>
#include <tuple>
using namespace cert;
using std::array;

std::array<I,64> pow2;
std::array<I,12> gx,gw;
I leftEdge,rightEdge;
inline I readBounds(std::istream& inp){
    double l,h;inp>>l>>h;assert(inp);return {l,h};
}
inline I exp_at(double x){
    if(x < -700) return {0,0x1p-1000};
    assert(x<700.);
    // Integer chosen heuristically. The checked residual justifies all range reduction.
    int n=static_cast<int>(std::floor(x*92.332482616893657));
    int j=((n%64)+64)%64,k=(n-j)/64;
    I r=I(x)-I(n)*logs[128]/64;
    assert(r.mag()<.012);
    static const std::array<I,9> invfact=[](){
        std::array<I,9> f{};int z=1;f[0]=1;
        for(int i=1;i<=8;i++){z*=i;f[i]=I(1)/I(z);}return f;
    }();
    I y=invfact[8];for(int i=7;i>=0;i--)y=invfact[i]+r*y;
    // exp(.012)*.012^9/9! < 2^-74.
    I v=pow2[j]*(y+I(-0x1p-74,0x1p-74));
    return {down(std::ldexp(v.l,k)),up(std::ldexp(v.h,k))};
}
inline I exponential(I f){return {exp_at(f.l).l,exp_at(f.h).h};}
struct Point {I center,h,pc,linear;double realRest=0,discRest=0;array<I,12> nodes,values,weights;bool ready=false;};
using Polynomial=std::array<I,9>;
struct Integrand {
    Polynomial p; I coeff,offset;double shift;
    std::map<std::pair<int,int>,Point> cache;
    uint64_t visited=0;
    Point& info(int level,int bin){
        auto key=std::make_pair(level,bin); auto found=cache.find(key);if(found!=cache.end())return found->second;
        auto& z=cache[key];
        I length=(rightEdge-leftEdge)*std::ldexp(1.,-level);
        z.center=leftEdge+length*(bin+.5);z.h=length*.5;
        // Exact Taylor shift by nested multiplication, no symbolic derivative caches.
        Polynomial c{};
        for(int j=8;j>=0;j--){
            for(int k=8-j;k>=1;k--)c[k]=c[k]*z.center+c[k-1];
            c[0]=c[0]*z.center+p[j];
        }
        z.pc=c[0];z.linear=c[1];
        auto remainder=[&](I radius){I bound(0);for(int j=8;j>=2;j--)bound=bound*radius+I(c[j].mag());return (bound*sq(radius)).h;};
        z.realRest=remainder(z.h);z.discRest=remainder(z.h*5);
        return z;
    }
    void quadrature(Point& z){
        if(z.ready)return;
        for(int j=0;j<12;j++){
            z.nodes[j]=z.center+z.h*gx[j];
            I poly=p.back();for(int i=7;i>=0;i--)poly=poly*z.nodes[j]+p[i];
            z.values[j]=poly;z.weights[j]=gw[j]*z.h;
        }
        z.ready=true;
    }
    I integrate(int k,int i,int l,int j) {
        ++visited;assert(visited<5000000);
        Point& x=info(k,i);Point& y=info(l,j);
        I area=4*x.h*y.h;
        I base=x.pc+y.pc+coeff*x.center*y.center-shift;
        I tx=absI(x.linear+coeff*y.center)*x.h,ty=absI(y.linear+coeff*x.center)*y.h;
        I cross=absI(coeff)*x.h*y.h;
        double local=(base+tx+ty+x.realRest+y.realRest+cross).h;
        // exp(-31) < 4e-14. The contribution from such cells is enclosed by this ceiling.
        if(local< -31.)return {0,up(area.h*4e-14)};
        I ux=base+5*tx+ty+x.discRest+y.realRest+5*cross;
        I uy=base+tx+5*ty+x.realRest+y.discRest+5*cross;
        static const I rem=I(0x1p-24)/(I(25)*sq(I(2704156))); // (24 choose 12) = 2704156
        if(ux.h<18. && uy.h<18.) {
            // Error per unit area <= (exp(ux)+exp(uy))*rem. The tests above limit work only.
            I err=area*rem*(exp_at(ux.h)+exp_at(uy.h));
            quadrature(x);quadrature(y);I partial(0);
            for(int a=0;a<12;a++){
                I v=x.values[a]-shift, slope=coeff*x.nodes[a], inner(0);
                for(int b=0;b<12;b++){
                    I power=v+y.values[b]+slope*y.nodes[b];
                    inner=inner+y.weights[b]*exponential(power);
                }
                partial=partial+x.weights[a]*inner;
            }
            return partial+I(-err.h,err.h);
        }
        assert(k<30&&l<30);
        if(ux.h>uy.h) return integrate(k+1,2*i,l,j)+integrate(k+1,2*i+1,l,j);
        return integrate(k,i,l+1,2*j)+integrate(k,i,l+1,2*j+1);
    }
    I run(){
        I total(0);
        for(int i=0;i<4;i++) for(int j=0;j<=i;j++){
            total=total+(i==j?1.:2.)*integrate(2,i,2,j);
        }
        assert(total.l>0.);
        return logI(total)+shift-offset;
    }
};
int main(int argc,char** argv){
    assert(argc==3);int start=std::stoi(argv[1]),end=std::stoi(argv[2]);
    std::ifstream lt("log-table.txt");for(auto& z:logs)z=readBounds(lt);
    std::ifstream fin("kernel-inputs.txt");leftEdge=readBounds(fin);rightEdge=readBounds(fin);
    for(int j=0;j<12;j++){gx[j]=readBounds(fin);gw[j]=readBounds(fin);}
    for(auto& val:pow2)val=readBounds(fin);
    int bank,plane,sign,seq=0;
    while(fin>>bank>>plane>>sign){
        Integrand g;fin>>g.shift;g.offset=readBounds(fin);g.coeff=readBounds(fin);
        for(auto& z:g.p)z=readBounds(fin);
        if(seq>=start && seq<end){
            auto z=g.run();
            std::cout<<bank<<" "<<plane<<" "<<sign<<" "<<std::setprecision(17)<<z.l<<" "<<z.h<<" "<<g.visited<<"\n";
        }
        seq++;
        if(seq>=end)break;
    }
    assert(seq>=end);
}
