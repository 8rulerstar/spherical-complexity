// Validated composite Simpson quadrature with interval fourth derivatives.
#include "../sk/directed.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace cert;

constexpr size_t order=4;
struct J {
    std::array<I,order+1> a;
    J(I value=I(0)):a{} {a[0]=value;}
    J(double v):J(I(v)) {}
};
J operator+(J x,J y){J z;for(size_t n=0;n<=order;n++)z.a[n]=x.a[n]+y.a[n];return z;}
J operator-(J x,J y){J z;for(size_t n=0;n<=order;n++)z.a[n]=x.a[n]-y.a[n];return z;}
J operator*(J x,J y){J z;for(size_t n=0;n<=order;n++){I total(0);for(size_t k=0;k<=n;k++)total=total+x.a[k]*y.a[n-k];z.a[n]=total;}return z;}
J operator/(J x,J y){J z;I iv=inv(y.a[0]);for(size_t n=0;n<=order;n++){I t=x.a[n];for(size_t k=1;k<=n;k++)t=t-y.a[k]*z.a[n-k];z.a[n]=t*iv;}return z;}
J square(J x){J z=x*x;z.a[0]=sq(x.a[0]);return z;}
I square(I x){return sq(x);}
J root(J x){J z;z.a[0]=sqrtI(x.a[0]);I iv=inv(2*z.a[0]);for(size_t n=1;n<=order;n++){I t=x.a[n];for(size_t k=1;k<n;k++)t=t-z.a[k]*z.a[n-k];z.a[n]=iv*t;}return z;}
I root(I x){return sqrtI(x);}
J logf(J x){J a,b=x;for(size_t j=0;j<order;j++)a.a[j]=I(j+1)*x.a[j+1];J ratio=a/b,z(logI(x.a[0]));for(size_t j=1;j<=order;j++)z.a[j]=ratio.a[j-1]/I(j);return z;}
I logf(I x){return logI(x);}
I u,s,r; const I pi={3.1415926535897927,3.141592653589794};
template<class T> std::array<T,4> values(T t){
    T v=square(t),den=T(1)+v;
    T rho=T(16)*v/(T(pi)*den*square(den));
    std::array<T,4> terms{};
    for(bool reflected:{false,true}){
        T side=reflected?T(1):v;
        T dist=T(4)*side/den;
        T h=T(sq(s))+T(r)*dist,D=dist*h;
        T N=T(sq(sq(s)))*(T(795)+dist*(T(-1141)+T(47398)*dist)/T(s));
        T denom=D+root(square(D)+T(4)*square(N));
        T k=T(2)*N/denom;
        T mu=T(4*s)*(reflected?v:T(1))/(T(pi)*square(den)*h);
        T w=mu*k;
        terms[0]=terms[0]+w;
        terms[1]=terms[1]+w*dist;
        terms[2]=terms[2]+w*square(dist);
        terms[3]=terms[3]+rho*logf(denom);
    }
    return terms;
}
uint64_t leaves=0,splits=0;
using V=std::array<I,4>;
// Gate adaptation by direct derivative bounds. Start with many dyadic strips
// near t=0 so the fourth-derivative expression never divides by an enclosure containing zero.
V integrate(double a,double b,int depth=0){
    J x(I(a,b));x.a[1]=1;
    V err{};bool accept=true;
    auto jets=values(x);
    I width=I(b)-I(a),scale=sq(sq(width))/120;
    for(size_t j=0;j<4;j++){
        I error_per_length=scale*jets[j].a[4].mag();
        // A smaller target for q bounds propagates through the high-overlap jet.
        double tol=(j==0?1e-12:5e-12);
        if(error_per_length.h>tol)accept=false;
        err[j]=I(-error_per_length.h,error_per_length.h)*width;
    }
    double mid=(a+b)/2;
    if(!accept){
        assert(depth<40);splits++;
        V x=integrate(a,mid,depth+1),y=integrate(mid,b,depth+1);
        for(size_t j=0;j<4;j++)x[j]=x[j]+y[j];
        return x;
    }
    leaves++; auto f=values(I(a)),g=values(I(mid)),h=values(I(b));
    V val{};
    for(size_t j=0;j<4;j++)val[j]=width/6*(f[j]+4*g[j]+h[j])+err[j];
    return val;
}
I power(I q,int n){I z=1;for(int j=0;j<n;j++)z=z*q;return z;}
I gain(I q,I l1,I l2){
    I m=2-s,p=24,z=m*u*(1+I(46)/p*u)/(2+p*u),b=u/p,Q=1-sq(q),v=sqrtI(Q);
    I c=power(q,23),A=b*(1+q*c),B=u*c*v,C=u*(1-q*c+I(23)*Q*power(q,22));
    I d=s*q-l1,perp=s-sq(d)/Q,cross=l2-2*s*l1+sq(s)*q+q*sq(d)/Q;
    I y=-d/v,det=A*C-sq(B);assert(det.l>0);
    I plane=(C*sq(z)-2*B*z*y+A*sq(y))/det;
    return sq(z)/b+sq(d)/(Q*u)-plane-logI(1-sq(c))/2+(c*cross-sq(c)*perp)/(u*(1-sq(c)));
}
bool exceeds(I x,I cutoff){return x.l>cutoff.h;}
void show(const char* name,I x){std::cout<<std::setprecision(17)<<name<<" ["<<x.l<<", "<<x.h<<"]\n";}
int main(int argc,char** argv){
    assert(argc==1 || (argc==2 && std::string(argv[1])=="--band"));
    u=I(1)/100;
    if(argc==2){I radius=I(1)/I(1000000000000.);u=u+I(-radius.h,radius.h);}
    s=u/(1+u);r=1-s;
    show("u",u);
    std::ifstream file("../sk/log-table.txt");
    for(auto& x:logs){file>>x.l>>x.h;assert(file&&x.l<=x.h);}
    auto start=std::chrono::steady_clock::now();
    V total{};
    // Near t=0, cover dyadic rings; each ring receives eight initial cells.
    double left=0.;int initial=0;
    for(int j=-14;j<=0;j++){
        double right=std::ldexp(1.,j);
        for(int k=0;k<8;k++){
            auto v=integrate(left+(right-left)*(k/8.),left+(right-left)*((k+1)/8.));
            for(size_t h=0;h<4;h++)total[h]=total[h]+v[h];
            initial++;
        }
        left=right;
    }
    assert(left==1 && leaves==initial+splits);
    I entropy=(logs[128]+.5+sq(r)/2-total[3])/2;
    I g=gain(total[0],total[1],total[2]),w=g+entropy;
    show("q",total[0]);show("ell1",total[1]);show("ell2",total[2]);show("entropy",entropy);show("gain",g);show("excess",w);
    assert(total[0].l>0 && total[0].h<1 && exceeds(w,dec(.000005)));
    assert(!exceeds(w,dec(.000007)) && w.h<dec(.000007).l);
    std::cout<<"Real test (>5e-6) accepted; same test (>7e-6) rejected. "<<leaves<<" Simpson leaves.\n";
    std::cout<<"Elapsed "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds.\n";
}
