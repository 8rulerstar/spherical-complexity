// Outward binary64 enclosures. Compile with strict IEEE arithmetic and no FMA contraction.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

struct I { double l,h; I(double x=0):l(x),h(x){} I(double a,double b):l(a),h(b){assert(a<=b);} };
double down(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    double v[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {down(*std::min_element(v,v+4)),up(*std::max_element(v,v+4))};
}
I operator/(I a,I b){if(b.l<=0 && b.h>=0)throw std::domain_error("zero"); return a*I(down(1/b.h),up(1/b.l));}
I sq(I a){return {a.l<=0&&a.h>=0?0:down(std::min(a.l*a.l,a.h*a.h)),up(std::max(a.l*a.l,a.h*a.h))};}
I pospow(I a,int k){ assert(k>=0); I y=1; for(;k;k/=2){if(k%2)y=y*a; a=sq(a);}return y;}
I root(I a){if(a.l<0)throw std::domain_error("sqrt");return {down(std::sqrt(a.l)),up(std::sqrt(a.h))};}
I logpoint(double x){
    if(!(x>0))throw std::domain_error("log");
    int k; double m=std::frexp(x,&k)*2; --k;
    I t=(I(m)-1)/(I(m)+1), step=sq(t), term=t, sum=0;
    for(int i=0;i<15;++i){sum=sum+term/I(2*i+1);term=term*step;}
    I rem=term/(I(31)*(1-step));
    return I(k)*I(.6931471805599452,.6931471805599454)+I(2)*(sum+I(0,std::max(0.,rem.h)));
}
I ln(I a){return {logpoint(a.l).l,logpoint(a.h).h};}
I geometric(I x,int n){I val=0;for(int j=0;j<n;++j)val=1+x*val;return val;}
struct Target {int p; I u,m,z;};
// Upper bound for Delta/q^4. Exact scalar dual at zero, or exact inverse away from zero.
bool negative(const Target& y,I q,double shift){
    int p=y.p; I u=y.u,m=y.m,z=y.z,x=sq(q),t=pospow(q,p-2),qp=t*x;
    I j=m/2, lam=I(1)/(1+u);
    // On the odd antipodal side multiply the bound after dropping two negative terms.
    if(q.h<0 && (I(2)*sq(j)*x*(1+qp)+I(p)/u*sq(z)*qp*(1+x)).h<0 && shift>=0)return true;
    try {
        I R;
        if(p%2==0) {
            if(x.h<.8) R=(1-t)/(1-x);
            else R=geometric(x,(p-2)/2);
        } else {
            if(x.h<.8) R=(1-t)/(1-x);
            else R=geometric(q,p-2)/(1+q);
        }
        I L=u*R*(2+u+u*t)*sq(lam);
        {
            I ulam=u*lam;
            // At the contact mark the constant and quadratic terms cancel identically.
            // The residual in the optimized planar gradient is O(q^2).
            I J=.25;
            double wlo=(x*L).l;
            if(wlo>.05) {
                I w=wlo;
                J=(w-ln(1+w))/(2*sq(w));  // J is decreasing on w>=0.
            }
            I series=geometric(x,p-3);
            I remainder=p==4?I(0):(p%2==0?geometric(x,(p-4)/2):geometric(q,p-4)/(1+q));
            I eta=z-ulam;
            I leading=sq(L)*J-sq(ulam)/2*(I(1)/(1+x)+series)
                      +I(p)/u*sq(eta)*pospow(q,p-4)/(1+qp);
            if(leading.h<shift)return true;
            I T=2/(1+x)+I(p)*u*t/(1+qp)+u*R;
            if(T.l>0) {
                I residual=I(p)*eta*pospow(q,p-4)/(1+qp)-ulam*(I(1)/(1+x)+remainder);
                if((leading-x*sq(residual)/T).h<shift)return true;
            }
        }
        if(x.h < .251){
            I sub=sq(u*lam)/2*(I(1)/(1+x)+geometric(x,p-3));
            I hi=sq(L)/4-sub+I(p)/u*sq(z-u*lam)*pospow(q,p-4)/(1+qp);
            if(hi.h<shift)return true;
        }
        if(x.l<=0)return false;
        I T=2+I(p)*u*t+u*R-x*(I(2)/(1+x)+I(p)*u*sq(t)/(1+qp));
        if(T.l<=0)return false;
        I Q=2*sq(j)/(1+x)+I(p)/u*sq(z)*t/(1+qp);
        I Z=2*j/(1+x)+I(p)*z*t/(1+qp);
        I bound=Q-sq(Z)/T-ln(1+x*L)/(2*x);
        return bound.h < (I(shift)*x).l;
    } catch(const std::domain_error&){return false;}
}
long nodes=0,leaves=0;
bool cover_q(const Target& y,double a,double b,double shift=0,int depth=0){
    ++nodes;
    if(negative(y,I(a,b),shift)){++leaves;return true;}
    if(depth>=16) return false;
    double m=(a+b)/2;
    return cover_q(y,a,m,shift,depth+1)&&cover_q(y,m,b,shift,depth+1);
}
const double extra=1./8192;
bool contact_only = false;
struct Data {bool ok; double floor;};
Data test(int p,double lo,double hi) {
    I u(lo,hi),m=(2+u)/(1+u), V=1+I(p-1)*u;
    bool inner=hi<=p-3;
    assert(inner||lo>=p-3);
    I z=inner ? m*u*(1+I(2*(p-1))/p*u)/(2+I(p)*u) : u*(1+u/p)/(1+u);
    I zm=inner ? (2*root(V)-m)/p:z;
    if(!inner && !contact_only) {
        I w=hi,T=ln(1+w)/2-(2*w+3*sq(w)+I(2)/p*sq(w)*w)/(4*sq(1+w));
        if(T.l<=0)return {false,0};
    }
    if(contact_only) {
        assert(!inner);
        bool ok=z.l>0 && cover_q({p,u,m,z},p%2?-1.:0.,1);
        return {ok,0};  // No quantitative single-state floor in this mode.
    }
    // The physical determinant argument at the maxima onset is >= 2.
    I radial=(m+I(p)*zm)/root(V); I omega=.5;
    if(radial.l>2) {
        I r=radial.l, w=I(2)/(r+root(sq(r)-4));
        omega=sq(w)/2-ln(w);
    }
    I floor=(1+ln(V/(1+u)))/2+omega-sq(m)/4-I(p)*sq(zm+extra)/(2*u);
    if(floor.l<=0||z.l<=0||zm.l<=0)return {false,0};
    double qmin=p%2?-1:0;
    if(!cover_q({p,u,m,z},qmin,1))return {false,0};
    if(!cover_q({p,u,m,I(zm.l,up(zm.h+extra))},qmin,1))return {false,0};
    return {true,floor.l};
}
std::ofstream ledger;
bool tile(int p,double a,double b,int depth,double minwidth) {
    if(a<p-3 && p-3<b)return tile(p,a,p-3,depth,minwidth)&&tile(p,p-3,b,depth,minwidth);
    Data d=test(p,a,b);
    if(d.ok){ledger<<p<<','<<a<<','<<b<<','<<d.floor<<'\n';return true;}
    if(b-a<=minwidth||depth>=20)return false;
    double m=(a+b)/2;
    return tile(p,a,m,depth+1,minwidth)&&tile(p,m,b,depth+1,minwidth);
}
void control(){
    // Compute the same covariance at a single nonzero overlap, enclosing both sides.
    // A strict upper displaced to -0.20 fails mathematically, not just by exhaustion.
    I u=I(9)/7, m=(2+u)/(1+u), q=.5, x=sq(q), t=sq(x), qp=x*t;
    I z=m*u*(1+I(10)/6*u)/(2+6*u), R=1+x, L=u*R*(2+u+u*t)/sq(1+u);
    I T=2/(1+x)+6*u*t/(1+qp)+u*R, Z=m/(1+x)+6*z*t/(1+qp);
    I rate=(sq(m)/2/(1+x)+I(6)/u*sq(z)*t/(1+qp)-sq(Z)/T-ln(1+x*L)/(2*x))/x;
    assert(rate.l>-.20 && rate.h<-.05);
    assert(!negative({6,u,m,z},q,-.20) && negative({6,u,m,z},q,-.05));
}
int main(int argc,char** argv){
    control();
    assert(std::numeric_limits<double>::is_iec559);
    contact_only=(argc==6 && std::string(argv[5])=="--contact");
    if(argc!=5 && !contact_only){std::cerr<<"usage: program p u-left u-right ledger [--contact]\n";return 2;}
    int p=std::stoi(argv[1]);double lo=std::stod(argv[2]), hi=std::stod(argv[3]);
    assert(p>=4 && 0<lo&&lo<hi);
    ledger.open(argv[4]);ledger<<std::setprecision(17)<<"p,u_lo,u_hi,maxima_rate_floor\n";
    bool success=tile(p,lo,hi,0,1./65536);
    std::cout<<p<<" ["<<lo<<','<<hi<<"] "<<(success?"PASS":"INCONCLUSIVE")<<" nodes "<<nodes<<" leaves "<<leaves<<'\n';
    return success?0:1;
}
