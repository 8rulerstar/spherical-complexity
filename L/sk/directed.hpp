#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>

namespace cert {
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
inline double up(double x) {
    assert(std::isfinite(x));
    if (x==0) return std::numeric_limits<double>::denorm_min();
    auto bits=std::bit_cast<uint64_t>(x);
    return std::bit_cast<double>(x>0?bits+1:bits-1);
}
inline double down(double x) { return -up(-x); }
struct I {
    double l,h;
    I(double x=0): l(x),h(x) {}
    I(double a,double b): l(a),h(b) {assert(a<=b);}
    double mag() const {return std::max(-l,h);}
    double middle() const {return (l+h)*.5;}
    double radius_from(double z) const {return up(std::max(z-l,h-z));}
};
inline I operator+(I a,I b) {return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a) {return {-a.h,-a.l};}
inline I operator-(I a,I b) {return a+(-b);}
inline I operator*(I a,I b) {
    std::array<double,4> t={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {down(*std::min_element(t.begin(),t.end())),up(*std::max_element(t.begin(),t.end()))};
}
inline I inv(I x) {assert(x.l>0 || x.h<0);return {down(1/x.h),up(1/x.l)};}
inline I operator/(I a,I b) {return a*inv(b);}
inline I sq(I a) {
    const double upper=a.mag(), lower=std::max(0.,std::max(a.l,-a.h));
    return {lower==0?0:down(lower*lower),up(upper*upper)};
}
inline I sqrtI(I a) {assert(a.l>=0);return {down(std::sqrt(a.l)),up(std::sqrt(a.h))};}
inline I absI(I a) {return {std::max(0.,std::max(a.l,-a.h)),a.mag()};}
inline I dec(double nearest) {return {down(nearest),up(nearest)};}
inline I fromStr(const std::string& s) {return dec(std::stod(s));}
inline std::array<I,129> logs;
inline I log_at(double x) {
    assert(x>0);
    int k;
    double u=2*std::frexp(x,&k);
    int j=static_cast<int>((u-1)*128);
    I z=I(u-(1+j/128.0))/I(1+j/128.0);
    // z in [0, 1/128]. Alternating terms through order 8.
    I p=I(-1)/8;
    for (int n=7;n>=1;n--) p=I(n%2?1:-1)/I(n)+z*p;
    double omitted=0x1p-63; // z^9/9 <= 2^-63 / 9
    return logs[j]+I(k-1)*logs[128]+z*p+I(0,omitted);
}
inline I logI(I x) {return {log_at(x.l).l,log_at(x.h).h};}

template<int N> struct AD {
    I val;
    std::array<I,N> d{};
    AD(I v=I(0)):val(v) {}
    AD(double v):val(v) {}
    static AD var(I x,int i) {AD z(x);z.d[i]=1;return z;}
};
template<int N> AD<N> operator+(AD<N> a,AD<N> b){
    AD<N> z(a.val+b.val);
    for(int i=0;i<N;i++) z.d[i]=a.d[i]+b.d[i];
    return z;
}
template<int N> AD<N> operator-(AD<N> a){
    AD<N> z(-a.val);for(int i=0;i<N;i++) z.d[i]=-a.d[i];return z;
}
template<int N> AD<N> operator-(AD<N> a,AD<N> b){return a+(-b);}
template<int N> AD<N> operator*(AD<N> a,AD<N> b){
    AD<N> z(a.val*b.val);
    for(int i=0;i<N;i++) z.d[i]=a.val*b.d[i]+b.val*a.d[i];
    return z;
}
template<int N> AD<N> operator/(AD<N> a,AD<N> b){
    I iv=inv(b.val);
    AD<N> z(a.val*iv);
    for(int i=0;i<N;i++) z.d[i]=(a.d[i]-z.val*b.d[i])*iv;
    return z;
}
template<int N> AD<N> sq(AD<N> a){AD<N> z(sq(a.val));for(int i=0;i<N;i++)z.d[i]=I(2)*a.val*a.d[i];return z;}
template<int N> AD<N> logI(AD<N> a){AD<N> z(logI(a.val));I iv=inv(a.val);for(int i=0;i<N;i++)z.d[i]=a.d[i]*iv;return z;}
}
