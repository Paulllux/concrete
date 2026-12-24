#pragma once
// Two doubles at a time. Every lane is an IEEE operation of its own, so the results have the bits of the same code on single doubles.
#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#elif defined(__aarch64__)
#include <arm_neon.h>
#endif

namespace wkern::lanes {
struct Two {
#if defined(__SSE2__) || defined(_M_X64)
    __m128d v;
    Two():v(_mm_setzero_pd()) {}
    Two(__m128d x):v(x) {}
    Two(double k):v(_mm_set1_pd(k)) {}
    Two(double a,double b):v(_mm_set_pd(b,a)) {}
    static Two load(const double* p) { return _mm_loadu_pd(p); }             // p[0], p[1]
    static Two load(const double* a,const double* b) { return _mm_loadh_pd(_mm_load_sd(a),b); }
    double low() const { return _mm_cvtsd_f64(v); }
    double high() const { return _mm_cvtsd_f64(_mm_unpackhi_pd(v,v)); }
    friend Two operator+(Two a,Two b) { return _mm_add_pd(a.v,b.v); }
    friend Two operator-(Two a,Two b) { return _mm_sub_pd(a.v,b.v); }
    friend Two operator*(Two a,Two b) { return _mm_mul_pd(a.v,b.v); }
    friend Two operator/(Two a,Two b) { return _mm_div_pd(a.v,b.v); }
#elif defined(__aarch64__)
    float64x2_t v;
    Two():v(vdupq_n_f64(0)) {}
    Two(float64x2_t x):v(x) {}
    Two(double k):v(vdupq_n_f64(k)) {}
    Two(double a,double b):v(vsetq_lane_f64(b,vdupq_n_f64(a),1)) {}
    static Two load(const double* p) { return vld1q_f64(p); }
    static Two load(const double* a,const double* b) { return {*a,*b}; }
    double low() const { return vgetq_lane_f64(v,0); }
    double high() const { return vgetq_lane_f64(v,1); }
    friend Two operator+(Two a,Two b) { return vaddq_f64(a.v,b.v); }
    friend Two operator-(Two a,Two b) { return vsubq_f64(a.v,b.v); }
    friend Two operator*(Two a,Two b) { return vmulq_f64(a.v,b.v); }
    friend Two operator/(Two a,Two b) { return vdivq_f64(a.v,b.v); }
#else
    double a=0,b=0;
    Two() {}
    Two(double k):a(k),b(k) {}
    Two(double x,double y):a(x),b(y) {}
    static Two load(const double* p) { return {p[0],p[1]}; }
    static Two load(const double* x,const double* y) { return {*x,*y}; }
    double low() const { return a; }
    double high() const { return b; }
    friend Two operator+(Two p,Two q) { return {p.a+q.a,p.b+q.b}; }
    friend Two operator-(Two p,Two q) { return {p.a-q.a,p.b-q.b}; }
    friend Two operator*(Two p,Two q) { return {p.a*q.a,p.b*q.b}; }
    friend Two operator/(Two p,Two q) { return {p.a/q.a,p.b/q.b}; }
#endif
};
// Four floats at a time.
struct Four {
#if defined(__SSE2__) || defined(_M_X64)
    __m128 v;
    Four(__m128 x):v(x) {}
    Four(float k):v(_mm_set1_ps(k)) {}
    static Four load(const float* p) { return _mm_load_ps(p); }              // aligned to 16 bytes
    void store(float* p) const { _mm_store_ps(p,v); }
    friend Four operator+(Four a,Four b) { return _mm_add_ps(a.v,b.v); }
    friend Four operator-(Four a,Four b) { return _mm_sub_ps(a.v,b.v); }
    friend Four operator*(Four a,Four b) { return _mm_mul_ps(a.v,b.v); }
    friend Four larger(Four a,Four b) { return _mm_max_ps(a.v,b.v); }
#else
    float v[4];
    Four(float a,float b,float c,float d):v{a,b,c,d} {}
    Four(float k):v{k,k,k,k} {}
    static Four load(const float* p) { return {p[0],p[1],p[2],p[3]}; }
    void store(float* p) const { for (int i=0;i<4;++i) p[i]=v[i]; }
    template<class F> static Four each(const Four& a,const Four& b,F f) { return {f(a.v[0],b.v[0]),f(a.v[1],b.v[1]),f(a.v[2],b.v[2]),f(a.v[3],b.v[3])}; }
    friend Four operator+(const Four& a,const Four& b) { return each(a,b,[](float x,float y) { return x+y; }); }
    friend Four operator-(const Four& a,const Four& b) { return each(a,b,[](float x,float y) { return x-y; }); }
    friend Four operator*(const Four& a,const Four& b) { return each(a,b,[](float x,float y) { return x*y; }); }
    friend Four larger(const Four& a,const Four& b) { return each(a,b,[](float x,float y) { return x>y ? x:y; }); }
#endif
};
// A point: x and y in one pair, z in the other.
struct Three {
    Two xy,z;
    Three() {}
    Three(Two p,Two q):xy(p),z(q) {}
    template<class P> explicit Three(const P& p):xy(p.x,p.y),z(p.z) {}
    template<class P> P point() const { return {xy.low(),xy.high(),z.low()}; }
    friend Three operator+(const Three& a,const Three& b) { return {a.xy+b.xy,a.z+b.z}; }
    friend Three operator-(const Three& a,const Three& b) { return {a.xy-b.xy,a.z-b.z}; }
    friend Three operator*(const Three& a,Two k) { return {k*a.xy,k*a.z}; }       // k: the same number twice
    friend double dot(const Three& a,const Three& b) { const Two p=a.xy*b.xy; return p.low()+p.high()+(a.z*b.z).low(); }
    double x() const { return xy.low(); }
    double y() const { return xy.high(); }
};
}
