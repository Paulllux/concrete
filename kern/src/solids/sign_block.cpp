// Sign determination for four points at once with AVX2, with a plain fallback.
#include "solids/sign_block.h"
#if defined(__x86_64__) || defined(_M_X64)
#ifdef _MSC_VER
#include <intrin.h>
#endif
// MSVC allows AVX intrinsics without a target attribute; gcc and clang need it per function.
#if defined(__GNUC__) || defined(__clang__)
#define WK_AVX2 __attribute__((noinline,target("avx2")))
#else
#define WK_AVX2 __declspec(noinline)
#endif
#include <immintrin.h>
#include <cstdlib>

namespace wkern::freeform {
bool has_avx2() {
#ifndef _MSC_VER
    // libgcc also checks whether the operating system saves the YMM state.
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && !std::getenv("WKERN_SCALAR");
#else
    int reg[4];
    __cpuid(reg,1);
    if ((reg[2]&0x18000000)!=0x18000000 || (_xgetbv(0)&6)!=6) return false;
    __cpuidex(reg,7,0);
    if (!(reg[1]&(1<<5))) return false;
    char value[8]{};
    std::size_t length=0;
    return getenv_s(&length,value,sizeof value,"WKERN_SCALAR")==0 && !length;
#endif
}
WK_AVX2 unsigned sign_block(const SignBlock& b,const double x[3],double face_bound,double quadric_bound) {
    __m256d z=_mm256_setzero_pd(),q=z;
    for (int j=0;j<3;++j) {
        auto u=_mm256_sub_pd(_mm256_set1_pd(x[j]),_mm256_loadu_pd(b.p[j]));
        q=_mm256_add_pd(q,_mm256_mul_pd(u,u));
        z=_mm256_add_pd(z,_mm256_mul_pd(u,_mm256_loadu_pd(b.n[j])));
    }
    auto r=_mm256_add_pd(_mm256_loadu_pd(b.r),_mm256_mul_pd(z,_mm256_loadu_pd(b.k)));
    auto f=_mm256_sub_pd(_mm256_sub_pd(q,_mm256_mul_pd(z,z)),_mm256_mul_pd(r,r));
    auto mask=_mm256_castsi256_pd(_mm256_cmpeq_epi64(
        _mm256_and_si256(_mm256_set1_epi64x(b.face),_mm256_set_epi64x(8,4,2,1)),
        _mm256_setzero_si256()));
    f=_mm256_blendv_pd(z,f,mask);
    auto eps=_mm256_blendv_pd(_mm256_set1_pd(face_bound),_mm256_set1_pd(quadric_bound),mask);
    auto plus=_mm256_cmp_pd(f,eps,_CMP_GT_OQ);
    auto min=_mm256_cmp_pd(f,_mm256_sub_pd(_mm256_setzero_pd(),eps),_CMP_LT_OQ);
    return unsigned(_mm256_movemask_pd(plus)+16*_mm256_movemask_pd(min));
}
}
#else
#include <cstdlib>
namespace wkern::freeform {
bool has_avx2() { return false; }
unsigned sign_block(const SignBlock&,const double[3],double,double) { std::abort(); } // never called without AVX2
}
#endif
