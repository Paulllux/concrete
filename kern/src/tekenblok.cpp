// Tekenbepaling voor vier punten tegelijk met AVX2, met een gewone terugval.
#include "tekenblok.h"
#ifdef _MSC_VER
#include <intrin.h>
#endif
// MSVC laat AVX-intrinsics toe zonder doelattribuut; gcc en clang vragen het per functie.
#if defined(__GNUC__) || defined(__clang__)
#define WK_AVX2 __attribute__((noinline,target("avx2")))
#else
#define WK_AVX2 __declspec(noinline)
#endif
#include <immintrin.h>
#include <cstdlib>

namespace wkern::vrij {
bool heeft_avx2() {
#ifndef _MSC_VER
    // libgcc toetst ook of het besturingssysteem de YMM-toestand bewaart.
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && !std::getenv("WKERN_SCALAIR");
#else
    int reg[4];
    __cpuid(reg,1);
    if ((reg[2]&0x18000000)!=0x18000000 || (_xgetbv(0)&6)!=6) return false;
    __cpuidex(reg,7,0);
    if (!(reg[1]&(1<<5))) return false;
    char waarde[8]{};
    std::size_t lengte=0;
    return getenv_s(&lengte,waarde,sizeof waarde,"WKERN_SCALAIR")==0 && !lengte;
#endif
}
WK_AVX2 unsigned tekenblok(const Tekenblok& b,const double x[3],double vlakgrens,double kwadriekgrens) {
    __m256d z=_mm256_setzero_pd(),q=z;
    for (int j=0;j<3;++j) {
        auto u=_mm256_sub_pd(_mm256_set1_pd(x[j]),_mm256_loadu_pd(b.p[j]));
        q=_mm256_add_pd(q,_mm256_mul_pd(u,u));
        z=_mm256_add_pd(z,_mm256_mul_pd(u,_mm256_loadu_pd(b.n[j])));
    }
    auto r=_mm256_add_pd(_mm256_loadu_pd(b.r),_mm256_mul_pd(z,_mm256_loadu_pd(b.k)));
    auto f=_mm256_sub_pd(_mm256_sub_pd(q,_mm256_mul_pd(z,z)),_mm256_mul_pd(r,r));
    auto masker=_mm256_castsi256_pd(_mm256_cmpeq_epi64(
        _mm256_and_si256(_mm256_set1_epi64x(b.vlak),_mm256_set_epi64x(8,4,2,1)),
        _mm256_setzero_si256()));
    f=_mm256_blendv_pd(z,f,masker);
    auto eps=_mm256_blendv_pd(_mm256_set1_pd(vlakgrens),_mm256_set1_pd(kwadriekgrens),masker);
    auto plus=_mm256_cmp_pd(f,eps,_CMP_GT_OQ);
    auto min=_mm256_cmp_pd(f,_mm256_sub_pd(_mm256_setzero_pd(),eps),_CMP_LT_OQ);
    return unsigned(_mm256_movemask_pd(plus)+16*_mm256_movemask_pd(min));
}
}
