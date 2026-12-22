#pragma once
// Sign block: signs of plane and quadric distances for four points at once.
#include "core/types.h"

namespace wkern::freeform {
struct SignBlock {
    double p[3][4]{},n[3][4]{},r[4]{},k[4]{};
    int face=0;
    double distance=1,normal=1,slope=1;
};
bool has_avx2();
// Two masks per group of four. No bit means still to be determined.
unsigned sign_block(const SignBlock& b,const double x[3],double face_bound,double quadric_bound);
}
