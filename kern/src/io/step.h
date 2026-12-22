#pragma once
// STEP output (AP214).
#include "core/types.h"

namespace wkern {
// AP214 in mm. A face that cannot be bounded unambiguously refuses the whole file.
namespace body_sweep {struct Shell;}
double write_step(const body_sweep::Shell&,const std::string& path);
void write_step(const BRep& bound,const std::string& path);
namespace nurbs { struct Solid; }
void write_step(const nurbs::Solid& bound,const std::string& path);
void write_step_open(const nurbs::Solid& bound,const std::string& path); // open sheet solid
// The same output as text (no file).
std::string step_text(const BRep& bound);
std::string step_text(const nurbs::Solid& bound);
}
