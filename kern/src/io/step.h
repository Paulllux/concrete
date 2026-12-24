#pragma once
// STEP output (AP214).
#include "core/types.h"

#include <array>
#include <memory>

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

// Several solids in one file: a product for every solid, used under a name wherever it stands, so that copies are there once.
namespace feat { struct Skin; }
class StepAssembly {
public:
    explicit StepAssembly(const std::string& name);
    ~StepAssembly();
    StepAssembly(const StepAssembly&)=delete;
    StepAssembly& operator=(const StepAssembly&)=delete;
    std::size_t part(const std::string& name,const BRep&);
    std::size_t part(const std::string& name,const nurbs::Solid&);
    std::size_t part(const std::string& name,const feat::Skin&);
    // The origin, z axis and x axis of the part in the assembly.
    void use(std::size_t part,const std::string& name,std::array<double,3> o,std::array<double,3> z,std::array<double,3> x);
    void write(const std::string& path); // once
private:
    struct Inner;
    std::unique_ptr<Inner> b_;
};
}
