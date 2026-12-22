// A solid of the general B-rep cut along the boundaries of other solids (see patches.h; the algorithm is in cells.h).
#include "boolean/cells.h"
#include "boolean/patches.h"
#include <cstddef>
#include <utility>
#include <vector>

namespace wkern::patches {
namespace {
using nurbs::Solid;
struct General {
    static bool apart(const Solid& a,const Solid& b) { return separated(a,b); }
    static Solid both(const Solid& a,const Solid& b) { return cut(a,b,'*'); }
    static Solid without(const Solid& a,const Solid& b) { return cut(a,b,'-'); }
    static bool empty(const Solid& s) { return s.fields.empty(); }
    static std::pair<double,double> volume(const Solid& s) {
        const auto m=s.measure_and_triangulate(false).m;
        return {m.v,m.dv+s.deviation*m.a};
    }
private:
    static Solid cut(const Solid& a,const Solid& b,char kind) {
        Options options;
        options.parts=true;
        return boolean(a,b,kind,options);
    }
};
}

std::vector<Cell> cells(const Solid& a,const std::vector<Solid>& tools) {
    std::vector<Cell> out{{a,std::vector<bool>(tools.size(),false)}};
    for (std::size_t i=0;i<tools.size();++i) out=pieces::divided(out,tools[i],i,General());
    return out;
}
}
