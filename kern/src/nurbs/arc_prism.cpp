// Prism on an arc outline (arcs and tangents), optionally with draft, as a directed NURBS shell. The arcs
// become rational quadratic Bézier pieces of at most 90 degrees. With draft the top outline shifts inward with
// the same centers: an arc and its shifted arc together span exactly a conical surface, a line and its parallel
// a plane.
#include "nurbs/arc_prism.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using Piece=revolved::PerimeterPiece;

// Local (u, v, t): outline in (u, v), extruded along t.
struct System {
    char axis;
    P op(double u,double v,double t) const { return axis=='y' ? P{u,t,v} : P{u,v,t}; }
};

Curve piece(const Piece& s,double t,const System& st) {
    const P a=st.op(s.sx,s.sy,t),b=st.op(s.ex,s.ey,t);
    if (!s.arc) return line(a,b);
    require(s.r>0 && std::abs(s.da)>0 && std::abs(s.da)<2*pi,"arc prism: invalid arc");
    const int n=int(std::ceil(std::abs(s.da)/(pi/2)-1e-12));
    const double h=s.da/n,w=dmath::cos(h/2);
    Loop parts;
    P prior=a;
    for (int i=0;i<n;++i) {
        const double m=s.a0+h*(i+0.5),e=s.a0+h*(i+1);
        const P middle=st.op(s.cx+s.r/w*dmath::cos(m),s.cy+s.r/w*dmath::sin(m),t);
        const P end=i+1==n?b:st.op(s.cx+s.r*dmath::cos(e),s.cy+s.r*dmath::sin(e),t);
        parts.push_back(bezier({prior,middle,end},{1,w,1}));
        prior=end;
    }
    return parts.size()==1?parts.front():chain(parts);
}
}

std::optional<Solid> arc_prism(const revolved::ArcPrismShape& v) {
    if (v.crown) return {};
    require(v.lower.size()==v.upper.size() && v.lower.size()>=2 && v.z1>v.z0,"arc prism: unequal outlines");
    const System st{v.axis};
    // The map (u, v, t) -> (u, t, v) is a reflection: then all senses reverse.
    const bool mirror=v.axis=='y';
    Solid g;
    Loop lower,upper;
    for (std::size_t i=0;i<v.lower.size();++i) {
        const auto& a=v.lower[i];
        const auto& b=v.upper[i];
        require(a.arc==b.arc && (!a.arc || (a.cx==b.cx && a.cy==b.cy && std::abs(a.da-b.da)<1e-12)),
            "arc prism: top and bottom outline do not match");
        auto k=piece(a,v.z0,st),q=piece(b,v.z1,st);
        if (a.arc) g.append(ruled(k,q),mirror);
        else {
            Loop side_ix{k,line(k.p.back(),q.p.back()),times(q),line(q.p.front(),k.p.front())};
            g.face(mirror?times(side_ix):side_ix);
        }
        lower.push_back(k);
        upper.push_back(q);
    }
    g.face(mirror?lower:times(lower));
    g.face(mirror?times(upper):upper);
    g.check();
    return g;
}
}
