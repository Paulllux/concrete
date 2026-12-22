// Sweep of a planar profile along a path: solid, mesh and STEP.
#include "features/profile_sweep.h"
#include "features/output.h"

namespace wkern::sweep {
using namespace feat;
using feat::Loop;

Solid build(const Recipe& o, bool with_step) {
    if (o.addition) {
        if (o.kind=="schroeflijn" && o.addition->shape=="cyl")
            throw Unsupported("section of helical tube and bar not proven in closed form");
        throw Unsupported("union after sweep not supported");
    }
    Solid l;
    if (o.kind=="schroeflijn") {
        helix(o,l.model,l.mesh,with_step);
        return l;
    }
    if (o.orientation!="loodrecht" || o.ending!="vlak")
        throw Unsupported("perpendicular profile and flat ends required");
    if (o.kind=="veelhoekpad" && o.end_profile.empty()) polygon_path(o,l.model);
    else if (!o.end_profile.empty()) varying(o,l.model);
    else throw Unsupported("sweep path outside the range of the build routes");
    if (!with_step) l.mesh=Skin(l.model).mesh(true);
    return l;
}

// STEP for the constant section. The turn-edge route has already built the partial revolution. Use short
// circular arcs (at most 90°) on every parallel.
Model arc_model(const Recipe& o) {
    auto require=[](bool ok) {
        if (!ok) throw Unsupported("STEP: profile or axis of the partial revolution out of range");
    };
    require(o.kind=="boog" && o.path.size()==2 && o.path[0]==P{} && o.path[1]==axis(2) &&
        o.degrees>0 && o.degrees<360 && !o.profile.empty() && o.end_profile.empty());
    // The turn-edge route subtracts the holes with a planar boolean. The loops are directly usable only if that
    // operation leaves them intact.
    if (o.profile.front().radius>0) require(o.profile.size()==1);
    else {
        require(o.profile.size()<=2);
        const auto& outer=o.profile.front().points;
        for (std::size_t i=0;i<o.profile.size();++i) {
            const auto& p=o.profile[i].points;
            require(p.size()==4 && o.profile[i].radius==0);
            for (int j=0;j<4;++j) {
                const P a=p[(j+1)%4]-p[j], b=p[(j+2)%4]-p[(j+1)%4];
                require(a[0]*a[2]==0 && cross(a,b)[1]!=0);
                if (i) for (int k:{0,2}) {
                    require(std::min(outer[0][k],outer[2][k])<p[j][k] &&
                        p[j][k]<std::max(outer[0][k],outer[2][k]));
                }
            }
        }
    }
    std::vector<P> directions{axis(0)};
    for (int i=1;i<=4;++i) {
        const bool last=o.degrees<=90*i;
        const R h=last ? o.degrees-90*(i-1) : R(90);
        const P x=directions.back(), y=cross(axis(2),x);
        directions.push_back(h==90 ? y : x*cos(h*pi()/180)+y*sin(h*pi()/180));
        if (last) break;
    }
    Model m;
    std::vector<Loop> begin,end;
    for (const auto& loop:o.profile) {
        const bool hole=!begin.empty(), round=loop.radius>0;
        const P c=loop.points.at(0);
        const R r=loop.radius;
        auto p=loop.points;
        if (round) {
            require(p.size()==1 && c[0]>r);
            p={c+r*axis(0),c+r*axis(2),c-r*axis(0),c-r*axis(2)};
        }
        // The start loop has outward normal -y. A hole runs the other way.
        R is_double;
        for (std::size_t j=0;j<p.size();++j) {
            require(p[j][0]>0 && p[j][1]==0);
            is_double=is_double-cross(p[j],p[(j+1)%p.size()])[1];
        }
        require(is_double!=0);
        if ((is_double<0)!=hole) std::reverse(p.begin(),p.end());
        auto slice=[&](const P& u) {
            Loop l;
            auto rotate=[&](const P& q){return q[0]*u+q[2]*axis(2);};
            for (auto& q:p) l.push_back(round ? arc(rotate(q),rotate(c)) : LoopEdge(rotate(q)));
            return l;
        };
        auto a=slice(directions.front());
        begin.push_back(a);
        for (std::size_t i=1;i<directions.size();++i) {
            auto b=slice(directions[i]);
            for (std::size_t j=0;j<p.size();++j) {
                const auto k=(j+1)%p.size();
                Loop l{arc(a[j].p,p[j][2]*axis(2)),b[j],arc(b[k].p,p[k][2]*axis(2)),a[k]};
                if (round) m.torus(std::move(l),c[2]*axis(2),axis(2),c[0],r);
                else if (p[j][2]==p[k][2]) m.face(std::move(l));
                else if (p[j][0]==p[k][0]) m.cylinder(std::move(l),{},axis(2),p[j][0]);
                else require(false);
            }
            a=std::move(b);
        }
        end.push_back(times(a));
    }
    m.face(begin.front(),{begin.begin()+1,begin.end()});
    m.face(end.front(),{end.begin()+1,end.end()});
    return m;
}
} // namespace wkern::sweep
