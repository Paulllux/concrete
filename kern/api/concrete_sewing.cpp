// Loose faces sewn into shells and solids (see concrete.h; the sewing itself: src/boolean/sewing.h).
#include "concrete_parity.h"
#include "../src/boolean/sewing.h"
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace concrete {
using namespace parity;
namespace rb=wkern::rolling_ball;
namespace {
Sewn sewn(const std::vector<rb::Piece>& faces,double tolerance) {
    auto r=wkern::sewing::sew(faces,tolerance);
    Sewn out;
    out.moved=r.moved;
    out.left_out=std::move(r.left_out);
    for (auto& a:r.apart) out.apart.push_back({a.a,a.b,a.distance,a.reason});
    for (auto& s:r.shells) {
        nurbs::Solid g=rb::solid(s.hull);
        if (s.closed() && g.measure_and_triangulate(false,true).m.v<0) {
            for (auto& f:s.hull.faces) rb::turn(f);
            g=rb::solid(s.hull);
        }
        SewnShell shell;
        shell.face=std::move(s.face);
        for (int e:s.free) shell.free_edges.push_back(api(s.hull.edges[std::size_t(e-1)].k));
        shell.solid=free_solid(std::move(g),!s.closed());
        out.shells.push_back(std::move(shell));
    }
    return out;
}
}

Sewn sew_faces(const std::vector<LooseFace>& faces,double tolerance) {
    return capture("sew faces",[&]{
        std::vector<rb::Piece> all;
        for (auto& f:faces) {
            const std::string what="face "+std::to_string(all.size());
            rb::Piece p{kernel(f.surface,what),f.sense,{}};
            for (auto& l:f.loops) { // the ends of its curves may lie apart: that is for the sewing to judge
                auto& loop=p.loops.emplace_back();
                for (auto& k:l) loop.push_back(kernel(k));
            }
            all.push_back(std::move(p));
        }
        return sewn(all,tolerance);
    });
}
Sewn sew_faces(const std::vector<Solid>& solids,double tolerance) {
    return capture("sew faces",[&]{
        std::vector<rb::Piece> all;
        for (auto& s:solids) {
            const auto& g=shape(s,"sew faces");
            for (auto& f:g.fields) {
                rb::Piece p;
                p.d=wkern::patches::surface_of(f,p.sense);
                for (auto& l:f.loops) {
                    auto& loop=p.loops.emplace_back();
                    for (int id:l) {
                        const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
                        loop.push_back(id>0?k:nurbs::times(k));
                    }
                }
                all.push_back(std::move(p));
            }
        }
        return sewn(all,tolerance);
    });
}
}
