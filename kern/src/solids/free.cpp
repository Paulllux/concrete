// Free route: build, check, volume and mesh of a solid via the specialized builders.
#include "solids/free.h"
#include "solids/coaxial.h"
#include "solids/torus_group.h"
#include "solids/bend.h"
#include "solids/ring_section.h"
#include "solids/meridian.h"
#include "solids/crossing_cylinders.h"
#include "solids/parallel_cylinders.h"
#include "solids/pass_through.h"
#include "solids/triple_cross.h"
#include "solids/triple_section.h"
#include "solids/rounded_block.h"
#include "solids/boxes.h"
#include "solids/bores.h"
#include "solids/box_ball.h"
#include "solids/takeover.h"
#include "solids/merge_shells.h"
#include "solids/cross_chart.h"
#include "solids/rotated_blocks.h"
#include "solids/cut_edges.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern {
std::size_t num_vertices(const BRep& b) {
    if (b.freeform && b.freeform->ring_section) return freeform::ring_nodes(b);
    if (b.freeform && b.freeform->polytope) return freeform::poly_knots(b);
    if (b.freeform && b.freeform->cut_bound) return freeform::edge_nodes(b);
    return b.freeform ? b.freeform->knots.size() : b.points.size() + b.round.size() + b.exact.size();
}
namespace freeform {
namespace i = algebra::volume;

BRep build(const std::vector<Operation>& ops) {
    if (ops.empty() || ops[0].kind!=OpKind::base) throw std::invalid_argument("base missing");
    const auto& d=ops[0].rotation;
    bool local=true,nested=false;
    for (std::size_t j=1;j<ops.size();++j) {
        const auto& b=ops[j];
        nested|=b.kind==OpKind::section;
        if (b.kind==OpKind::base || b.unit!=ops[0].unit) throw std::invalid_argument("invalid sequence");
        if (b.kind!=OpKind::fillet_all && (bool(d)!=bool(b.rotation) || (d && !(*d==*b.rotation)))) {
            local=false;
        }
    }
    // The display applies only a single common rotation.
    if (d && d->inner) local=false;
    std::optional<BRep> out;
    if (std::any_of(ops.begin(),ops.end(),[](auto& b){return bool(b.fine);})) {
        if (auto p=cut_edge(ops,local)) return std::move(*p);
        throw Unsupported("mixed grids");
    }
    if (local && ops.size()>1 && ops.back().shape==Shape::torus) {
        if (auto p=round_plate(ops)) {
            p->freeform->unit=ops[0].unit;
            p->freeform->rotation=d;
            return std::move(*p);
        }
    }
    if (!local) {
        if (auto p=bend(ops)) return std::move(*p);
        if (auto p=ring_section(ops)) return std::move(*p);
    }
    if (ops.size()>1 && std::any_of(ops.begin(),ops.end(),[](auto& b) {
        return b.shape==Shape::torus && b.radius<=b.end_radius;
    })) throw Unsupported("unknown combination with torus pole");
    if (auto p=torus_group(ops,local)) return std::move(*p);
    if (nested) {
        if (local) if (auto p=meridian(ops)) return std::move(*p);
        if (local) try {
            if (auto p=takeover(ops)) return std::move(*p);
        } catch (const Unsupported&) {
            // The cut chart can also work outside the local bounds of the mold.
        }
        if (auto p=rotated_block(ops)) return std::move(*p);
        if (auto p=cut_edge(ops,local)) return std::move(*p);
        throw Unsupported("surface outside the cut chart of an intersection");
    }
    if (!local) {
        if (auto p=rotated_block(ops)) return std::move(*p);
        if (auto p=cut_edge(ops,false)) return std::move(*p);
        throw Unsupported("different local rotations");
    }
    try {
        if (!ops[0].axis_placement) {
            out=revolution(ops);
            if (!out) out=meridian(ops);
            if (!out) out=parallel(ops);
        }
        if (!out) out=feedthrough(ops);
        if (!out) try { out=cross(ops); }
        catch (const cross_face::CapSlice&) {
            if (ops[0].axis_placement) throw;
            out=together(ops);
            if (!out) throw;
        }
        if (!out) out=triple_crossing(ops);
        if (!out) out=triple_section(ops);
        if (!out) out=round_block(ops);
        if (!out) out=boxes(ops);
        if (!out) out=bore(ops);
        if (!out) out=sphere_hole(ops);
        if (!out) out=takeover(ops);
        if (!out) out=together(ops);
    } catch (const Unsupported&) {
        if (auto p=cut_edge(ops,true)) return std::move(*p);
        throw;
    }
    if (!out) out=cut_edge(ops,true);
    if (!out) throw Unsupported("combination of free surfaces");
    out->freeform->unit=ops[0].unit;
    out->freeform->rotation=d;
    out->freeform->axis_placement=ops[0].axis_placement;
    return std::move(*out);
}

Fraction volume(const BRep& b) {
    auto& g=*b.freeform;
    const auto e=BigInt(g.unit)*1000;
    const auto divisor=e*e*e;
    const auto proof=i::round(g.compute,divisor);
    const auto& v=proof.range;
    const auto width=v.high-v.low;
    const auto error=width.sign() ? std::nextafter(round_off(width,v.denominator*divisor*2),INFINITY) : 0.;
    return {0,0,proof.value,error};
}

std::string check(const BRep& b) {
    const auto& g=*b.freeform;
    if (b.place) return "non-manifold";
    if (g.ring_section) return check_ring_section(b);
    if (g.polytope) return check_polytope(b);
    if (g.cut_bound) return check_cut_edge(b);
    auto& h=b.half_edges;
    if (h.size()!=2*b.edges.size()) return "number of half-edges";
    std::vector<bool> visited(h.size()), loop(b.loops.size()), point(g.knots.size()), face(b.faces.size());
    for (Id j=0;j<b.edges.size();++j) {
        auto& e=b.edges[j];
        if (e.a>=point.size() || e.b>=point.size() || e.forward>=h.size() || e.back>=h.size() ||
            e.forward==e.back || h[e.forward].begin!=e.a || h[e.back].begin!=e.b ||
            h[e.forward].opposite!=e.back || h[e.back].opposite!=e.forward ||
            h[e.forward].edge!=j || h[e.back].edge!=j) return "free edge";
        if (e.curve.definition!=none && e.curve.definition>=g.curves.size()) return "unknown curve";
    }
    for (Id k=0;k<b.shells.size();++k) {
        if (b.shells[k].faces.empty()) return "shell without face";
        for (auto f:b.shells[k].faces) {
            if (f>=face.size() || face[f]) return "free shell reference";
            face[f]=true;
            auto& v=b.faces[f];
            auto d=v.surface.definition;
            if (v.shell!=k || d>=g.surfaces.size() || (v.sense!=1 && v.sense!=-1)) return "free surface";
            for (auto l:v.loops) {
                if (l>=loop.size() || loop[l] || b.loops[l].face!=f) return "free loop reference";
                loop[l]=true;
                Id start=b.loops[l].begin, j=start;
                do {
                    if (j>=h.size() || visited[j] || h[j].loop!=l) return "broken free loop";
                    visited[j]=true;
                    Id a=h[j].begin, n=h[j].next;
                    if (n>=h.size() || h[n].begin!=h[h[j].opposite].begin) return "open free loop";
                    auto cap=g.caps.find(d);
                    if (cap!=g.caps.end() && !cap->second.local.count(a)) return "no cap node";
                    const auto& p=cap!=g.caps.end() ? cap->second.local.at(a) : g.knots[a];
                    if (g.radians.count(d) ? !on_radial(g,d,a) : !algebra::on_surface(g.surfaces[d],p))
                        return "free node off the surface";
                    point[a]=true;
                    j=n;
                } while (j!=start);
            }
        }
    }
    for (auto row:{&visited,&loop,&point,&face})
        if (std::find(row->begin(),row->end(),false)!=row->end()) return "isolated free boundary piece";
    return {};
}

Mesh triangulate(const BRep& b) {
    auto& g=*b.freeform;
    if (b.faces.empty()) {
        Mesh empty;
        empty.empty_solid=true;
        return empty;
    }
    Mesh n=g.mesh(b);
    if (g.axis_placement) for (int j=0;j<3;++j) {
        double x=round_off(g.axis_placement->origin[j],g.axis_placement->denominator);
        for (auto& p:n.samples) p[j]+=x;
    }
    if (g.unit!=1) for (auto& p:n.samples) for (auto& x:p) x/=double(g.unit);
    // The common rigid motion stays symbolic until the display.
    if (g.rotation) {
        double t[10];
        for (int j=0;j<10;++j) t[j]=std::stod(g.rotation->numbers[j]);
        const auto l=dmath::hypot(t[0],t[1],t[2]);
        if (!(l>0)) throw std::invalid_argument("zero rotation axis");
        for (int j=0;j<3;++j) t[j]/=l;
        const double a=t[3]*pi_d/180, c=dmath::cos(a), s=dmath::sin(a);
        for (auto& p:n.samples) {
            auto q=p;
            double dot=0;
            for (int j=0;j<3;++j) { q[j]-=t[j+4]*1000; dot+=q[j]*t[j]; }
            for (int j=0;j<3;++j) {
                int u=(j+1)%3,v=(j+2)%3;
                p[j]=1000*(t[j+4]+t[j+7])+c*q[j]+s*(t[u]*q[v]-t[v]*q[u])+(1-c)*dot*t[j];
            }
        }
    }
    return n;
}
}
}
