#include "blend/rolling_ball.h"
#include "offset/offset.h"
#include "boolean/patches.h"
#include "route/recipe.h"
#include "route/input_check.h"
#include "core/recipe_json.h"
#include "core/threads.h"
#include "io/step.h"
#include "solids/free.h"
#include "solids/takeover.h"
#include <chrono>
#include <cstdio>
#include <exception>
#include <optional>
#include <vector>
#include <string>

// The "round" route: the solid from the exact kernel, then the fillets in order.
namespace wkern::rolling_ball {
namespace {
std::string json(const parameters::W& w) {
    switch (w.kind) {
    case '"': {
        std::string s="\"";
        for (char c:w.s) { if (c=='"' || c=='\\') s+='\\'; s+=c; }
        return s+"\"";
    }
    case '[': {
        std::string s="[";
        for (std::size_t i=0;i<w.a.size();++i) { if (i) s+=','; s+=json(w.a[i]); }
        return s+"]";
    }
    case '{': {
        std::string s="{";
        for (std::size_t i=0;i<w.o.size();++i) {
            if (i) s+=',';
            parameters::W k; k.kind='"'; k.s=w.o[i].first;
            s+=json(k)+":"+json(w.o[i].second);
        }
        return s+"}";
    }
    default: return w.s;
    }
}
double number(const parameters::W& w) {
    require(w.kind=='#',"fillet: number expected");
    return std::stod(w.s);
}
P point(const parameters::W& w) {
    require(w.kind=='[' && w.a.size()==3,"fillet: point with three numbers expected");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}

// A solid (exact B-rep or nurbs shell) via its own STEP as hull (as text, no file).
template<class L> Hull as_hull(const L& b,bool multiple=false) {
    return read_step_text(step_text(b),multiple);
}
// Tangency by construction in the hull h of the exact solid b: a rounding there touches the walls on its integer surfaces
// (n.a = 0 and (n.p - d)^2 = r^2 n.n), mostly not in the doubles of the hull (0.35 is not a double). The STEP text keeps the
// order of the faces. Only for bodies whose faces all have such a surface, in one common chart.
void exact_touch(Hull& h,BRep b) {
    if (!b.freeform) {
        BRep source=std::move(b);
        b=BRep{};
        b.freeform=std::make_shared<freeform::Geometry>();
        freeform::adopt_bound(b,source,{},false);
    }
    const auto& s=*b.freeform;
    if (s.polytope || s.cut_bound || !s.charts.empty() || !s.radians.empty() || !s.caps.empty() || h.faces.size()!=b.faces.size()) return;
    using algebra::BigInt;
    using algebra::Kind;
    auto face=[&](Id half) { return std::size_t(b.loops[b.half_edges[half].loop].face); };
    for (auto& e:b.edges) {
        std::size_t p=face(e.forward),c=face(e.back);
        auto on=[&](std::size_t f) -> const algebra::Surface& { return s.surfaces.at(b.faces[f].surface.definition); };
        if (on(p).kind!=Kind::plane) std::swap(p,c);
        const auto &P0=on(p),&C=on(c);
        if (P0.kind!=Kind::plane || C.kind!=Kind::cylinder || h.faces[p].d.kind!=Surface::plane || h.faces[c].d.kind!=Surface::cylinder) continue;
        BigInt lean=0,distance=BigInt(0)-P0.d,length=0;
        for (int k=0;k<3;++k) {
            const BigInt n=P0.axis[k];
            lean=lean+n*BigInt(C.axis[k]); distance=distance+n*BigInt(C.p[k]); length=length+n*n;
        }
        if (lean.sign() || (distance*distance-BigInt(C.r)*BigInt(C.r)*length).sign()) continue;
        if (!touch_exactly(analytic(h.faces[p].d,h.faces[p].sense),analytic(h.faces[c].d,h.faces[c].sense)))
            h.touch.push_back({h.faces[c].d,h.faces[p].d});
    }
}
// Solid from ordinary operations in the exact kernel.
Hull csg(const parameters::W& l,bool multiple=false) {
    require(l.kind=='[',"round recipe without a solid");
    const std::string bank="[{\"name\":\"solid\",\"ops\":"+json(l)+"}]";
    auto recipe=find_recipe(bank,"solid");
    require(bool(recipe),"round recipe: solid unreadable");
    auto b=build_for_export(recipe());
    require(b.ignored.empty(),"round recipe: choice in the solid skipped");
    Hull h=as_hull(b,multiple);
    exact_touch(h,std::move(b));
    return h;
}
// A ruled loft: [section, ...], each the corners of a polygon, joined in order to those of the next, or
// {"circle": [center, normal, radius]}, joined at the same angle.
nurbs::Solid loft(const parameters::W& w) {
    require(w.kind=='[',"loft: sections expected");
    std::vector<std::vector<nurbs::Curve>> sections;
    for (auto& q:w.a) {
        auto& s=sections.emplace_back();
        if (const auto* k=q.field("circle")) {
            require(k->kind=='[' && k->a.size()==3,"loft: circle as [center, normal, radius]");
            const P c=point(k->a[0]),n=point(k->a[1]);
            const double r=number(k->a[2]);
            require(norm(n)>0 && r>0,"loft: circle without a direction or radius");
            // The start of the circle: from the axis that lies farthest from the normal.
            P x{1,0,0};
            for (P y:{P{0,1,0},P{0,0,1}}) if (std::abs(dot(y,n))<std::abs(dot(x,n))) x=y;
            x=x-n*(dot(x,n)/dot(n,n)); x=x*(r/norm(x));
            s={arc(c,n,c+x,c-x),arc(c,n,c-x,c+x)};
            continue;
        }
        require(q.kind=='[' && q.a.size()>=3,"loft: section with at least three corners expected");
        for (std::size_t i=0;i<q.a.size();++i) s.push_back(nurbs::line(point(q.a[i]),point(q.a[(i+1)%q.a.size()])));
    }
    return patches::loft(sections);
}
// The second solid of a boolean operation: {"solid": [...]}, ["extrusion", {...}] or ["patches", {...}]. A
// solid from ordinary operations may consist of separate parts (a series of drillings); each part is then a
// tool of its own.
std::vector<nurbs::Solid> tool(const parameters::W& w) {
    if (w.kind=='{') {
        // A tool that itself consists of operations of this route: {"round": [[...], ...]}.
        if (const auto* r=w.field("round")) return {build_route(*r)};
        // Separate parts (e.g. all letters): each part a tool, together one operation.
        if (const auto* d=w.field("parts")) {
            require(d->kind=='[' && !d->a.empty(),"round recipe: parts as a list of tools");
            std::vector<std::vector<nurbs::Solid>> made(d->a.size());
            threads::for_all_when(made.size()>=8,made.size(),[&](std::size_t i) { made[i]=tool(d->a[i]); patches::forget_trees(); });
            std::vector<nurbs::Solid> out;
            for (auto& l:made) for (auto& g:l) out.push_back(std::move(g));
            return {patches::together(out)};
        }
        const auto* l=w.field("solid");
        require(l,"round recipe: tool without a solid");
        std::vector<nurbs::Solid> out;
        for (auto& d:parts(csg(*l,true))) out.push_back(solid(d));
        return {patches::together(out)};
    }
    require(w.kind=='[' && w.a.size()==2 && w.a[0].kind=='"',"round recipe: unknown tool");
    if (w.a[0].s=="extrusion") return {extrusion(w.a[1])};
    if (w.a[0].s=="revolution") return {solid(revolution(w.a[1]))};
    if (w.a[0].s=="patches") return {patches::sew(w.a[1])};
    if (w.a[0].s=="loft") return {loft(w.a[1])};
    throw Unsupported("round recipe: unknown tool "+w.a[0].s);
}
// The tools of the booleans in a recipe. None depends on another step, so they are made side by side; a refusal waits until its
// own step asks for the tool, so that the first reason is that of the steps in order.
class Tools {
    struct Made { std::vector<nurbs::Solid> parts; std::exception_ptr refusal; };
    std::vector<Made> made;
public:
    static bool boolean(const parameters::W& op) {
        return op.a.size()==2 && (op.a[0].s=="add" || op.a[0].s=="subtract" || op.a[0].s=="intersect");
    }
    explicit Tools(const parameters::W& ops):made(ops.a.size()) {
        std::vector<std::size_t> steps;
        int large=0; // tools that are operations themselves
        for (std::size_t i=1;i<ops.a.size();++i) if (boolean(ops.a[i])) { steps.push_back(i); large+=ops.a[i].a[1].kind=='{'; }
        threads::for_all_when(large>=2,steps.size(),[&](std::size_t k) {
            Made& m=made[steps[k]];
            try { m.parts=tool(ops.a[steps[k]].a[1]); } catch (...) { m.refusal=std::current_exception(); }
            patches::forget_trees();
        });
    }
    std::vector<nurbs::Solid> take(std::size_t step) {
        if (made[step].refusal) std::rethrow_exception(made[step].refusal);
        return std::move(made[step].parts);
    }
};
}

nurbs::Solid build_route(const parameters::W& ops) {
    require(!ops.a.empty() && ops.a[0].a.size()==2,"invalid round recipe");
    const bool trace=environment_set("WKERN_ROUND_TRACE"),time=environment_set("WKERN_CLOCK");
    const auto t0=std::chrono::steady_clock::now();
    auto clock=[&](const char* what) {
        if (time) std::fprintf(stderr,"route: %s na %.3f s\n",what,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    // The solid from ordinary operations, a patches solid: ["round", {"patches": {"patches": [...]}}], or an
    // extrusion: ["round", {"extrusion": {...}}]; {"loft": [...]}; {"minkowski": [...]}: offset/minkowski.cpp.
    Hull hull;
    if (const auto* lp=ops.a[0].a[1].field("patches")) hull=as_hull(patches::sew(*lp));
    else if (const auto* ex=ops.a[0].a[1].field("extrusion")) hull=as_hull(extrusion(*ex,true));
    else if (const auto* lo=ops.a[0].a[1].field("loft")) hull=as_hull(loft(*lo));
    else if (const auto* oh=ops.a[0].a[1].field("convex_hull")) hull=envelope(*oh);
    else if (const auto* mk=ops.a[0].a[1].field("minkowski")) hull=noffset::minkowski(*mk);
    else if (const auto* fs=ops.a[0].a[1].field("faces")) hull=sewn_faces(*fs);
    else {
        const auto* l=ops.a[0].a[1].field("solid");
        require(l && l->kind=='[',"round recipe without a solid");
        hull=csg(*l);
    }
    clock("solid");
    // A chain of subtractions since the last other piece: the solid before it and the tools. Shrinking
    // distributes exactly over a difference: (A -* B) |* t = (A |* t) -* (B |* t-growth) (Rossignac and
    // Requicha 1986, 2.4).
    std::optional<Hull> chain_base;
    std::vector<nurbs::Solid> chain_tool;
    // A solid from the exact kernel as base minus tools: the same chain. Only when a shrink follows at once
    // (otherwise the chain costs time for nothing).
    const bool shrink_follows=ops.a.size()>=2 && ops.a[1].kind=='[' && ops.a[1].a.size()==2 && ops.a[1].a[0].s=="offset" &&
                           ops.a[1].a[1].kind=='#' && number(ops.a[1].a[1])<0;
    if (const auto* l=ops.a[0].a[1].field("solid"); l && shrink_follows) {
        bool only_min=l->kind=='[' && l->a.size()>=2;
        for (std::size_t j=1;only_min && j<l->a.size();++j)
            only_min=l->a[j].kind=='[' && l->a[j].a.size()==2 && l->a[j].a[0].s=="subtract";
        if (only_min) {
            parameters::W first;
            first.kind='[';
            first.a.push_back(l->a[0]);
            chain_base=csg(first);
            for (std::size_t j=1;j<l->a.size();++j) {
                parameters::W g;
                g.kind='[';
                parameters::W b=l->a[j];
                b.a[0].s="base";
                g.a.push_back(b);
                for (auto& d:parts(csg(g,true))) chain_tool.push_back(solid(d));
            }
        }
    }
    // Touching by construction (Hull::touch, see Touch) of all steps so far: a fact about two surfaces stays true when a
    // later step remakes the hull (boolean, offset, STEP).
    std::vector<Touch> facts;
    Tools tools(ops);
    clock("tools");
    auto collect=[&]() {
        Hull t;
        t.touch=facts;
        inherit_touch(hull,t);
        facts=hull.touch;
    };
    for (std::size_t i=1;i<ops.a.size();++i) {
        collect();
        auto& op=ops.a[i].a;
        const bool subtraction=op.size()==2 && op[0].s=="subtract";
        const bool offset_op=op.size()==2 && op[0].s=="offset";
        if (!subtraction && !offset_op) { chain_base.reset(); chain_tool.clear(); }
        if (Tools::boolean(ops.a[i])) {
            const char kind=op[0].s=="add"?'+':op[0].s=="subtract"?'-':'*';
            auto c=solid(hull);
            clock("hull to nurbs");
            if (trace || time) std::fprintf(stderr,"boolean %c: solid %zu faces\n",kind,c.fields.size());
            auto parts=tools.take(i);
            if (subtraction) {
                if (!chain_base) chain_base=hull;
                for (auto& b:parts) chain_tool.push_back(b);
            }
            require(kind!='*' || parts.size()==1,"round recipe: intersection with a tool of separate parts");
            for (auto& b:parts) {
                if (trace || time) std::fprintf(stderr,"boolean %c: tool %zu faces\n",kind,b.fields.size());
                c=patches::boolean(c,b,kind);
                if (trace) std::fprintf(stderr,"boolean %c: result %zu faces\n",kind,c.fields.size());
            }
            clock("operation");
            hull=as_hull(c);
            clock("via STEP");
            continue;
        }
        // Union with a solid that touches only in coincident planar faces (boolean/glue.cpp).
        if (op.size()==2 && op[0].s=="glue") {
            const auto& w=op[1];
            Hull g=w.kind=='[' && w.a.size()==2 && w.a[0].s=="revolution"?revolution(w.a[1])
                                                                            :as_hull(patches::together(tool(w)));
            hull=glue(hull,g);
            continue;
        }
        if (op.size()==2 && op[0].s=="chamber") {
            Chamber k;
            auto field=[&](const char* name)->const parameters::W& {
                const auto* w=op[1].field(name);
                require(w,(std::string("chamber: missing field: ")+name).c_str());
                return *w;
            };
            k.o=point(field("o")); k.u=point(field("u")); k.v=point(field("v"));
            k.depth=number(field("depth"));
            const auto& sch=field("sketch");
            require(sch.kind=='[',"chamber: sketch as a list of nodes");
            for (auto& q:sch.a) {
                require(q.kind=='[' && q.a.size()>=2 && q.a.size()<=4,"chamber: node as [x, y] or [x, y, r]");
                Chamber::Node kn;
                kn.x=number(q.a[0]); kn.y=number(q.a[1]);
                if (q.a.size()>=3) kn.r=number(q.a[2]);
                if (q.a.size()==4) { require(q.a[3].s=="large","chamber: the fourth field of a node is \"large\""); kn.large=true; }
                k.sketch.push_back(kn);
            }
            hull=chamber(hull,k);
            continue;
        }
        // Cut the solid along the boundaries of other solids into separate solids, the last step: ["cells", [tool, ...]]
        // (boolean/cells.h).
        if (op.size()==2 && op[0].s=="cells") {
            require(op[1].kind=='[' && !op[1].a.empty(),"cells: list of tools expected");
            require(i+1==ops.a.size(),"cells: no step can follow, the result is a set of touching solids");
            std::vector<nurbs::Solid> tools;
            for (auto& w:op[1].a) tools.push_back(patches::together(tool(w)));
            std::vector<nurbs::Solid> pieces;
            for (auto& c:patches::cells(solid(hull),tools)) pieces.push_back(std::move(c.solid));
            auto g=patches::together(pieces);
            g.parts=true;
            clock("cells");
            return g;
        }
        // Thicken a region of a face along its normal (blend/rolling_ball.h, thickening).
        if (op.size()==2 && op[0].s=="thicken") {
            char kind='+';
            auto t=thickening(hull,op[1],kind);
            clock("thickening");
            auto c=patches::boolean(solid(hull),t,kind);
            hull=as_hull(c);
            hull.deviation=std::max(hull.deviation,t.deviation);
            clock("thickened");
            continue;
        }
        // Offset, shell and draft of a 2.5D hull (offset/offset.h).
        if (offset_op && op[1].kind=='[') {
            hull=as_hull(noffset::ellipsoid_offset(hull,point(op[1])));
            continue;
        }
        if (offset_op) {
            const double d=number(op[1]);
            if (d<0 && chain_base) {
                // First the solid itself; if that refuses, via the chain: the solid before it shrunk, minus
                // every tool grown.
                std::string reason;
                try { hull=noffset::offset(hull,d); }
                catch (const Unsupported& e) {
                    reason=e.what();
                    try {
                        Hull x=noffset::offset(*chain_base,d);
                        try {
                            auto c=solid(x);
                            for (auto& b:chain_tool) {
                                auto g=solid(noffset::offset(as_hull(b),-d));
                                c=patches::boolean(c,g,'-');
                            }
                            hull=as_hull(c);
                        } catch (const std::exception&) {
                            // Tools that only make pockets in planar faces of A |* t: no intersection to compute.
                            for (auto& b:chain_tool) {
                                auto y=noffset::subtract_grown(x,as_hull(b),-d);
                                if (!y) throw;
                                x=std::move(*y);
                            }
                            hull=std::move(x);
                        }
                    } catch (const std::exception& e2) {
                        // Both ways refused for the same cause (a feature of A |* t itself): name it once.
                        if (reason==e2.what()) throw Unsupported(reason);
                        throw Unsupported(reason+"; as difference (A - B) |* t = (A |* t) - (B grown t): "+e2.what());
                    }
                }
            } else hull=noffset::offset(hull,d);
            chain_base.reset(); chain_tool.clear();
            continue;
        }
        if (((op.size()==3 || op.size()==4) && op[0].s=="shell") || (op.size()==5 && op[0].s=="draft")) {
            std::vector<P> vl;
            const auto* pt=op[1].field("points");
            require(pt && pt->kind=='[',"shell or draft: face choice with points expected");
            for (auto& q:pt->a) vl.push_back(point(q));
            std::vector<std::pair<P,double>> own;
            if (op.size()==4) {
                const auto* faces=op[3].field("faces");
                require(faces && faces->kind=='[',"shell: faces with their own thickness expected");
                for (auto& q:faces->a) {
                    require(q.kind=='[' && q.a.size()==2,"shell: a point of a face and its thickness expected");
                    own.push_back({point(q.a[0]),number(q.a[1])});
                }
            }
            hull=op[0].s=="shell"?noffset::shell(hull,vl,number(op[2]),own)
                                 :noffset::draft(hull,vl,point(op[2]),point(op[3]),number(op[4]));
            continue;
        }
        // Delete faces (DeleteFace): ["delete_faces", {"kind": "faces", "points": [p, ...]}]
        // (offset/delete_face.cpp).
        if (op.size()==2 && op[0].s=="delete_faces") {
            std::vector<P> vl;
            const auto* pt=op[1].field("points");
            require(pt && pt->kind=='[',"delete faces: face choice with points expected");
            for (auto& q:pt->a) vl.push_back(point(q));
            hull=noffset::remove_general(hull,vl);
            continue;
        }
        // Move faces: ["move_faces", {"kind": "faces", "points": [p, ...]}, [dx, dy, dz]] (offset/move_faces.cpp).
        if (op.size()==3 && op[0].s=="move_faces") {
            std::vector<P> vl;
            const auto* pt=op[1].field("points");
            require(pt && pt->kind=='[',"move faces: face choice with points expected");
            for (auto& q:pt->a) vl.push_back(point(q));
            hull=as_hull(noffset::move_faces(hull,vl,point(op[2])));
            continue;
        }
        require(op.size()==3 && (op[0].s=="fillet" || op[0].s=="chamfer"),
            "round recipe: only fillets, chamfers, chambers and booleans after the solid");
        const auto* kind=op[1].field("kind");
        const auto* list=op[1].field("list");
        require(kind && (kind->s=="edges" || kind->s=="points") && list && list->kind=='[',"fillet: edge choice expected");
        std::vector<Choice> k;
        for (auto& r:list->a) {
            if (kind->s=="points") { P p=point(r); k.push_back({p,p,true}); continue; }
            require(r.kind=='[' && r.a.size()==2,"fillet: edge as [low, high]");
            k.push_back({point(r.a[0]),point(r.a[1])});
        }
        if (const auto* st=op[1].field("radii")) {
            require(st->kind=='[' && st->a.size()==k.size(),"fillet: radii: one radius per choice");
            for (std::size_t j=0;j<k.size();++j) { k[j].radius=number(st->a[j]); require(k[j].radius>0,"fillet: the radius must be positive"); }
        }
        // Variable radius: ["fillet", choice, {"variation": [[point, radius], ...]}] (see blend/rolling_ball.h).
        if (op[0].s=="fillet" && op[2].kind=='{') {
            const auto* vl=op[2].field("variation");
            require(vl && vl->kind=='[',"fillet: radius or course expected");
            std::vector<std::pair<P,double>> course;
            for (auto& x:vl->a) {
                require(x.kind=='[' && x.a.size()==2,"fillet: course as [point, radius]");
                course.push_back({point(x.a[0]),number(x.a[1])});
            }
            if (const auto* sc=op[2].field("section")) {
                require(sc->s=="ball" && k.size()==1 && course.size()==2,"fillet: section \"ball\" with one edge and two radii expected");
                hull=ball_fillet(hull,k[0],{course[0],course[1]});
            } else hull=fillet_edges(hull,k,course);
            continue;
        }
        hull=op[0].s=="chamfer"?chamfer_edges(hull,k,number(op[2])):fillet_edges(hull,k,number(op[2]));
        clock("fillet");
    }
    auto g=solid(hull);
    g.parts=hull.parts;
    return g;
}
}
