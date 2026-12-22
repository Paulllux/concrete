#include "blend/rolling_ball.h"
#include "offset/offset.h"
#include "boolean/patches.h"
#include "route/recipe.h"
#include "route/input_check.h"
#include "core/recipe_json.h"
#include "io/step.h"
#include <chrono>
#include <cstdio>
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
// Solid from ordinary operations in the exact kernel.
Hull csg(const parameters::W& l,bool multiple=false) {
    require(l.kind=='[',"round recipe without a solid");
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":"+json(l)+"}]";
    auto recipe=find_recipe(bank,"lichaam");
    require(bool(recipe),"round recipe: solid unreadable");
    auto b=build_for_export(recipe());
    require(b.ignored.empty(),"round recipe: choice in the solid skipped");
    return as_hull(b,multiple);
}
// The second solid of a boolean operation: {"lichaam": [...]}, ["extrusie", {...}] or ["lappen", {...}]. A
// solid from ordinary operations may consist of separate parts (a series of drillings); each part is then a
// tool of its own.
std::vector<nurbs::Solid> tool(const parameters::W& w) {
    if (w.kind=='{') {
        // A tool that itself consists of operations of this route: {"rond": [[...], ...]}.
        if (const auto* r=w.field("rond")) return {build_route(*r)};
        // Separate parts (e.g. all letters): each part a tool, together one operation.
        if (const auto* d=w.field("delen")) {
            require(d->kind=='[' && !d->a.empty(),"round recipe: parts as a list of tools");
            std::vector<nurbs::Solid> out;
            for (auto& x:d->a) for (auto& g:tool(x)) out.push_back(std::move(g));
            return {patches::together(out)};
        }
        const auto* l=w.field("lichaam");
        require(l,"round recipe: tool without a solid");
        std::vector<nurbs::Solid> out;
        for (auto& d:parts(csg(*l,true))) out.push_back(solid(d));
        return {patches::together(out)};
    }
    require(w.kind=='[' && w.a.size()==2 && w.a[0].kind=='"',"round recipe: unknown tool");
    if (w.a[0].s=="extrusie") return {extrusion(w.a[1])};
    if (w.a[0].s=="omwenteling") return {solid(revolution(w.a[1]))};
    if (w.a[0].s=="lappen") return {patches::sew(w.a[1])};
    throw Unsupported("round recipe: unknown tool "+w.a[0].s);
}
}

nurbs::Solid build_route(const parameters::W& ops) {
    require(!ops.a.empty() && ops.a[0].a.size()==2,"invalid round recipe");
    const bool trace=environment_set("WKERN_ROND_SPOOR"),time=environment_set("WKERN_KLOK");
    const auto t0=std::chrono::steady_clock::now();
    auto clock=[&](const char* what) {
        if (time) std::fprintf(stderr,"route: %s na %.3f s\n",what,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    // The solid from ordinary operations, a patches solid: ["rond", {"lappen": {"lappen": [...]}}], or an
    // extrusion: ["rond", {"extrusie": {...}}].
    Hull hull;
    if (const auto* lp=ops.a[0].a[1].field("lappen")) hull=as_hull(patches::sew(*lp));
    else if (const auto* ex=ops.a[0].a[1].field("extrusie")) hull=as_hull(extrusion(*ex,true));
    else if (const auto* oh=ops.a[0].a[1].field("omhulsel")) hull=envelope(*oh);
    else {
        const auto* l=ops.a[0].a[1].field("lichaam");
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
                           number(ops.a[1].a[1])<0;
    if (const auto* l=ops.a[0].a[1].field("lichaam"); l && shrink_follows) {
        bool only_min=l->kind=='[' && l->a.size()>=2;
        for (std::size_t j=1;only_min && j<l->a.size();++j)
            only_min=l->a[j].kind=='[' && l->a[j].a.size()==2 && l->a[j].a[0].s=="min";
        if (only_min) {
            parameters::W first;
            first.kind='[';
            first.a.push_back(l->a[0]);
            chain_base=csg(first);
            for (std::size_t j=1;j<l->a.size();++j) {
                parameters::W g;
                g.kind='[';
                parameters::W b=l->a[j];
                b.a[0].s="basis";
                g.a.push_back(b);
                for (auto& d:parts(csg(g,true))) chain_tool.push_back(solid(d));
            }
        }
    }
    // Touching by construction (Hull::touch, see Touch) of all steps so far: a fact about two surfaces stays true when a
    // later step remakes the hull (boolean, offset, STEP).
    std::vector<Touch> facts;
    auto collect=[&]() {
        Hull t;
        t.touch=facts;
        inherit_touch(hull,t);
        facts=hull.touch;
    };
    for (std::size_t i=1;i<ops.a.size();++i) {
        collect();
        auto& op=ops.a[i].a;
        const bool subtraction=op.size()==2 && op[0].s=="min";
        const bool offset_op=op.size()==2 && op[0].s=="offset";
        if (!subtraction && !offset_op) { chain_base.reset(); chain_tool.clear(); }
        if (op.size()==2 && (op[0].s=="plus" || op[0].s=="min" || op[0].s=="snij")) {
            const char kind=op[0].s=="plus"?'+':op[0].s=="min"?'-':'*';
            auto c=solid(hull);
            clock("hull to nurbs");
            if (trace || time) std::fprintf(stderr,"boolean %c: solid %zu faces\n",kind,c.fields.size());
            auto parts=tool(op[1]);
            clock("tool");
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
        if (op.size()==2 && op[0].s=="plak") {
            const auto& w=op[1];
            Hull g=w.kind=='[' && w.a.size()==2 && w.a[0].s=="omwenteling"?revolution(w.a[1])
                                                                            :as_hull(patches::together(tool(w)));
            hull=glue(hull,g);
            continue;
        }
        if (op.size()==2 && op[0].s=="kamer") {
            Chamber k;
            auto field=[&](const char* name)->const parameters::W& {
                const auto* w=op[1].field(name);
                require(w,(std::string("chamber: missing field: ")+name).c_str());
                return *w;
            };
            k.o=point(field("o")); k.u=point(field("u")); k.v=point(field("v"));
            k.depth=number(field("diepte"));
            const auto& sch=field("schets");
            require(sch.kind=='[',"chamber: sketch as a list of nodes");
            for (auto& q:sch.a) {
                require(q.kind=='[' && q.a.size()>=2 && q.a.size()<=4,"chamber: node as [x, y] or [x, y, r]");
                Chamber::Node kn;
                kn.x=number(q.a[0]); kn.y=number(q.a[1]);
                if (q.a.size()>=3) kn.r=number(q.a[2]);
                if (q.a.size()==4) { require(q.a[3].s=="groot","chamber: the fourth field of a node is \"groot\""); kn.large=true; }
                k.sketch.push_back(kn);
            }
            hull=chamber(hull,k);
            continue;
        }
        // Thicken a region of a face along its normal (blend/rolling_ball.h, thickening).
        if (op.size()==2 && op[0].s=="verdik") {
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
        if ((op.size()==3 && op[0].s=="schil") || (op.size()==5 && op[0].s=="lossing")) {
            std::vector<P> vl;
            const auto* pt=op[1].field("punten");
            require(pt && pt->kind=='[',"shell or draft: face choice with points expected");
            for (auto& q:pt->a) vl.push_back(point(q));
            hull=op[0].s=="schil"?noffset::shell(hull,vl,number(op[2]))
                                 :noffset::draft(hull,vl,point(op[2]),point(op[3]),number(op[4]));
            continue;
        }
        // Delete faces (DeleteFace): ["verwijder", {"soort": "vlakken", "punten": [p, ...]}]
        // (offset/delete_face.cpp).
        if (op.size()==2 && op[0].s=="verwijder") {
            std::vector<P> vl;
            const auto* pt=op[1].field("punten");
            require(pt && pt->kind=='[',"delete faces: face choice with points expected");
            for (auto& q:pt->a) vl.push_back(point(q));
            hull=noffset::remove_general(hull,vl);
            continue;
        }
        require(op.size()==3 && (op[0].s=="afrond" || op[0].s=="afschuin"),
            "round recipe: only fillets, chamfers, chambers and booleans after the solid");
        const auto* kind=op[1].field("soort");
        const auto* list=op[1].field("lijst");
        require(kind && (kind->s=="randen" || kind->s=="punten") && list && list->kind=='[',"fillet: edge choice expected");
        std::vector<Choice> k;
        for (auto& r:list->a) {
            if (kind->s=="punten") { P p=point(r); k.push_back({p,p,true}); continue; }
            require(r.kind=='[' && r.a.size()==2,"fillet: edge as [low, high]");
            k.push_back({point(r.a[0]),point(r.a[1])});
        }
        if (const auto* st=op[1].field("stralen")) {
            require(st->kind=='[' && st->a.size()==k.size(),"fillet: radii: one radius per choice");
            for (std::size_t j=0;j<k.size();++j) { k[j].radius=number(st->a[j]); require(k[j].radius>0,"fillet: the radius must be positive"); }
        }
        // Variable radius: ["afrond", choice, {"verloop": [[point, radius], ...]}] (see blend/rolling_ball.h).
        if (op[0].s=="afrond" && op[2].kind=='{') {
            const auto* vl=op[2].field("verloop");
            require(vl && vl->kind=='[',"fillet: radius or course expected");
            std::vector<std::pair<P,double>> course;
            for (auto& x:vl->a) {
                require(x.kind=='[' && x.a.size()==2,"fillet: course as [point, radius]");
                course.push_back({point(x.a[0]),number(x.a[1])});
            }
            hull=fillet_edges(hull,k,course);
            continue;
        }
        hull=op[0].s=="afschuin"?chamfer_edges(hull,k,number(op[2])):fillet_edges(hull,k,number(op[2]));
        clock("fillet");
    }
    auto g=solid(hull);
    g.parts=hull.parts;
    return g;
}
}
