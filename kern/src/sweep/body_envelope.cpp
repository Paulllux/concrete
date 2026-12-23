// See body_envelope.h.
#include "sweep/body_envelope.h"
#include "sweep/envelope_check.h"
#include "blend/rolling_ball.h"
#include "core/libm.h"
#include "core/recipe_json.h"
#include "sweep/phase_clock.h"
#include <algorithm>
#include <string>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
V3 out(P p) { return {p.x,p.y,p.z}; }
P in(V3 v) { return {v[0],v[1],v[2]}; }
// The recipe of the body for the route that builds it.
parameters::W recipe(const Json& j) {
    parameters::W w;
    switch (j.kind) {
    case Json::object: w.kind='{'; for (const auto& [k,v]:j.o) w.o.emplace_back(k,recipe(v)); break;
    case Json::list: w.kind='['; for (const auto& v:j.a) w.a.push_back(recipe(v)); break;
    case Json::text: w.kind='"'; w.s=j.s; break;
    case Json::number: w.kind=j.s.empty()?'#':'l'; w.s=j.s.empty()?parameters::number_text(j.g):j.s; break;
    case Json::nothing: w.kind='l'; w.s="null"; break;
    }
    return w;
}
}
void free_body(Shell& s,const Json& tool,const Json& motion) {
    const BodyEnvelope e(rolling_ball::build_route(recipe(tool)),BodyMotion::read(motion));
    s=e.shell();
    check(s,e);
}
Shell BodyEnvelope::shell() const {
    Shell s;
    limit(s,candidates());
    for (Face& v:s.faces) v.skew_mesh=true;            // along the characteristic a patch hardly moves sideways
    s.validation();
    return s;
}
BodyEnvelope::BodyEnvelope(const nurbs::Solid& body,const BodyMotion& motion):motion_(motion) {
    const PhaseClock clock("envelope");
    body_=std::make_unique<const ContactBody>(body);
    clock("body");
    complex_=std::make_unique<const ContactComplex>(*body_,motion_);
    clock("contact complex");
    const auto r=complex_->check();
    require(r.open==0 && r.wrong_way==0,"envelope: the surfaces of the swept solid do not close");
    // Cells of a hundredth of the solid: smaller ones keep less of what lies just inside, but cost more than that saves.
    const double fine=fine_=body_->size/160;
    // The trimming takes points a billionth of the size of the whole for the same one, so patches meet well within that.
    box_tree::Box all;
    for (int i=0;i<=64;++i) { const auto t=motion_(motion_.from+(motion_.until-motion_.from)*i/64); for (P x:body_->vertices) all.take(t.world(x)); }
    size_=norm(all.hi-all.lo);
    PatchOptions o;
    o.tol=6e-11*size_; o.side=2e-10*size_; o.loose=3e-9*size_; o.crease=1e-12*size_;
    clock("check and size");
    cover_=std::make_shared<const BodyCover>(*complex_,fine/40,fine,8192,o);
    clock("cover");
    o.visible=true;
    o.skip=[&](const std::function<P(double,double)>& x) { return cover_->contains(x,3*fine); };
    patches_=std::make_shared<const std::vector<ContactPatch>>(make_patches(*complex_,complex_->regions,o));
    clock("patches");
}
Bounding BodyEnvelope::candidates() const {
    Bounding g;
    g.scale=size_;
    static constexpr const char* names[]={"sheet","strip","start","end"};
    for (std::size_t i=0;i<patches_->size();++i) {
        const ContactPatch& q=(*patches_)[i];
        const ContactRegion& r=complex_->regions[std::size_t(q.region)];
        Candidate c;
        c.f=[all=patches_,i](double a,double b) { return out((*all)[i](a,b)); };
        c.jet=[all=patches_,i](double a,double b,V3& x,V3& xa,V3& xb) {
            P p,pa,pb;
            (*all)[i].at(a,b,p,&pa,&pb);
            x=out(p); xa=out(pa); xb=out(pb);
        };
        c.line=[all=patches_,i](double b,bool slopes)->Isoline {
            return [l=ContactPatch::Line((*all)[i],b,slopes)](double a,V3& x,V3* xa,V3* xb) {
                P p,pa,pb;
                l.at(a,p,xa?&pa:nullptr,xb?&pb:nullptr);
                x=out(p);
                if (xa) *xa=out(pa);
                if (xb) *xb=out(pb);
            };
        };
        const int face=r.panel<0?-1:body_->panels[std::size_t(r.panel)].face;
        if (r.kind>=ContactRegion::first && body_->faces[std::size_t(face)].flat()) {
            P x,xa,xb;
            q.at(.5,.5,x,&xa,&xb);
            const P n=cross(xa,xb);
            c.d={"plane",out(x),out(n/norm(n))};
        }
        c.across=q.across;
        c.region=q.region;
        if (q.domain.size()>4) for (const Xy& d:q.domain) c.domain.push_back({d[0],d[1]});
        c.name=std::string(names[r.kind])+(face<0?" of edge "+std::to_string(body_->rims[std::size_t(r.rim)].edge):" of face "+std::to_string(face))+" region "+std::to_string(q.region);
        c.turn_edge=!q.normal.empty();
        if (c.turn_edge) c.outer=[all=patches_,i](double a,double b) { return out((*all)[i].outward(a,b)); };
        g.patches.push_back(std::move(c));
    }
    const auto verdict=[S=size_](double d) { return d>-1e-9*S?1:d<-inside*S?-1:0; };
    g.choose=[cover=cover_,S=size_,verdict](V3 x,int) { return verdict(cover->depth(in(x),inside*S)); };
    g.choose_near=[cover=cover_,S=size_,verdict](V3 x,int,double& when) { return verdict(cover->depth(in(x),inside*S,&when,64)); };
    g.inside=[cover=cover_,all=patches_,least=.5*fine_](std::size_t i) { return cover->contains_exactly((*all)[i],least); };
    return g;
}
}
