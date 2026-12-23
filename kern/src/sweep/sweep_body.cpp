// Shell: oriented boundary of a swept solid with planes, trims and free surfaces.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <sstream>
#include "core/libm.h"
#include "core/threads.h"
#include "core/instr.h"


namespace wkern::body_sweep {
namespace {
constexpr double tol=2e-8;

std::string place(V3 p) {
    std::ostringstream s;
    s<<"("<<p[0]<<","<<p[1]<<","<<p[2]<<")";
    return s.str();
}

V3 normal(Surface d,V3 p) {
    V3 q=p-d.c;
    if(d.type=="sphere") return unit(q);
    V3 v=q-dot(q,d.axis)*d.axis;
    if(d.type=="cylinder") return unit(v);
    if(d.type=="cone") return unit(unit(v)-dmath::tan(d.s)*d.axis);
    if(d.type=="torus") return unit(q-d.r*unit(v));
    refuse("unknown surface");
}

// Distance from p to a curve near the closest of its samples.
double to_curve(const Curve& f,V3 p) {
    int k=0;
    double best=1e300;
    constexpr int n=32;
    for(int i=0;i<=n;++i) {
        double d=norm(f(double(i)/n)-p);
        if(d<best) {k=i;best=d;}
    }
    double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
    for(int i=0;i<60;++i) {
        double x=(2*a+b)/3,y=(a+2*b)/3;
        if(norm(f(x)-p)<norm(f(y)-p)) b=y; else a=x;
    }
    return norm(f((a+b)/2)-p);
}
void within(Names& names,double d,V3 p) {
    names.worst=std::max(names.worst,d);
    if(!(d<=names.apart)) refuse("face not on its edge or vertex at "+place(p)+" off "+std::to_string(d*1e6)+"e-6");
}
// Two different parametrizations of the same arc can border each other too.
bool op(const Curve& f,V3 p) {return to_curve(f,p)<tol;}
bool equal(const Curve& f,const Curve& g) {
    for(int i=1;i<12;++i) {
        double t=i/12.;
        V3 p=f(t),q=g(t);
        if(norm(p-q)>tol && (!op(f,q) || !op(g,p))) return false;
    }
    return true;
}
}

// Several sides at the same time; the first one that does not fit counts.
void Shell::fit(Names& names) const {
    struct Worst {double d=0; V3 at{};};
    std::vector<Worst> found(names.open.size());
    threads::for_all(found.size(),[&](size_t n) {
        const auto& w=names.open[n];
        const Face& v=faces[size_t(w.face)];
        const Curve& edge=edges[size_t(w.edge)].f;
        // Between two kinks the edge follows one formula, and each may be off by itself.
        std::vector<double> part{0};
        for(double t:w.kinks) if(t>part.back() && t<1) part.push_back(t);
        part.push_back(1);
        for(size_t k=0;k+1<part.size();++k) for(int i=0;i<=12;++i) {
            const double t=part[k]+(part[k+1]-part[k])*i/12;
            V3 on;
            if(!v.uv.empty()) {const V2 u=v.uv[size_t(w.q)][size_t(w.j)](t);on=v.f(u[0],u[1]);}
            else {on=w.f(t);if(v.d.type=="plane") on=on-dot(on-v.d.c,v.d.axis)*v.d.axis;}
            double d=norm(on-edge(w.along?t:1-t));
            if(d>names.apart) d=to_curve(edge,on);
            if(!(d<=found[n].d)) found[n]={d,on};
            if(!(d<=names.apart)) return;
        }
    });
    names.open.clear();
    for(const Worst& w:found) within(names,w.d,w.at);
}

void Shell::append(Face v,std::vector<Loop> loops,const std::vector<std::vector<Named>>& name,Names* names) {
    auto node=[&](V3 p) {
        if(!std::isfinite(norm(p))) refuse("non-finite vertex");
        for(int i=0;i<int(points.size());++i) if(norm(points[i]-p)<tol) return i;
        points.push_back(p);
        return int(points.size())-1;
    };
    auto named=[&](int n,V3 p) {
        const auto [it,fresh]=names->node.emplace(n,int(points.size()));
        if(fresh) {
            if(!std::isfinite(norm(p))) refuse("non-finite vertex");
            points.push_back(p);
        }
        within(*names,norm(points[size_t(it->second)]-p),p);
        return it->second;
    };
    for(size_t q=0;q<loops.size();++q) {
        auto& l=loops[q];
        std::vector<int> row;
        if(!v.uv.empty()) v.uv_edge.emplace_back();
        for(size_t j=0;j<l.size();++j) {
            auto& f=l[j];
            if(names) {
                const Named& w=name.at(q).at(j);
                const int a=named(w.a,f(0)),b=named(w.b,f(1));
                if(b!=named(name[q][(j+1)%l.size()].a,f(1))) refuse("open loop at "+place(f(1)));
                if(!v.uv.empty()) v.uv_edge.back().push_back(w.edge[0]<0?-1:int(row.size()));
                if(w.edge[0]<0) continue;
                const auto [it,fresh]=names->edge.emplace(w.edge,int(edges.size())+1);
                if(fresh) edges.push_back({a,b,f,w.kinks});
                const Edge& e=edges[size_t(it->second)-1];
                if(!(e.a==a && e.b==b) && !(e.a==b && e.b==a)) refuse("edge with two pairs of ends at "+place(f(.5)));
                // With one node at both ends the halves tell the direction.
                const bool along=a!=b?e.a==a:fresh || norm(e.f(.25)-f(.25))<norm(e.f(.25)-f(.75));
                names->open.push_back({int(faces.size()),int(q),int(j),it->second-1,along,f,w.kinks});
                row.push_back(along?it->second:-it->second);
                continue;
            }
            int a=node(f(0)),b=node(f(1));
            if(b!=node(l[(j+1)%l.size()](0))) refuse("open loop at "+place(f(1))+" to "+place(l[(j+1)%l.size()](0)));
            if(a==b) {
                if(norm(f(.5)-f(0))>tol || norm(f(.25)-f(0))>tol) refuse("divide closed edge at "+place(f(0)));
                if(!v.uv.empty()) v.uv_edge.back().push_back(-1);
                continue;
            }
            if(!v.uv.empty()) v.uv_edge.back().push_back(int(row.size()));
            int id=0;
            for(int i=0;i<int(edges.size());++i) {
                const auto& e=edges[i];
                if(e.a==b && e.b==a && equal(f,around(e.f))) {id=-i-1;break;}
                if(e.a==a && e.b==b && equal(f,e.f)) {id=i+1;break;}
            }
            if(!id) {
                edges.push_back({a,b,f});
                id=int(edges.size());
            }
            if(v.f && v.uv.empty()) v.sides.at(j)=id;
            row.push_back(id);
        }
        if(row.size()<2) refuse("collapsed loop");
        v.loops.push_back(std::move(row));
    }
    faces.push_back(std::move(v));
}

void Shell::face(Loop l,std::vector<Loop> holes) {
    if(l.empty()) refuse("missing outer loop");
    V3 c=l.front()(0),sum{},prior{};
    for(auto& r:l) for(int i=1;i<=16;++i) {
        auto p=r(i/16.)-c;
        sum=sum+cross(prior,p);
        prior=p;
    }
    if(!(norm(sum)>0)) refuse("degenerate planar face");
    trim({"plane",c,unit(sum)},true,std::move(l),std::move(holes));
}

void Shell::trim(Surface d,bool positive,Loop l,std::vector<Loop> holes,const std::vector<std::vector<Named>>& name,Names* names) {
    if(d.type=="spline") refuse("trim requires an analytic surface");
    if(d.type=="plane" && norm(d.axis)==0) return face(std::move(l),std::move(holes));
    holes.insert(holes.begin(),std::move(l));
    append({part,d,positive,{},{}},std::move(holes),name,names);
}

void Shell::piece(Field f,Surface d,bool times) {
    if(times) f=[f](double u,double v){return f(1-u,v);};
    Loop l={[f](double t){return f(t,0);},[f](double t){return f(1,t);},
           [f](double t){return f(1-t,1);},[f](double t){return f(0,1-t);}};
    V3 m=f(.5,.5);
    V3 n=cross(f(.5001,.5)-f(.4999,.5),f(.5,.5001)-f(.5,.4999));
    if(!(norm(n)>0)) refuse("singular surface at "+place(m));
    if(d.type=="plane") {d.c=m;d.axis=unit(n);}
    bool pos=d.type=="plane" || d.type=="spline" || dot(n,normal(d,m))>0;
    append({part,d,pos,{},f},{l});
}

void Shell::freeform(Field f,std::vector<Loop> loops,std::vector<std::vector<std::function<V2(double)>>> uv,const std::vector<std::vector<Named>>& name,Names* names) {
    if(loops.empty() || loops.size()!=uv.size()) refuse("free face without matching loops");
    for(size_t i=0;i<loops.size();++i) if(loops[i].size()!=uv[i].size()) refuse("free face: loop and parameter loop differ");
    Face v{part,{},true,{},f};
    v.uv=std::move(uv);
    append(std::move(v),std::move(loops),name,names);
}

void Shell::validation() const {
    if(faces.empty()) refuse("shell without faces");
    std::vector<int> forward(edges.size()),back(edges.size());
    for(const auto& v:faces) for(const auto& l:v.loops) for(int k:l)
        ++(k>0?forward:back).at(instr::abs(k)-1);
    for(size_t i=0;i<edges.size();++i) if(forward[i]!=1 || back[i]!=1) {
        auto& e=edges[i];
        refuse("edge "+place(points[e.a])+" to "+place(points[e.b])+" has "+
               std::to_string(forward[i])+" forward and "+std::to_string(back[i])+" back");
    }
}

void tumble(Shell&,const Json&,const Json&);
void polyhedron_tumble(Shell&,const Json&,const Json&);
void curved_tumble(Shell&,const Json&,const Json&);
bool tumble_local(const Json&,const Json&);
void ring_tumble(Shell&,const Json&,const Json&);
void ring_tumble_operation(Shell&,const Json&);
bool polyhedron_skew(const Json&);
void polyhedron_operation(Shell&,const Json&);

Shell sweep(const Json& o) {
    Recipe r;
    r.tool=o.field("tool");
    r.workpiece=o.field("workpiece");
    auto bw=o.field("motion"),op=o.field("operation");
    if(!r.tool || !bw) refuse("tool and motion required");
    Shell s;
    if(r.tool->kind==Json::list && r.tool->size() && (*r.tool)[0].kind==Json::list) {
        if(r.workpiece || op) refuse("boolean operation with a swept body of its own operations");
        free_body(s,*r.tool,*bw);
        return s;
    }
    if(is_kind(*r.tool,"profile")) {
        wire_sweep(s,o);
        s.validation();
        return s;
    }
    if(r.workpiece && is_kind(*r.workpiece,"sweep")) {
        auto& w=*r.workpiece;
        if(op && is_kind(*bw,"rotations") && is_kind(*r.tool,"torus") && w.size()==3 &&
           is_kind(w[1],"torus") && is_kind(w[2],"rotations")) {
            ring_tumble_operation(s,o);
            s.validation();
            return s;
        }
        if(star(s,o)) {
            s.validation();
            return s;
        }
        refuse("intersection curves of two independent envelopes at "+(op?op->s:"difference"));
    }
    if(is_kind(*r.tool,"disk") && r.workpiece && op && op->s=="union") {
        unite(s,o);
        s.validation();
        return s;
    }
    if(is_kind(*bw,"rotations")) {
        if(is_kind(*r.tool,"worm") && r.workpiece && op && op->s=="difference") {
            worm(s,o);
            s.validation();
            return s;
        }
        if(is_kind(*r.tool,"rotate") && r.workpiece && op && op->s=="difference") {
            if(polyhedron_skew(o)) polyhedron_operation(s,o);
            else intersecting(s,o);
            s.validation();
            return s;
        }
        if(is_kind(*r.tool,"worm") && !r.workpiece) {
            curved_tumble(s,*r.tool,*bw);
            s.validation();
            return s;
        }
        if(is_kind(*r.tool,"worm")) refuse("worm: workpiece only with a difference");
        if(is_kind(*r.tool,"cuboid") && !r.workpiece) {
            polyhedron_tumble(s,*r.tool,*bw);
            s.validation();
            return s;
        }
        if(r.workpiece) refuse("workpiece with two coupled rotations");
        if(is_kind(*r.tool,"torus") && !tumble_local(*r.tool,*bw)) {
            ring_tumble(s,*r.tool,*bw);
            s.validation();
            return s;
        }
        tumble(s,*r.tool,*bw);
        s.validation();
        return s;
    }
    if(op && op->s!="difference") refuse("boolean operation on sweep: "+op->s);
    if(is_kind(*bw,"planar_path")) {
        face_path(s,o);
        s.validation();
        return s;
    }
    if(is_kind(*bw,"simultaneous") || is_kind(*bw,"path") || is_kind(*bw,"bezier_tangent") ||
       (is_kind(*bw,"rotate") && is_kind(*r.tool,"sphere") && r.workpiece && is_kind(*r.workpiece,"cuboid"))) {
        along_path(s,o);
        s.validation();
        return s;
    }
    r.motion=read_motion(*bw);
    switch(r.motion.kind) {
    case Motion::shift:
        shift(s,r);
        break;
    case Motion::rotate:
        rotate(s,r);
        break;
    case Motion::screw:
        screw(s,r);
        break;
    }
    s.validation();
    return s;
}
}
