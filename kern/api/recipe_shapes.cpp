// See recipe_shapes.h.
#include "recipe_shapes.h"
#include "../src/core/libm.h"
#include "../src/core/read_double.h"
#include "../src/sweep/sketch_arc.h"
#include <algorithm>
#include <charconv>
#include <cmath>

namespace concrete::recipe {
using wkern::free11::norm;

void require(bool ok,const std::string& reason) { if (!ok) throw Error(reason); }

// ---------------------------------------------------------------- values
W read_w(const std::string& t) {
    wkern::parameters::Reader l{t};
    return l.value();
}
std::string text(const W& w) {
    std::string u;
    wkern::parameters::write(w,u);
    return u;
}
std::string number(double x) {
    require(std::isfinite(x),"size is not a finite number");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
W w_number(double x) { W w; w.kind='#'; w.s=number(x); return w; }
W w_text(const std::string& s) { W w; w.kind='"'; w.s=s; return w; }
W w_list() { W w; w.kind='['; return w; }
W w_point(NP p) { W w=w_list(); w.a={w_number(p.x),w_number(p.y),w_number(p.z)}; return w; }
double num(const W& w) {
    require(w.kind=='#',"number expected, found: "+text(w));
    double x=0;
    auto r=wkern::read_double(w.s.data(),w.s.data()+w.s.size(),x);
    require(r.ec==std::errc(),"unreadable number "+w.s);
    return x;
}
NP point3(const W& w) {
    require(w.kind=='[' && w.a.size()==3,"point expected, found: "+text(w));
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
NP np(P p) { return {p.x,p.y,p.z}; }
P cp(NP p) { return {p.x,p.y,p.z}; }
NP unit(NP p) { const double l=norm(p); return l>0?p/l:NP{}; }
bool is_expression(const W& w) { return w.kind=='"' && !w.s.empty() && w.s[0]=='='; }
NP axis_of(const W& w) {
    if (w.kind=='"') {
        require(w.s.size()==1 && w.s[0]>='x' && w.s[0]<='z',"unknown axis "+w.s);
        NP a; (w.s[0]=='x'?a.x:w.s[0]=='y'?a.y:a.z)=1;
        return a;
    }
    return unit(point3(w));
}

namespace {
double& at(NP& p,int k) { return k==0?p.x:k==1?p.y:p.z; }
double um(double x) { return std::nearbyint(x*1000)/1000+0.; }
// The profile axes of a prism along axis k, in xyz order.
struct Flat { int u,v; explicit Flat(int k):u(k==0?1:0),v(k==2?1:2) {} };
}

// ---------------------------------------------------------------- profiles
std::vector<Corner> profile_of(const W& w) {
    require(w.kind=='[',"profile expected");
    std::vector<Corner> p;
    for (auto& q:w.a) {
        require(q.kind=='[' && q.a.size()>=2 && q.a.size()<=4 && (q.a.size()<4 || q.a[3].s=="large"),"profile corner [x, y] or [x, y, radius] expected");
        p.push_back({num(q.a[0]),num(q.a[1]),q.a.size()>2?num(q.a[2]):0,q.a.size()>3});
    }
    return p;
}
W w_profile(const std::vector<Corner>& p) {
    W w=w_list();
    for (auto& c:p) {
        W q=w_list();
        q.a={w_number(c.x),w_number(c.y)};
        if (c.r!=0) q.a.push_back(w_number(c.r));
        if (c.r!=0 && c.large) q.a.push_back(w_text("large"));
        w.a.push_back(std::move(q));
    }
    return w;
}
bool has_arcs(const std::vector<Corner>& p) { return std::any_of(p.begin(),p.end(),[](auto& c) { return c.r!=0; }); }
std::array<double,2> center_of(const Corner& a,const Corner& b) {
    const auto m=wkern::sketch_arc::center_point(a.x,a.y,b.x,b.y,std::abs(a.r),(a.r>0)!=a.large?1:-1);
    require(!m.shorter,"the radius of an arc is less than half the distance between its ends");
    return {m.mx,m.my};
}
double signed_area(const std::vector<Corner>& p) {
    double twice=0;
    for (std::size_t i=0;i<p.size();++i) {
        const auto& a=p[i];
        const auto& b=p[(i+1)%p.size()];
        twice+=a.x*b.y-b.x*a.y;
        if (a.r==0) continue;
        // The segment between the arc and its chord: r² (t - sin t), t the angle of the arc.
        const double r=std::abs(a.r);
        double t=2*wkern::dmath::asin(std::min(1.,wkern::dmath::hypot(b.x-a.x,b.y-a.y)/(2*r)));
        if (a.large) t=2*wkern::pi_d-t;
        twice+=(a.r>0?1:-1)*r*r*(t-wkern::dmath::sin(t));
    }
    return twice/2;
}

std::vector<Corner> backwards(const std::vector<Corner>& p) {
    std::vector<Corner> out;
    for (std::size_t i=p.size();i-->0;) {
        const Corner& arc=p[(i+p.size()-1)%p.size()]; // the piece that ends here
        out.push_back({p[i].x,p[i].y,-arc.r+0.,arc.large});
    }
    return out;
}

// ---------------------------------------------------------------- the pieces of a line
namespace {
using V=std::array<double,2>;
V operator+(V a,V b) { return {a[0]+b[0],a[1]+b[1]}; }
V operator*(V a,double t) { return {a[0]*t,a[1]*t}; }
double cross(V a,V b) { return a[0]*b[1]-a[1]*b[0]; }

struct Piece {
    Corner a,b;
    V m{};
    Piece(const Corner& from,const Corner& to):a(from),b(to) {
        if (a.r!=0) m=center_of(a,b);
        require(a.x!=b.x || a.y!=b.y,"two equal corners after each other");
    }
    bool line() const { return a.r==0; }
    V along() const { const double x=b.x-a.x,y=b.y-a.y,l=wkern::dmath::hypot(x,y); return {x/l,y/l}; }
    // How far a point is to the left of it, and the direction in which that grows.
    double left(V p,V& up) const {
        if (line()) {
            const V e=along();
            up={-e[1],e[0]};
            return up[0]*(p[0]-a.x)+up[1]*(p[1]-a.y);
        }
        const double s=a.r>0?1:-1,x=p[0]-m[0],y=p[1]-m[1],l=wkern::dmath::hypot(x,y);
        up={-s*x/l,-s*y/l};
        return s*(std::abs(a.r)-l);
    }
};
std::vector<Piece> pieces_of(const std::vector<Corner>& p,bool closed) {
    std::vector<Piece> out;
    for (std::size_t i=0;i+(closed?0:1)<p.size();++i) out.emplace_back(p[i],p[(i+1)%p.size()]);
    return out;
}
// Do two pieces go on in the same direction (or straight back) where they meet?
bool smooth(const Piece& before,const Piece& after,V q) {
    V a,b;
    before.left(q,a);
    after.left(q,b);
    return std::abs(cross(a,b))<1e-3;
}
// The point near their corner q that is so far to the left of both (Newton; for two lines the first step is there).
V meet(const Piece& before,const Piece& after,V q,double from_before,double from_after) {
    V p=q,a,b;
    for (int i=0;i<40;++i) {
        const double x=before.left(p,a)-from_before,y=after.left(p,b)-from_after,det=cross(a,b);
        if (std::abs(det)<1e-6) break;
        const V step{(y*a[1]-x*b[1])/det,(x*b[0]-y*a[0])/det};
        p=p+step;
        if (std::abs(step[0])+std::abs(step[1])<1e-9) return p;
    }
    throw Error("two sides do not meet there");
}
}
std::vector<Corner> side_moved(std::vector<Corner> p,std::size_t i,double d) {
    const auto pieces=pieces_of(p,true);
    const std::size_t n=p.size(),j=(i+1)%n;
    const Piece& it=pieces.at(i);
    const Piece& before=pieces[(i+n-1)%n];
    const Piece& after=pieces[j];
    const V q0{p[i].x,p[i].y},q1{p[j].x,p[j].y};
    auto shift=[&](std::size_t k,V by) { p[k].x+=by[0]; p[k].y+=by[1]; };
    if (!it.line()) {
        const bool s0=smooth(before,it,q0),s1=smooth(it,after,q1);
        if (s0 || s1) { // a rounded end goes along the lines beside it
            const V e=before.along(),f=after.along();
            require(s0 && s1 && before.line() && after.line() && std::abs(cross(e,f))<1e-9 && e[0]*f[0]+e[1]*f[1]<0,
                    "push: this side runs on smoothly into the next one; change its radius instead");
            const V by=e*(it.a.r>0?-d:d);
            shift(i,by); shift(j,by);
            return p;
        }
        p[i].r-=d;
        require(p[i].r*it.a.r>0,"push: nothing would be left of the arc");
    }
    V up;
    it.left(q0,up);
    // Where the side meets its neighbor in corner k. An arc that runs on smoothly from a line goes along with it, if the side beyond
    // the arc lets it.
    auto corner=[&](std::size_t k,V q,const Piece& neighbor,const Piece& beyond,std::size_t far,bool first) {
        const Piece& a=first?neighbor:it;
        const Piece& b=first?it:neighbor;
        if (!smooth(a,b,q)) {
            const V to=meet(a,b,q,first?0:d,first?d:0);
            p[k].x=to[0]; p[k].y=to[1];
            return;
        }
        shift(k,up*d);
        if (neighbor.line()) return;
        require(beyond.line() && std::abs(cross(beyond.along(),up))<1e-9,"push: the arc beside this side cannot go along");
        shift(far,up*d);
    };
    corner(i,q0,before,pieces[(i+n-2)%n],(i+n-1)%n,true);
    corner(j,q1,after,pieces[(j+1)%n],(j+1)%n,false);
    // An arc keeps its center: with its other end somewhere else it can grow past half a circle, or shrink below it.
    for (const std::size_t k:{(i+n-1)%n,i,j}) if (p[k].r!=0) {
        const auto stays=[&] {
            const V m=center_of(p[k],p[(k+1)%n]),was=pieces[k].m;
            const V moved{p[k].x-pieces[k].a.x,p[k].y-pieces[k].a.y};
            return std::abs(m[0]-was[0])+std::abs(m[1]-was[1])<1e-3 ||
                   std::abs(m[0]-was[0]-moved[0])+std::abs(m[1]-was[1]-moved[1])<1e-3;
        };
        if (stays()) continue;
        p[k].large=!p[k].large;
        require(stays(),"push: the arc beside this side cannot go along");
    }
    return p;
}

// ---------------------------------------------------------------- walls
bool is_wall(const std::string& s) { return s=="wall_x" || s=="wall_y" || s=="wall_z"; }
bool is_prism(const std::string& s) { return s=="prism_x" || s=="prism_y" || s=="prism_z"; }

namespace {
// The line of a wall moved `d` to the left.
std::vector<Corner> beside(const std::vector<Corner>& line,bool closed,double d) {
    const auto pieces=pieces_of(line,closed);
    const std::size_t n=line.size(),m=pieces.size();
    for (auto& it:pieces) require(it.line() || (it.a.r-d)*it.a.r>0,"an arc in a wall is tighter than the wall is thick");
    std::vector<Corner> out(n);
    for (std::size_t i=0;i<n;++i) {
        const Piece& before=pieces[!closed && i==0?0:(i+m-1)%m];
        const Piece& after=pieces[!closed && i+1==n?m-1:i%m];
        const V q{line[i].x,line[i].y};
        V a,b;
        before.left(q,a);
        after.left(q,b);
        const double c=1+a[0]*b[0]+a[1]*b[1];
        require(c>0.02,"a wall cannot turn back on itself");
        const V to=smooth(before,after,q)?q+(a+b)*(d/c):meet(before,after,q,d,d);
        out[i].x=um(to[0]);
        out[i].y=um(to[1]);
    }
    for (std::size_t i=0;i<m;++i) if (const double r=line[i].r; r!=0) {
        auto& c=out[i];
        const auto& to=out[(i+1)%n];
        c.r=um(r-d);
        c.large=line[i].large;
        // On the grid the ends of a half circle can be a hair further apart than its diameter.
        const double half=wkern::dmath::hypot(to.x-c.x,to.y-c.y)/2;
        if (half>std::abs(c.r) && half<std::abs(c.r)+.002) c.r=std::copysign(std::ceil(half*1e9+1)/1e9,r);
    }
    return out;
}
}
Outline outline(const W& w) {
    require(w.a.size()==7,"wall: [kind, line, left, right, closed, begin, height] expected");
    const auto line=profile_of(w.a[1]);
    const double left=num(w.a[2]),right=num(w.a[3]);
    const bool closed=num(w.a[4])!=0;
    require(left+right>0,"a wall needs a thickness");
    require(line.size()>=(!closed || has_arcs(line)?2u:3u),"a wall needs a line");
    Outline o;
    o.outer=beside(line,closed,left);
    auto other=beside(line,closed,-right);
    if (closed) {
        o.inner=std::move(other);
        o.left_outside=std::abs(signed_area(o.outer))>=std::abs(signed_area(o.inner));
        if (!o.left_outside) std::swap(o.outer,o.inner);
        return o;
    }
    const auto back=backwards(other);
    o.outer.insert(o.outer.end(),back.begin(),back.end());
    return o;
}
std::vector<W> without_walls(const W& shape) {
    const std::string& s=shape.a.at(0).s;
    std::vector<W> out;
    if (s=="rotate" || s=="pattern") {
        for (auto& inner:without_walls(shape.a.at(1))) { out.push_back(shape); out.back().a[1]=std::move(inner); }
        return out;
    }
    if (!is_wall(s)) return {shape};
    const auto o=outline(shape);
    for (auto* p:{&o.outer,&o.inner}) if (!p->empty()) {
        W w=w_list();
        w.a={w_text(std::string("prism_")+s.back()),w_profile(*p),shape.a[5],shape.a[6]};
        out.push_back(std::move(w));
    }
    return out;
}

// ---------------------------------------------------------------- places
std::optional<Step> Step::of(P axis,double degrees,NP d) {
    const auto turn=cube_turn(axis,degrees);
    if (!turn) return {};
    Step s;
    s.d=d;
    s.m=*turn;
    return s;
}
double Step::plain(double x) { return std::nearbyint(x*1e9)/1e9; }
NP Step::turn(NP p) const {
    const double x[3]={p.x,p.y,p.z};
    double y[3];
    for (std::size_t i=0;i<3;++i) y[i]=m[i][0]*x[0]+m[i][1]*x[1]+m[i][2]*x[2]+0.;
    return {y[0],y[1],y[2]};
}
NP Step::operator()(NP p) const { p=turn(p); return {plain(p.x+d.x),plain(p.y+d.y),plain(p.z+d.z)}; }

std::optional<W> placed(W v,const Step& s) {
    const std::string kind=v.a.at(0).s;
    if (kind=="pattern") {
        auto shape=placed(v.a.at(1),s);
        if (!shape) return {};
        v.a[1]=std::move(*shape);
        for (std::size_t i=2;i<v.a.size();++i) v.a[i].a.at(0)=w_point(s.turn(point3(v.a[i].a.at(0))));
    } else if (kind=="box") {
        const NP p=s(point3(v.a.at(1)));
        NP size=s.turn(point3(v.a.at(2))),low=p;
        for (int k=0;k<3;++k) if (at(size,k)<0) { at(low,k)=Step::plain(at(low,k)+at(size,k)); at(size,k)=-at(size,k); }
        v.a[1]=w_point(low);
        v.a[2]=w_point(size);
    } else if (kind=="cyl" || kind=="cone" || kind=="sphere") {
        NP o=s(point3(v.a.at(1)));
        if (kind!="sphere") {
            NP z=s.turn(axis_of(v.a.back()));
            for (int k=0;k<3;++k) {
                NP e;
                at(e,k)=at(z,k);
                if (std::abs(at(z,k))!=1 || e.x!=z.x || e.y!=z.y || e.z!=z.z) continue;
                if (at(z,k)<0) { // along the positive axis: start at the other end
                    at(o,k)=Step::plain(at(o,k)-num(v.a.at(v.a.size()-2)));
                    if (kind=="cone") std::swap(v.a.at(2),v.a.at(3));
                }
                v.a.back()=w_text(std::string(1,char('x'+k)));
                z={};
                break;
            }
            if (z.x!=0 || z.y!=0 || z.z!=0) v.a.back()=w_point(z);
        }
        v.a[1]=w_point(o);
    } else if (is_prism(kind) || is_wall(kind)) {
        const int k=kind.back()-'x';
        const std::size_t b=v.a.size()-2; // where it begins, and after that its length
        const Flat f(k);
        NP e,eu,ev;
        at(e,k)=at(eu,f.u)=at(ev,f.v)=1;
        e=s.turn(e);
        const int K=e.x!=0?0:e.y!=0?1:2;
        const Flat F(K);
        NP begin,end;
        at(begin,k)=num(v.a.at(b)); at(end,k)=num(v.a.at(b))+num(v.a.at(b+1));
        begin=s(begin); end=s(end);
        // Whether the profile runs the other way round in its new axes.
        eu=s.turn(eu); ev=s.turn(ev);
        const bool over=at(eu,F.u)*at(ev,F.v)-at(eu,F.v)*at(ev,F.u)<0;
        auto corners=profile_of(v.a.at(1));
        for (auto& c:corners) {
            NP p;
            at(p,f.u)=c.x; at(p,f.v)=c.y;
            p=s(p);
            c.x=at(p,F.u); c.y=at(p,F.v);
            if (over) c.r=-c.r;
        }
        if (over && is_wall(kind)) std::swap(v.a.at(2),v.a.at(3));
        v.a[1]=w_profile(corners);
        v.a[0]=w_text(kind.substr(0,kind.size()-1)+"xyz"[K]);
        v.a[b]=w_number(std::min(at(begin,K),at(end,K)));
    } else {
        if (s.m[0][0]!=1 || s.m[1][1]!=1) return {};
        const std::size_t i=kind=="revolved"?2:kind=="rotate"?5:kind=="part"?4:1;
        const NP p=point3(v.a.at(i));
        v.a[i]=w_point({Step::plain(p.x+s.d.x),Step::plain(p.y+s.d.y),Step::plain(p.z+s.d.z)});
    }
    return v;
}

// ---------------------------------------------------------------- reflected
namespace {
void negate(W& w) { // as text: a decimal stays the same decimal
    if (num(w)==0) return;
    if (w.s[0]=='-') w.s.erase(0,1); else w.s.insert(0,1,'-');
}
void reflect(W& point,int k) { point3(point); negate(point.a[std::size_t(k)]); }
// A stretch from b over l along the axis of the plane: it begins where it ended.
void reflect_stretch(W& b,const W& l) { b=w_number(Step::plain(-(num(b)+num(l)))+0.); }
}
std::optional<W> mirrored(W v,int k) {
    const std::string kind=v.a.at(0).s;
    auto inner=[&] {
        auto shape=mirrored(v.a.at(1),k);
        if (shape) v.a[1]=std::move(*shape);
        return bool(shape);
    };
    if (kind=="rotate") { // M R(a, t) M = R(M a, -t)
        if (!inner()) return {};
        reflect(v.a.at(2),k); negate(v.a.at(3)); reflect(v.a.at(4),k); reflect(v.a.at(5),k);
    } else if (kind=="pattern") {
        if (!inner()) return {};
        for (std::size_t i=2;i<v.a.size();++i) reflect(v.a[i].a.at(0),k);
    } else if (kind=="box") {
        reflect_stretch(v.a.at(1).a.at(std::size_t(k)),v.a.at(2).a.at(std::size_t(k)));
    } else if (kind=="cyl" || kind=="cone") {
        W& axis=v.a.back();
        if (axis.kind!='"') { reflect(v.a.at(1),k); reflect(axis,k); }
        else if (axis.s[0]-'x'!=k) reflect(v.a.at(1),k);
        else {
            reflect_stretch(v.a.at(1).a.at(std::size_t(k)),v.a.at(v.a.size()-2));
            if (kind=="cone") std::swap(v.a.at(2),v.a.at(3));
        }
    } else if (kind=="sphere") reflect(v.a.at(1),k);
    else if (kind=="torus") {
        reflect(v.a.at(1),k);
        const double begin=num(v.a.at(4)),end=num(v.a.at(5));
        if (k<2 && std::abs(end-begin)<360) {
            const double b=(k==0?180:0)-end,full=360*std::floor(b/360);
            v.a[4]=w_number(b-full);
            v.a[5]=w_number(b-full+end-begin);
        }
    } else if (kind=="revolved") {
        reflect(v.a.at(2),k);
        if (k==2) for (auto& q:v.a.at(1).a) negate(q.a.at(1));
    } else if (is_prism(kind) || is_wall(kind)) {
        const std::size_t b=v.a.size()-2;
        if (kind.back()-'x'==k) { reflect_stretch(v.a.at(b),v.a.at(b+1)); return v; }
        const std::size_t c=Flat(kind.back()-'x').u==k?0:1;
        for (auto& q:v.a.at(1).a) { negate(q.a.at(c)); if (q.a.size()>2) negate(q.a[2]); }
        if (is_wall(kind)) std::swap(v.a.at(2),v.a.at(3));
    } else return {};
    return v;
}
std::optional<W> mirrored_operation(W op,int k) {
    const std::string kind=op.a.at(0).s;
    if (kind=="base" || kind=="add" || kind=="subtract" || kind=="intersect") {
        auto shape=mirrored(op.a.at(1),k);
        if (!shape) return {};
        op.a[1]=std::move(*shape);
        return op;
    }
    if (kind=="offset") return op;
    // A choice of edges by their boxes, or of faces by a point.
    W& choice=op.a.at(1);
    if (choice.kind!='{') return {};
    for (auto& [name,list]:choice.o) {
        if (name=="points") for (auto& p:list.a) reflect(p,k);
        if (name=="list") for (auto& box:list.a) {
            for (auto& p:box.a) reflect(p,k);
            std::swap(box.a.at(0).a[std::size_t(k)],box.a.at(1).a[std::size_t(k)]);
        }
    }
    if (kind=="chamfer" || kind=="fillet") {
        if (op.a.at(2).kind=='{') for (auto& [name,points]:op.a[2].o) if (name=="face") for (auto& p:points.a) reflect(p,k);
    } else if (kind=="draft") { reflect(op.a.at(2),k); reflect(op.a.at(3),k); }
    else if (kind=="move_faces") reflect(op.a.at(2),k);
    else if (kind!="shell" && kind!="thicken" && kind!="delete_faces" && kind!="offset_faces") return {};
    return op;
}
} // namespace concrete::recipe
