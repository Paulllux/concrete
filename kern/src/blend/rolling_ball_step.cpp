#include "blend/rolling_ball.h"
#include "core/read_double.h"
#include <cctype>
#include <cmath>
#include <map>
#include <string_view>

// Reads the AP214 output of the kernel back as hull. Only the entities the writer uses: points, axes, line, circle,
// ellipse, B-spline curve (also rational), plane, cylinder, cone, sphere, torus, B-spline surface, loops, faces and
// one closed shell. Only the place of every entity is kept; an entity is read from the text when it is used.
namespace wkern::rolling_ball {
namespace {
struct Arg {
    char t=0; // n number, r reference, s text (not kept), e enumeration, l list, $ empty, * derived
    double n=0;
    int r=0;
    std::string_view s;
    std::vector<Arg> l;
};
struct Ent {
    std::string_view type;
    std::vector<Arg> a;
    std::map<std::string_view,std::vector<Arg>> parts; // complex entity
};
struct Reader {
    std::string_view t;
    std::size_t i=0;
    void blank() { while (i<t.size() && std::isspace((unsigned char)t[i])) ++i; }
    std::string_view name() {
        blank();
        std::size_t b=i;
        while (i<t.size() && (std::isalnum((unsigned char)t[i]) || t[i]=='_')) ++i;
        return t.substr(b,i-b);
    }
    Arg arg() {
        blank();
        Arg a;
        require(i<t.size(),"STEP: unexpected end");
        char c=t[i];
        if (c=='(') { a.t='l'; a.l=list(); return a; }
        if (c=='#') {
            ++i; a.t='r';
            a.r=integer();
            return a;
        }
        if (c=='\'') { a.t='s'; text(); return a; }
        if (c=='.') {
            a.t='e'; ++i;
            std::size_t b=i;
            while (i<t.size() && t[i]!='.') ++i;
            a.s=t.substr(b,i-b); ++i;
            return a;
        }
        if (c=='$') { a.t='$'; ++i; return a; }
        if (c=='*') { a.t='*'; ++i; return a; }
        if (std::isalpha((unsigned char)c)) { // typed value, such as LENGTH_MEASURE(1.)
            a.t='l'; a.s=name(); a.l=list(); return a;
        }
        a.t='n';
        a.n=number();
        return a;
    }
    // Past a text between quotes; a doubled quote belongs to the text.
    void text() {
        do {
            i=t.find('\'',i+1);
            require(i!=t.npos,"STEP: unexpected end");
            ++i;
        } while (i<t.size() && t[i]=='\'');
    }
    double number() {
        std::size_t b=i;
        while (i<t.size() && (std::isdigit((unsigned char)t[i]) || t[i]=='.' || t[i]=='-' || t[i]=='+' || t[i]=='E' || t[i]=='e')) ++i;
        // Directly from the text (no copy): from_chars reads "1." and "1.E-9" like strtod, with the same value as
        // without the point.
        double n=0;
        auto res=read_double(t.data()+b,t.data()+i,n);
        require(res.ec==std::errc() && i>b,"STEP: invalid number");
        return n;
    }
    // A non-negative integer (an entity number).
    int integer() {
        std::size_t b=i;
        long long n=0;
        while (i<t.size() && std::isdigit((unsigned char)t[i])) { n=n*10+(t[i]-'0'); require(n<=2147483647,"STEP: number too large"); ++i; }
        require(i>b,"STEP: number expected");
        return int(n);
    }
    void sign(char c,const char* error) {
        blank();
        require(i<t.size() && t[i]==c,error);
        ++i;
    }
    Ent entity() {
        Ent e;
        blank();
        if (t[i]!='(') {
            e.type=name();
            e.a=list();
            return e;
        }
        e.type=t.substr(i++,1);
        for (blank();t[i]!=')';blank()) {
            auto n=name();
            e.parts[n]=list();
        }
        return e;
    }
    // Three numbers of a point or direction: TYPE('',(x,y,z)), without building the arguments.
    P triple(std::string_view type,const char* error) {
        require(name()==type,error);
        sign('(',error);
        blank();
        text();
        sign(',',error);
        double x[3];
        for (int j=0;j<3;++j) {
            sign(j?',':'(',"STEP: point with three numbers expected");
            blank();
            x[j]=number();
        }
        return {x[0],x[1],x[2]};
    }
    std::vector<Arg> list() {
        blank();
        require(t[i]=='(',"STEP: list expected");
        ++i;
        std::vector<Arg> r;
        blank();
        if (t[i]==')') { ++i; return r; }
        for (;;) {
            r.push_back(arg());
            blank();
            if (t[i]==',') { ++i; continue; }
            require(t[i]==')',"STEP: list not closed");
            ++i;
            return r;
        }
    }
};

P one(P a) { double l=norm(a); require(l>0,"STEP: zero direction"); return a/l; }
P transverse(P z) { return one(cross(z,std::abs(z.z)<0.7?P{0,0,1}:P{1,0,0})); }

struct File {
    std::string_view t;
    std::vector<std::size_t> place; // by number: where the entity begins behind the '=' (npos: no such entity)
    explicit File(std::string_view text):t(text) {
        auto d=t.find("DATA;");
        require(d!=t.npos,"STEP: no DATA");
        Reader l{t,d+5};
        for (l.blank();l.i<t.size() && t.compare(l.i,6,"ENDSEC");l.blank()) {
            l.sign('#',"STEP: entity expected");
            const auto id=std::size_t(l.integer());
            l.sign('=',"STEP: = expected");
            l.blank();
            if (id>=place.size()) place.resize(id+1,t.npos);
            if (place[id]==t.npos) place[id]=l.i;
            while (l.i<t.size() && t[l.i]!=';') {
                if (t[l.i]=='\'') l.text(); else ++l.i;
            }
            l.sign(';',"STEP: ; expected");
        }
    }
    Reader reader(int id) const {
        require(id>=0 && std::size_t(id)<place.size() && place[std::size_t(id)]!=t.npos,"STEP: missing entity");
        return {t,place[std::size_t(id)]};
    }
    Reader reader(const Arg& a) const { require(a.t=='r',"STEP: reference expected"); return reader(a.r); }
    Ent at(int id) const { return reader(id).entity(); }
    Ent at(const Arg& a) const { return reader(a).entity(); }
    P point(const Arg& a) const { return reader(a).triple("CARTESIAN_POINT","STEP: point expected"); }
    P direction(const Arg& a) const { return one(reader(a).triple("DIRECTION","STEP: direction expected")); }
    void axis(const Arg& a,P& o,P& z,P& x) const {
        const Ent s=at(a);
        require(s.type=="AXIS2_PLACEMENT_3D","STEP: axis expected");
        o=point(s.a.at(1));
        z=s.a.at(2).t=='r'?direction(s.a[2]):P{0,0,1};
        x=s.a.at(3).t=='r'?direction(s.a[3]):transverse(z);
        x=one(x-z*dot(x,z));
    }
};

// Normalized knot vector from multiplicities and values.
Row knots(const std::vector<Arg>& m,const std::vector<Arg>& k) {
    require(m.size()==k.size() && !k.empty(),"STEP: knots and multiplicities");
    Row r;
    double a=k.front().n,b=k.back().n;
    require(b>a,"STEP: empty knot interval");
    for (std::size_t i=0;i<k.size();++i)
        for (int j=0;j<int(m[i].n);++j) r.push_back(i+1==k.size()?1.:(k[i].n-a)/(b-a));
    r.front()=0;
    return r;
}

Curve bspline(const File& b,const Ent& x) {
    const std::vector<Arg>* head=nullptr,*kn=nullptr,*gew=nullptr;
    if (x.type=="B_SPLINE_CURVE_WITH_KNOTS") { head=&x.a; kn=&x.a; }
    else {
        require(x.type=="(" && x.parts.count("B_SPLINE_CURVE") && x.parts.count("B_SPLINE_CURVE_WITH_KNOTS"),
            "STEP: unknown curve");
        head=&x.parts.at("B_SPLINE_CURVE");
        kn=&x.parts.at("B_SPLINE_CURVE_WITH_KNOTS");
        if (x.parts.count("RATIONAL_B_SPLINE_CURVE")) gew=&x.parts.at("RATIONAL_B_SPLINE_CURVE");
    }
    int o=x.type=="(" ? 0 : 1; // name field
    Curve k;
    k.g=int((*head)[o].n);
    for (auto& p:(*head)[o+1].l) k.p.push_back(b.point(p));
    int m=x.type=="(" ? 0 : o+5;
    k.k=knots((*kn)[m].l,(*kn)[m+1].l);
    if (gew) for (auto& w:(*gew)[0].l) k.w.push_back(w.n);
    else k.w.assign(k.p.size(),1.);
    require(k.w.size()==k.p.size() && k.k.size()==k.p.size()+k.g+1,"STEP: incomplete B-spline");
    return k;
}

Patch bface(const File& b,const Ent& x) {
    const std::vector<Arg>* head=nullptr,*kn=nullptr,*gew=nullptr;
    if (x.type=="B_SPLINE_SURFACE_WITH_KNOTS") { head=&x.a; kn=&x.a; }
    else {
        require(x.type=="(" && x.parts.count("B_SPLINE_SURFACE") && x.parts.count("B_SPLINE_SURFACE_WITH_KNOTS"),
            "STEP: unknown surface");
        head=&x.parts.at("B_SPLINE_SURFACE");
        kn=&x.parts.at("B_SPLINE_SURFACE_WITH_KNOTS");
        if (x.parts.count("RATIONAL_B_SPLINE_SURFACE")) gew=&x.parts.at("RATIONAL_B_SPLINE_SURFACE");
    }
    int o=x.type=="(" ? 0 : 1;
    Patch l;
    l.gu=int((*head)[o].n); l.gv=int((*head)[o+1].n);
    for (auto& row:(*head)[o+2].l) {
        auto& r=l.p.emplace_back();
        for (auto& p:row.l) r.push_back(b.point(p));
    }
    int m=x.type=="(" ? 0 : o+7;
    l.ku=knots((*kn)[m].l,(*kn)[m+2].l);
    l.kv=knots((*kn)[m+1].l,(*kn)[m+3].l);
    for (std::size_t i=0;i<l.p.size();++i) {
        auto& w=l.w.emplace_back();
        if (gew) for (auto& g:(*gew)[0].l.at(i).l) w.push_back(g.n);
        else w.assign(l.p[i].size(),1.);
    }
    return l;
}

// Elliptical arc with semi-axes a (along x) and c, counter-clockwise about z from p to q.
Curve elliptic_arc(P o,P z,P x,double a,double c,P p,P q) {
    P y=cross(z,x);
    auto to=[&](P v) { P d=v-o; return P{dot(d,x)/a,dot(d,y)/c,0}; };
    auto back=[&](P u) { return o+x*(a*u.x)+y*(c*u.y)+z*0.; };
    Curve k=arc({},{0,0,1},to(p),to(q));
    for (auto& v:k.p) v=back(v);
    // The height along z stays that of the ellipse; the end points exact.
    k.p.front()=p; k.p.back()=q;
    return k;
}

Curve curve(const File& b,const Arg& ref,P p,P q,bool sense) {
    Ent x=b.at(ref);
    while (x.type=="SURFACE_CURVE" || x.type=="SEAM_CURVE") x=b.at(Arg(x.a.at(1)));
    if (x.type=="LINE") return nurbs::line(p,q);
    if (x.type=="CIRCLE" || x.type=="ELLIPSE") {
        P o,z,ax;
        b.axis(x.a.at(1),o,z,ax);
        if (!sense) std::swap(p,q);
        Curve k=x.type=="CIRCLE" ? arc(o,z,p,q) : elliptic_arc(o,z,ax,x.a.at(2).n,x.a.at(3).n,p,q);
        return sense?k:nurbs::times(k);
    }
    Curve k=bspline(b,x);
    if (!sense) k=nurbs::times(k);
    double s=std::max(1.,norm(p)+norm(q));
    require(norm(k.p.front()-p)<1e-9*s && norm(k.p.back()-q)<1e-9*s,"STEP: B-spline edge not between its vertices");
    k.p.front()=p; k.p.back()=q;
    return k;
}

Surface surface(const File& b,const Arg& ref) {
    const Ent x=b.at(ref);
    Surface d;
    if (x.type=="PLANE") { d.kind=Surface::plane; b.axis(x.a.at(1),d.o,d.z,d.x); return d; }
    if (x.type=="CYLINDRICAL_SURFACE") { d.kind=Surface::cylinder; b.axis(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; return d; }
    if (x.type=="CONICAL_SURFACE") {
        d.kind=Surface::cone; b.axis(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; d.angle=x.a.at(3).n; return d;
    }
    if (x.type=="SPHERICAL_SURFACE") { d.kind=Surface::sphere; b.axis(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; return d; }
    if (x.type=="TOROIDAL_SURFACE") {
        d.kind=Surface::torus; b.axis(x.a.at(1),d.o,d.z,d.x); d.R=x.a.at(2).n; d.r=x.a.at(3).n; return d;
    }
    d.kind=Surface::spline;
    d.patch=bface(b,x);
    d.patch.check();
    return d;
}
}

// A whole sphere: its only edge is the seam from pole to pole, there and back.
static bool whole_sphere(const Face& f) {
    return f.d.kind==Surface::sphere && f.loops.size()==1 && f.loops[0].size()==2 && f.loops[0][0]==-f.loops[0][1];
}
// It has no width between its edges, so two halves: the second edge is the seam turned half a turn about the axis through its ends.
static void halve(Hull& r,const Face& f) {
    const HullEdge seam=r.edges[std::size_t(std::abs(f.loops[0][0]))-1];
    const P up=r.points[std::size_t(seam.b)]-r.points[std::size_t(seam.a)],z=up/norm(up);
    HullEdge other=seam;
    for (auto& p:other.k.p) { const P q=p-f.d.o; p=f.d.o+z*(2*dot(q,z))-q; }
    r.edges.push_back(other);
    const int s=std::abs(f.loops[0][0]),o=int(r.edges.size());
    const P side=seam.k(.5)-f.d.o;
    for (bool first:{true,false}) {
        Face half=f;
        half.d.z=z; half.d.x=side/norm(side);
        // Counterclockwise about the outward normal: up the edge that lies further round, down the other.
        half.loops={first?std::vector<int>{o,-s}:std::vector<int>{s,-o}};
        if (!half.sense) half.loops={first?std::vector<int>{s,-o}:std::vector<int>{o,-s}};
        r.faces.push_back(std::move(half));
    }
}
void add_face(Hull& r,Face f) {
    if (whole_sphere(f)) halve(r,f);
    else r.faces.push_back(std::move(f));
}

Hull read_step_text(const std::string& text,bool multiple,bool voids) {
    const File b(text);
    Hull r;
    std::map<int,int> node,edge;
    auto point=[&](int id) {
        auto [it,created]=node.emplace(id,int(r.points.size()));
        if (created) {
            const Ent v=b.at(id);
            require(v.type=="VERTEX_POINT","STEP: vertex expected");
            r.points.push_back(b.point(v.a.at(1)));
        }
        return it->second;
    };
    auto hull_edge=[&](int id) {
        auto [it,created]=edge.emplace(id,int(r.edges.size())+1);
        if (created) {
            const Ent e=b.at(id);
            require(e.type=="EDGE_CURVE","STEP: edge expected");
            int a=point(e.a.at(1).r),c=point(e.a.at(2).r);
            bool sense=e.a.at(4).s=="T";
            r.edges.push_back({a,c,curve(b,e.a.at(3),r.points[a],r.points[c],sense)});
        }
        return it->second;
    };
    auto reversed=[](std::vector<int>& l) {
        std::reverse(l.begin(),l.end());
        for (int& i:l) i=-i;
    };
    auto read_shell=[&](int id,bool turned) {
        const Ent shell=b.at(id);
        require(shell.type=="CLOSED_SHELL","STEP: closed shell expected");
        for (auto& f:shell.a.at(1).l) {
            const Ent v=b.at(f);
            require(v.type=="ADVANCED_FACE","STEP: face expected");
            Face w;
            w.d=surface(b,v.a.at(2));
            w.sense=(v.a.at(3).s=="T")!=turned;
            for (auto& g:v.a.at(1).l) {
                const Ent bound=b.at(g);
                require(bound.type=="FACE_BOUND" || bound.type=="FACE_OUTER_BOUND","STEP: bound expected");
                bool sense=bound.a.at(2).s=="T";
                const Ent loop=b.at(bound.a.at(1));
                require(loop.type=="EDGE_LOOP","STEP: edge loop expected");
                std::vector<int> l;
                for (auto& o:loop.a.at(1).l) {
                    const Ent oe=b.at(o);
                    require(oe.type=="ORIENTED_EDGE","STEP: oriented edge expected");
                    int i=hull_edge(oe.a.at(3).r);
                    l.push_back(oe.a.at(4).s=="T"?i:-i);
                }
                if (sense==turned) reversed(l);
                if (bound.type=="FACE_OUTER_BOUND") w.loops.insert(w.loops.begin(),l);
                else w.loops.push_back(l);
            }
            add_face(r,std::move(w));
        }
    };
    int shells=0;
    for (std::size_t id=0;id<b.place.size();++id) {
        if (b.place[id]==text.npos) continue;
        const auto type=b.reader(int(id)).name();
        const bool hollow=type=="BREP_WITH_VOIDS";
        if (hollow && !voids) throw Unsupported("fillet: solid with cavities");
        if (!hollow && type!="MANIFOLD_SOLID_BREP") continue;
        ++shells;
        const Ent e=b.at(int(id));
        read_shell(e.a.at(1).r,false);
        if (hollow) for (auto& h:e.a.at(2).l) {
            // The shell under .F. is the cavity as a solid of its own, normals outward: turned round here.
            const Ent inner=b.at(h);
            require(inner.type=="ORIENTED_CLOSED_SHELL","STEP: a cavity needs an oriented closed shell");
            read_shell(inner.a.at(2).r,inner.a.at(3).s!="T");
            r.hollow=true;
        }
    }
    require(multiple?shells>=1:shells==1,"fillet: exactly one closed shell expected");
    return r;
}

// The connected parts of a hull (faces that share edges), each as a hull of its own.
std::vector<Hull> parts(const Hull& r,std::vector<std::vector<int>>* faces) {
    const std::size_t n=r.faces.size();
    std::vector<std::size_t> parent(n);
    for (std::size_t i=0;i<n;++i) parent[i]=i;
    auto locate=[&](std::size_t i){ while (parent[i]!=i) i=parent[i]=parent[parent[i]]; return i; };
    std::vector<std::size_t> first(r.edges.size(),n);
    for (std::size_t i=0;i<n;++i) for (auto& l:r.faces[i].loops) for (int id:l) {
        auto& e=first[std::abs(id)-1];
        if (e==n) e=i; else parent[locate(i)]=locate(e);
    }
    std::vector<Hull> out;
    std::vector<std::size_t> part(n,n);
    std::vector<int> new_edge(r.edges.size(),0);
    // A vertex can be shared by two parts that touch only in that vertex (two solids meeting in a point): each part
    // gets its own copy, so the index is per (part, vertex). An index from another part pointed outside this part's
    // vertex list (an out-of-bounds read, so the outcome changed from run to run).
    std::map<std::pair<std::size_t,int>,int> new_point;
    for (std::size_t i=0;i<n;++i) {
        const std::size_t w=locate(i);
        if (part[w]==n) { part[w]=out.size(); out.emplace_back(); out.back().deviation=r.deviation; if (faces) faces->emplace_back(); }
        if (faces) (*faces)[part[w]].push_back(int(i));
        Hull& d=out[part[w]];
        const std::size_t dn=part[w];
        Face v=r.faces[i];
        for (auto& l:v.loops) for (int& id:l) {
            const std::size_t j=std::size_t(std::abs(id)-1);
            if (!new_edge[j]) {
                const HullEdge& e=r.edges[j];
                auto point=[&](int q) {
                    auto [it,created]=new_point.try_emplace({dn,q},int(d.points.size()));
                    if (created) d.points.push_back(r.points[q]);
                    return it->second;
                };
                d.edges.push_back({point(e.a),point(e.b),e.k});
                new_edge[j]=int(d.edges.size());
            }
            id=id>0?new_edge[j]:-new_edge[j];
        }
        d.faces.push_back(std::move(v));
    }
    return out;
}

double Hull::size() const {
    P a{1e300,1e300,1e300},z{-1e300,-1e300,-1e300};
    for (auto p:points) {
        a={std::min(a.x,p.x),std::min(a.y,p.y),std::min(a.z,p.z)};
        z={std::max(z.x,p.x),std::max(z.y,p.y),std::max(z.z,p.z)};
    }
    return points.empty()?1.:std::max(1e-3,norm(z-a));
}
}
