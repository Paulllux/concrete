// Booleans of solids of revolution with a common axis: intersection circles, laterals, volume and mesh.
#include "solids/coaxial.h"
#include "core/mesh_settings.h"
#include "solids/free.h"
#include "solids/radical.h"
#include "flux.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <numeric>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using Z = algebra::BigInt;
using Q = algebra::Fraction;
using X = algebra::Real;
using P = algebra::Poly;
using V = algebra::volume::Three;
using G = algebra::volume::Bounds;
using Vec = std::array<double,3>;
constexpr Point vertical{0,0,1};

Z dot(const Point& a,const Point& b) {
    return Z(a[0])*b[0]+Z(a[1])*b[1]+Z(a[2])*b[2];
}

Coord size(const Z& z) {
    auto s=z.text();
    Coord m;
    if (std::from_chars(s.data(),s.data()+s.size(),m).ec!=std::errc{})
        throw Unsupported("local size of the revolution outside 64 bits");
    return m;
}

Point difference(const Point& a,const Point& b) {
    return {size(Z(a[0])-b[0]),size(Z(a[1])-b[1]),size(Z(a[2])-b[2])};
}

double approximate(const X& x) {
    x.refine(72);
    return x.low().value();
}

// The section at p+t n is a disk or a set of rings. Every transition in the radial direction has radius²
// q(t)/d. A profile of revolution uses the even-odd rule.
struct Part {
    Id shape;
    X a,b;
    P q;
    Z d;
    Q middle; // axial parameter of the sphere center
    int side=1; // 1 on the positive and 2 on the negative profile half
};
P difference(const Part& a,const Part& b) {
    return a.q*b.d-b.q*a.d;
}

struct Strip {
    Id part;
    X low,high;
    int sense;
};
struct Band {
    Id lower=none,upper=none;
    Id strip=none; // none for planar closing rings, then from inside to outside
};
struct Ring {
    Id strip;
    X t;
};

struct Partition {
    struct Cap { X t; Z level; Coord height; };
    Point p{},n=vertical;
    Z scale=1;
    std::vector<Part> parts;
    std::vector<Strip> strips;
    std::vector<Ring> rings;
    std::vector<Band> bands;
    std::vector<Cap> caps;
};

// Where possible choose a local orthonormal frame, with a common scale so that the apex of the double cone is
// an integer too. For spheres at irrational mutual distances work in the world basis.
bool profiles(const std::vector<Operation>& ops,Geometry& g,Partition& o) {
    Point base=ops.front().corner,n{};
    bool spheres=true;
    for (const auto& b:ops) {
        if (b.shape==Shape::sphere) continue;
        if (b.shape!=Shape::cyl && b.shape!=Shape::cone && b.shape!=Shape::rev) return false;
        spheres=false;
        n=b.shape==Shape::rev ? vertical : b.direction;
        break;
    }
    if (spheres) {
        for (const auto& b:ops)
            if (b.corner!=base) { n=difference(b.corner,base); break; }
        if (n==Point{}) n=vertical;
    }
    const Z k=dot(n,n);
    if (!k.sign()) throw std::invalid_argument("zero axis of revolution");
    const Z l=k.root_floor();
    const bool world=algebra::compare(l*l,k) &&
        std::any_of(ops.begin(),ops.end(),[&](const auto& b){ return b.corner!=base; });
    if (world && std::any_of(ops.begin(),ops.end(),
            [](auto& b){return b.shape!=Shape::sphere && b.shape!=Shape::cyl;})) return false;
    if (world) { o.p=base; o.n=n; }
    else { g.origin=base; g.axis=n; }

    struct Piece {
        Id i;
        Q a,b;
        Z r,s;
        int side=1;
    };
    std::vector<Piece> pieces;
    Z scale=1;
    bool first=true;
    auto integer=[&](const Q& a) {
        if (first) { g.translation=a; first=false; }
        auto d=(a-g.translation).n;
        scale=(scale/gcd(scale,d))*d;
    };
    for (Id i=0;i<ops.size();++i) {
        const auto& b=ops[i];
        if ((i==0 && b.kind!=OpKind::base) ||
            (i && b.kind!=OpKind::min && b.kind!=OpKind::plus && b.kind!=OpKind::cut))
            return false;
        const auto v=difference(b.corner,base);
        Z h=dot(v,n);
        if (algebra::compare(h*h,k*dot(v,v))) return false;
        Q z(h,world?k:l);
        if (b.shape==Shape::sphere) {
            if (b.radius<=0) throw std::invalid_argument("sphere radius");
            if (!world) integer(z);
            pieces.push_back({i,z,z,b.radius,0});
            continue;
        }
        if (b.shape!=Shape::cyl && b.shape!=Shape::cone && b.shape!=Shape::rev) return false;
        auto axis=b.shape==Shape::rev ? vertical : b.direction;
        Z along=dot(n,axis);
        if (!along.sign() || algebra::compare(along*along,k*dot(axis,axis))) return false;
        auto line=[&](Q a,Q end,Z r,Z s,int side=1) {
            if (r.sign()<0 || s.sign()<0) throw std::invalid_argument("negative radius");
            if (!compare(a,end) || (!r.sign() && !s.sign())) return;
            if (compare(r,s)) integer(a+(end-a)*Q(r,r-s));
            pieces.push_back({i,a,end,r,s,side});
        };
        if (b.shape==Shape::rev) {
            if (b.profile.size()<3) throw std::invalid_argument("profile of revolution");
            auto a=b.profile.back();
            for (auto e:b.profile) {
                const Q from=z+Q(a[1])*along.sign(),until=z+Q(e[1])*along.sign();
                const Z r=a[0],s=e[0];
                // A profile may cross the axis. Fold the two half meridian planes onto each other only after
                // the parity check.
                if (r.sign()*s.sign()<0) {
                    const Q zero=from+(until-from)*Q(r,r-s);
                    line(from,zero,absolute(r),0,r.sign()<0?2:1);
                    line(zero,until,0,absolute(s),s.sign()<0?2:1);
                } else line(from,until,absolute(r),absolute(s),
                            r.sign()<0 || s.sign()<0 ? 2:1);
                a=e;
            }
        } else {
            if (b.length<=0 || (!b.radius && (b.shape==Shape::cyl || !b.end_radius)))
                throw std::invalid_argument("cylinder or cone without size");
            line(z,z+Q(b.length)*along.sign(),b.radius,b.shape==Shape::cyl?b.radius:b.end_radius);
        }
    }

    // Several profile slopes can have apexes with coprime denominators. Then keep the profile points on their
    // input grid and place every rational cone apex in its own axial chart.
    const bool local_tops=scale.bits()>1 && std::all_of(ops.begin(),ops.end(),
        [](const auto& v){return v.shape==Shape::rev;});
    if (local_tops) { g.translation=0; scale=1; }
    o.scale=g.size=scale;
    const auto t=P::x();
    for (const auto& s:pieces) {
        const auto& b=ops[s.i];
        Q a=(s.a-g.translation)*scale,e=(s.b-g.translation)*scale;
        Z r=s.r*scale,r1=s.s*scale;
        if (b.shape==Shape::sphere) {
            auto c=world ? b.corner : Point{0,0,size(a.t)};
            g.surfaces.push_back(algebra::sphere(c,size(r)));
            auto u=t*a.n-a.t;
            Z d=a.n*a.n;
            P q=d*r*r-u*u*dot(o.n,o.n);
            X low,high;
            if (world) {
                auto zero=isolate(q);
                low=zero.at(0); high=zero.at(1);
            } else {
                low=Q(a.t-r); high=Q(a.t+r);
            }
            o.parts.push_back({s.i,low,high,q,d,a});
        } else if (world) {
            // In the world chart p+t n the length of the ruling per unit t equals sqrt(k). The other end plane
            // lies at the signed zero of k(t-a)^2-length^2.
            auto h=b.length*dot(b.direction,n).sign();
            auto u=t*a.n-a.t;
            auto zero=isolate(k*u*u-a.n*a.n*h*h);
            X begin=a,end=zero.at(h>0 ? 1 : 0);
            o.caps.push_back({begin,dot(b.corner,n),0});
            o.caps.push_back({end,dot(b.corner,n),h});
            if (h<0) std::swap(begin,end);
            g.surfaces.push_back(algebra::cylinder(b.corner,b.direction,b.radius));
            o.parts.push_back({s.i,begin,end,r*r,1,{}});
        } else {
            if (compare(a,e)>0) { std::swap(a,e); std::swap(r,r1); }
            if (compare(r1,r)) {
                auto top=a+(e-a)*Q(-r,r1-r);
                auto slope=Q(r1-r)/(e-a);
                auto tan2=slope*slope;
                P z=t*top.n-top.t;
                Coord origin=0;
                if (local_tops && (top.n.bits()>1 || top.t.bits()>63))
                    g.caps.emplace(Id(g.surfaces.size()),EndCap{vertical,0,{},top});
                else origin=size(top.t);
                g.surfaces.push_back(algebra::cone({0,0,origin},vertical,tan2));
                o.parts.push_back({s.i,a,e,z*z*tan2.t,tan2.n*top.n*top.n,{},s.side});
            } else {
                g.surfaces.push_back(algebra::cylinder({},vertical,size(r)));
                o.parts.push_back({s.i,a,e,r*r,1,{},s.side});
            }
        }
    }
    return true;
}

std::vector<X> levels(const Partition& o,const Geometry& g) {
    std::vector<X> z;
    for (Id i=0;i<o.parts.size();++i) {
        const auto& a=o.parts[i];
        z.push_back(a.a); z.push_back(a.b);
        if (g.surfaces[i].kind==algebra::Kind::sphere) z.emplace_back(a.middle);
        for (Id j=0;j<i;++j) {
            const auto& b=o.parts[j];
            auto q=difference(a,b);
            if (q.degree()<1) continue;
            for (const auto& t:isolate(q))
                if (compare(t,a.a)>0 && compare(t,a.b)<0 &&
                    compare(t,b.a)>0 && compare(t,b.b)<0) z.push_back(t);
        }
    }
    std::stable_sort(z.begin(),z.end(),[](const auto& a,const auto& b){
        int k=order(a,b);
        return k<0 || (!k && a.exact_rational() && !b.exact_rational());
    });
    z.erase(std::unique(z.begin(),z.end(),[](const auto& a,const auto& b){return !order(a,b);}),z.end());
    return z;
}

// From outside to the axis. Toggle coincident surfaces at the same time.
std::vector<Id> section(Partition& o,const std::vector<Operation>& ops,const X& l,const X& h) {
    while (compare(l.high(),h.low())>=0) { l.refine(); h.refine(); }
    const X t((l.high()+h.low())/2);
    std::vector<Id> row,out;
    for (Id i=0;i<o.parts.size();++i)
        if (order(t,o.parts[i].a)>0 && order(t,o.parts[i].b)<0) row.push_back(i);
    auto cmp=[&](Id a,Id b){return sign(difference(o.parts[a],o.parts[b]),t);};
    std::stable_sort(row.begin(),row.end(),[&](Id a,Id b){return cmp(a,b)>0;});
    std::vector<int> inner(ops.size());
    bool previous=false;
    for (Id j=0;j<row.size();) {
        auto a=row[j];
        do {
            const auto& d=o.parts[row[j++]];
            inner[d.shape]^=d.side;
        } while (j<row.size() && !cmp(a,row[j]));
        bool t_now=inner[0]!=0;
        for (Id k=1;k<ops.size();++k) {
            if (ops[k].kind==OpKind::plus) t_now=t_now || inner[k];
            if (ops[k].kind==OpKind::min) t_now=t_now && !inner[k];
            if (ops[k].kind==OpKind::cut) t_now=t_now && inner[k];
        }
        if (t_now!=previous) {
            out.push_back(Id(o.strips.size()));
            o.strips.push_back({a,l,h,t_now?1:-1});
        }
        previous=t_now;
    }
    return out;
}

// Directions of the two chart axes of an intersection circle.
std::array<V,2> chart(const Point& n) {
    V a{1,0,0};
    if (n[0] || n[1]) a={-Z(n[1]),n[0],0};
    return {a,V{Z(n[1])*a[2]-Z(n[2])*a[1],Z(n[2])*a[0]-Z(n[0])*a[2],
                 Z(n[0])*a[1]-Z(n[1])*a[0]}};
}

struct End {
    Id face;
    bool lower; // lowest z on lateral, innermost circle at cap
    bool left; // material left of the outgoing profile arc
};

algebra::Extension radial(const X& t,const P& q) {
    if (!t.exact_rational()) return extend(t,q);
    auto a=t.low();
    Z r=q[2]*a.t*a.t+q[1]*a.t*a.n+q[0]*a.n*a.n;
    Z w=r.root_floor();
    if (!compare(w*w,r)) return {0,a.t,w,a.n};
    auto x=P::x();
    return {isolate(x*x-r).back(),a.t,x,a.n};
}

// Four chart seams on cylinder and cone, or four quadrant boundaries on the intersection circle of two spheres.
// Both neighboring faces share all nodes.
void couple(BRep& b,Partition& o,Id s,const X& t,End a,End e) {
    auto& g=*b.freeform;
    const auto id=Id(o.rings.size());
    o.rings.push_back({s,t});
    auto connect=[&](End end,Id h) {
        auto& m=o.bands[end.face];
        (end.lower ? m.lower : m.upper)=id;
        auto& f=b.faces[end.face];
        auto l=Id(b.loops.size());
        b.loops.push_back({h,end.face});
        if (m.strip==none && !end.lower) f.loops.insert(f.loops.begin(),l);
        else f.loops.push_back(l);
        return l;
    };
    Id h=Id(b.half_edges.size());
    Id forward=connect(a,h),back=connect(e,h+1);
    const auto ia=b.faces[a.face].surface.definition,ib=b.faces[e.face].surface.definition;
    auto& da=g.surfaces[ia];
    auto& db=g.surfaces[ib];
    const auto& d=o.parts[o.strips[s].part];
    Curve curve{-1};
    if ((g.caps.count(ia) && da.kind==algebra::Kind::cone) ||
        (g.caps.count(ib) && db.kind==algebra::Kind::cone)) {
        // The two local apex charts differ. Define the shared circle in the profile chart with the correct
        // level and radius².
        if (!t.exact_rational()) throw Unsupported("irrational profile height at local cone apex");
        const auto z=t.low();
        const Q r2=((Q(d.q[2])*z+d.q[1])*z+d.q[0])/d.d;
        const Coord top=z.sign()?0:1;
        const auto slope2=r2/((z-top)*(z-top));
        curve.definition=Id(g.curves.size());
        g.curves.emplace_back(algebra::cone({0,0,top},vertical,slope2),
                               algebra::face({0,0,size(z.n)},z.t));
    } else if (ia!=ib) {
        algebra::Miller m(da,db);
        if (m.type()!=algebra::MillerType::together) {
            curve.definition=Id(g.curves.size());
            g.curves.push_back(std::move(m));
        }
    }
    auto base=chart(o.n);
    auto line=[](auto kind) {
        return kind==algebra::Kind::cone || kind==algebra::Kind::cylinder;
    };
    if (line(da.kind) || line(db.kind)) {
        for (auto& u:base) {
            Z factor=gcd(u[0],gcd(u[1],u[2]));
            for (auto& k:u) k=k/factor;
        }
        for (int j=0;j<3;++j) {
            Z u=base[0][j],v=base[1][j];
            base[0][j]=u-v; base[1][j]=u+v;
        }
    }
    auto first=Id(g.knots.size());
    std::vector<std::pair<Id,Q>> charts;
    for (auto ending:{a,e}) {
        auto d0=b.faces[ending.face].surface.definition;
        if (g.caps.count(d0)) {
            const auto local=g.surfaces[d0].kind==algebra::Kind::cone ?
                t.low()-g.caps.at(d0).extra : Q(g.surfaces[d0].d-dot(o.p,o.n),dot(o.n,o.n));
            charts.emplace_back(d0,local);
        }
    }
    for (int j=0;j<2;++j) {
        auto& u=base[j];
        const Z w=d.d*(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        // R = sqrt(q*w)/w. Both t and R are rational functions of the same isolated root.
        auto p=radial(t,d.q*w);
        for (int sense:{1,-1}) {
            std::array<P,3> xyz;
            for (int k=0;k<3;++k)
                xyz[k]=(o.p[k]*p.d+o.n[k]*p.t)*w+sense*u[k]*p.w;
            Id ordinal=first+Id(j+(sense<0 ? 2 : 0));
            g.knots.emplace_back(p.y,std::move(xyz),p.d*w);
            for (const auto& [d0,z]:charts) {
                std::array<P,3> local;
                for (int k=0;k<3;++k)
                    local[k]=(o.p[k]*z.n+o.n[k]*z.t)*p.d*w+sense*u[k]*p.w*z.n;
                g.caps.at(d0).local.emplace(ordinal,algebra::Point(p.y,local,p.d*w*z.n));
            }
        }
    }
    std::swap(g.knots[first+1],g.knots[first+2]);
    for (Id i=0;i<4;++i) {
        Id p=first+i,q=first+(i+1)%4,r=Id(b.edges.size()),j=h+2*i;
        b.edges.push_back({p,q,j,j+1,curve});
        b.half_edges.push_back({p,h+2*((i+1)%4),j+1,forward,r});
        b.half_edges.push_back({q,h+2*((i+3)%4)+1,j,back,r});
    }
}

Id face(BRep& b,Partition& o,Id surface,int sense,Id strip=none) {
    Surface d{-1,0}; d.definition=surface;
    Id i=Id(b.faces.size());
    b.faces.push_back({d,sense,none,{}});
    o.bands.push_back({none,none,strip});
    return i;
}

// Compare the two open sections at the separating level. Along the radii where their material differs there is
// a planar closing ring. With more than two arcs on the same circle, pair per material sector.
void close(BRep& b,Partition& o,const X& t,const std::vector<Id>& lower,const std::vector<Id>& upper) {
    auto part=[&](Id s)->const Part& {return o.parts[o.strips[s].part];};
    auto cmp=[&](Id a,Id e){return sign(difference(part(a),part(e)),t);};
    bool low=false,high=false;
    Id i=0,j=0,cap=none,face_id=none;
    while (i<lower.size() || j<upper.size()) {
        Id s=j==upper.size() || (i<lower.size() && cmp(lower[i],upper[j])>0) ? lower[i] : upper[j];
        if (!sign(part(s).q,t)) break; // at the axis the circuit shrinks to a point
        std::vector<End> ring_loop;
        if (cap!=none) ring_loop.push_back({cap,true,b.faces[cap].sense<0});
        while (j<upper.size() && !cmp(s,upper[j])) {
            auto k=upper[j++];
            ring_loop.push_back({k,true,o.strips[k].sense>0});
            high=!high;
        }
        Id start=i;
        while (i<lower.size() && !cmp(s,lower[i])) {
            ++i;
            low=!low;
        }
        cap=none;
        if (low!=high) {
            if (face_id==none) {
                face_id=Id(b.freeform->surfaces.size());
                if (o.n==vertical && t.exact_rational()) {
                    b.freeform->surfaces.push_back(algebra::face({0,0,size(t.low().n)},t.low().t));
                } else {
                    auto it=std::find_if(o.caps.begin(),o.caps.end(),
                        [&](const auto& w){return !order(t,w.t);});
                    if (it==o.caps.end()) throw std::logic_error("height of end cap missing");
                    b.freeform->surfaces.push_back(algebra::face(o.n,it->level));
                    if (it->height)
                        b.freeform->caps.emplace(face_id,EndCap{o.n,it->height,{}});
                }
            }
            cap=face(b,o,face_id,low?1:-1);
            ring_loop.push_back({cap,false,low});
        }
        for (auto k=i;k>start;) {
            auto f=lower[--k];
            ring_loop.push_back({f,false,o.strips[f].sense<0});
        }
        for (Id k=0;k<ring_loop.size();++k) {
            auto a=ring_loop[k],d=ring_loop[(k+1)%ring_loop.size()];
            if (a.left==d.left) throw std::logic_error("material order of the revolution");
            if (a.left) couple(b,o,s,t,a,d);
        }
    }
}

void shells(BRep& b,const Partition& o) {
    for (Id f=0;f<b.faces.size();++f) {
        if (b.faces[f].shell!=none) continue;
        auto id=Id(b.shells.size());
        auto& shell=b.shells.emplace_back();
        std::vector<Id> stack{f};
        while (!stack.empty()) {
            auto i=stack.back();
            stack.pop_back();
            auto& v=b.faces[i];
            if (v.shell!=none) continue;
            v.shell=id;
            shell.faces.push_back(i);
            for (auto l:v.loops) {
                auto h=b.half_edges[b.loops[l].begin].opposite;
                stack.push_back(b.loops[b.half_edges[h].loop].face);
            }
        }
        // Laterals were created per open section from outside to inside.
        auto first=*std::min_element(shell.faces.begin(),shell.faces.end());
        if (o.bands[first].strip==none) throw std::logic_error("detached closing ring");
        shell.cavity=b.faces[first].sense<0;
    }
}

// One sampling per shared circle. Only here do angles, the normalized basis and the points of the strips enter
// binary64.
Mesh sample_mesh(const BRep& b,const Partition& o) {
    const auto& g=*b.freeform;
    Mesh mesh;
    auto norm=[](V v) {
        double f=std::sqrt((v[0]*v[0]+v[1]*v[1]+v[2]*v[2]).approximation());
        return Vec{v[0].approximation()/f,v[1].approximation()/f,v[2].approximation()/f};
    };
    const auto n=o.n==vertical ? g.axis : o.n;
    auto xy=chart(n);
    const auto x=norm(xy[0]),y=norm(xy[1]),z=norm({n[0],n[1],n[2]});
    const double scale=o.scale.approximation(),length=std::sqrt(dot(o.n,o.n).approximation());
    const double pi=pi_d;
    Vec base;
    for (int i=0;i<3;++i)
        base[i]=double(g.origin[i])+double(o.p[i])/scale+g.translation.value()*z[i];

    struct Row { Id begin; double r,t; bool pole; };
    std::vector<Row> rings;
    double largest=0;
    for (const auto& a:o.rings) {
        const auto& d=o.parts[o.strips[a.strip].part];
        double t=approximate(a.t)*length;
        auto w=a.t.low();
        Q r2=((Q(d.q[2])*w+d.q[1])*w+d.q[0])/d.d;
        double r=std::sqrt(r2.value());
        largest=std::max(largest,r);
        rings.push_back({none,r,t,false});
    }
    const Id m=8*Id(std::clamp(std::ceil(pi*std::sqrt(largest/(1600*scale*g.unit))/8),detail::mesh_minimum(3.,6.),32.));
    std::vector<Vec> directions(m);
    for (Id i=0;i<m;++i) {
        double angle=2*pi*i/m;
        for (int k=0;k<3;++k) directions[i][k]=x[k]*dmath::cos(angle)+y[k]*dmath::sin(angle);
    }
    auto fill=[&](Row a) {
        a.begin=Id(mesh.samples.size());
        for (Id j=0;j<(a.pole?1:m);++j) {
            Vec p=base;
            for (int k=0;k<3;++k) p[k]+=(a.t*z[k]+a.r*directions[j][k])/scale;
            mesh.samples.push_back(p);
        }
        return a;
    };
    for (auto& r:rings) r=fill(r);
    auto bridge=[&](Row a,Row e,int sense) {
        auto three=[&](Id i,Id j,Id k){
            if (sense<0) std::swap(i,k);
            mesh.triangles.push_back({i,j,k});
        };
        for (Id i=0;i<m;++i) {
            Id j=(i+1)%m;
            if (!a.pole) three(a.begin+i,a.begin+j,e.begin+(e.pole?0:j));
            if (!e.pole) three(a.begin+(a.pole?0:i),e.begin+j,e.begin+i);
        }
    };
    for (Id i=0;i<o.bands.size();++i) {
        const auto& mnt=o.bands[i];
        if (mnt.strip==none) {
            auto e=rings.at(mnt.upper);
            auto a=mnt.lower==none ? fill({none,0,e.t,true}) : rings[mnt.lower];
            bridge(a,e,-b.faces[i].sense);
            continue;
        }
        const auto& s=o.strips[mnt.strip];
        const auto& d=g.surfaces[s.part];
        auto a=mnt.lower==none ? fill({none,0,approximate(s.low)*length,true}) : rings[mnt.lower];
        auto e=mnt.upper==none ? fill({none,0,approximate(s.high)*length,true}) : rings[mnt.upper];
        if (d.kind==algebra::Kind::sphere) {
            double c=o.parts[s.part].middle.value()*length;
            double l=dmath::atan2(a.t-c,a.r),h=dmath::atan2(e.t-c,e.r);
            // A shallow cap must also have enough latitude circles in the STL.
            Id count=std::max(Id(detail::mesh_minimum(2.,8.)),Id(std::ceil((h-l)*m/(2*pi))));
            double pole=0;
            if (detail::fine_mesh && a.pole!=e.pole && !g.rotation && !g.axis_placement) {
                for (int k=0;k<3;++k) if (!n[(k+1)%3] && !n[(k+2)%3]) {
                    auto top=a.pole ? a:e, edge=a.pole ? e:a;
                    const double mm=1000.*g.unit;
                    pole=detail::pole_angle(mesh.samples[top.begin][k]/mm,mesh.samples[edge.begin][k]/mm,
                                          edge.r/scale/mm,double(d.r)/scale/mm);
                    if (pole) count=2;
                }
            }
            for (Id j=1;j<count;++j) {
                double angle=pole ? (a.pole ? l+pole:h-pole) : l+(h-l)*j/count;
                auto r=fill({none,double(d.r)*dmath::cos(angle),c+double(d.r)*dmath::sin(angle),false});
                bridge(a,r,s.sense);
                a=r;
            }
        }
        bridge(a,e,s.sense);
    }
    return mesh;
}
// Rational angle in thousandths of a degree. With t=tan(angle/2) the sines and cosines are rational functions
// of one root. The real zeros of Im((1+i t)^n) are in the order of the multiples of 2π/n in the open interval
// (-π,π).
struct Angle {
    X t;
    P x,y,d;
    algebra::Point point(Z r,Z z) const {return {t,{r*x,r*y,z*d},d};}
};

Angle rotate(Coord angle) {
    angle%=360000;
    if (angle<0) angle+=360000;
    if (angle%90000==0) {
        constexpr int cosine[]={1,0,-1,0},sine[]={0,1,0,-1};
        return {0,cosine[angle/90000],sine[angle/90000],1};
    }
    const auto divisor=std::gcd(angle,Coord(360000));
    int n=int(360000/divisor);
    if (n>96) throw Unsupported("degree too high for the radial end faces");
    if (angle>180000) angle-=360000;
    std::vector<Z> c(n+1);
    Z bin=1;
    for (int j=1;j<=n;++j) {
        bin=bin*(n-j+1)/j;
        if (j%2) c[j]=j%4==1 ? bin : -bin;
    }
    auto t=P::x();
    return {isolate(P(std::move(c))).at((n-1)/2+angle/divisor),1-t*t,2*t,1+t*t};
}

Mesh torus_mesh(const BRep& b,Coord R,Coord outer,Coord inner,Coord begin,Coord end) {
    const auto& g=*b.freeform;
    Mesh mesh;
    const double pi=pi_d;
    const Id m=4*Id(std::clamp(std::ceil(pi*std::sqrt(double(outer)/(1600.*g.unit))/4),detail::mesh_minimum(4.,12.),48.));
    const double along=detail::mesh_minimum(8.,std::max(8.,std::ceil(64.*double(end-begin)/360000.)));
    const Id n=Id(std::clamp(std::ceil(pi*std::sqrt((double(R)+double(outer))/(1600.*g.unit))*
                                      double(end-begin)/360000.),along,384.));
    auto connect=[&](Id a,Id e,bool around) {
        for (Id i=0;i<m;++i) {
            auto j=(i+1)%m;
            if (around) {
                mesh.triangles.push_back({a+i,e+j,e+i});
                mesh.triangles.push_back({a+i,a+j,e+j});
            } else {
                mesh.triangles.push_back({a+i,e+i,e+j});
                mesh.triangles.push_back({a+i,e+j,a+j});
            }
        }
    };
    const bool closed=end-begin==360000;
    for (Coord r:{outer,inner}) {
        if (!r) break;
        const auto start=Id(mesh.samples.size());
        for (Id j=0;j<=n;++j) {
            if (closed && j==n) {
                connect(start+(n-1)*m,start,r==inner);
                break;
            }
            double theta=(double(begin)+double(end-begin)*j/n)*pi/180000.;
            Id a=Id(mesh.samples.size());
            for (Id i=0;i<m;++i) {
                double phi=2*pi*i/m,rho=double(R)+double(r)*dmath::cos(phi);
                mesh.samples.push_back({double(g.origin[0])+rho*dmath::cos(theta),
                    double(g.origin[1])+rho*dmath::sin(theta),double(g.origin[2])+double(r)*dmath::sin(phi)});
            }
            if (j) connect(a-m,a,r==inner);
        }
    }
    if (closed) return mesh;
    for (Id j:{0U,n}) {
        Id a=j*m;
        if (inner) connect(a,a+(n+1)*m,j==0);
        else for (Id i=2;i<m;++i) {
            if (j) mesh.triangles.push_back({a,a+i,a+i-1});
            else mesh.triangles.push_back({a,a+i-1,a+i});
        }
    }
    return mesh;
}

// Ring torus with two radial closing faces and optionally a concentric through bore. The angle bounds stay
// exact until the sampling.
std::optional<BRep> sector(const std::vector<Operation>& ops) {
    const auto& a=ops.front();
    const auto R=a.radius;
    Coord outer=a.end_radius,inner=0;
    auto begin=a.angles[0],end=a.angles[1];
    if (R<=outer || outer<=0 || begin>=end || compare(Z(end)-begin,360000)>0) return std::nullopt;
    const bool closed=end-begin==360000;
    for (Id i=1;i<ops.size();++i) {
        const auto& q=ops[i];
        if (q.shape!=Shape::torus || q.corner!=a.corner || q.radius!=R ||
            q.angles[0]>begin || q.angles[1]<end || compare(Z(q.angles[1])-q.angles[0],360000)>0 ||
            q.end_radius<=0 || q.end_radius>=R) return std::nullopt;
        if (q.kind==OpKind::min) inner=std::max(inner,q.end_radius);
        else if (q.kind==OpKind::cut) outer=std::min(outer,q.end_radius);
        else return std::nullopt;
    }
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    g.origin=a.corner;
    if (inner>=outer) {
        g.compute=[](std::size_t){return G{};};
        return b;
    }
    b.shells.emplace_back();
    auto side=[&](algebra::Surface surface,int sense) {
        Id f=Id(b.faces.size());
        Surface d{-1,0}; d.definition=f;
        g.surfaces.push_back(std::move(surface));
        b.faces.push_back({d,sense,0,{}});
        b.shells[0].faces.push_back(f);
        return f;
    };
    auto outer_face=side(algebra::torus({},vertical,R,outer),1);
    auto inner_face=inner ? side(algebra::torus({},vertical,R,inner),-1) : none;
    if (closed && inner) {
        b.shells[0].faces.pop_back();
        b.shells.push_back({{inner_face},true});
        b.faces[inner_face].shell=1;
    }
    for (auto angle:{begin,end}) {
        if (closed) break;
        auto w=rotate(angle);
        Id cap=side(algebra::face({0,1,0},0),angle==begin ? -1 : 1);
        g.radians.emplace(cap,w.point(1,0));
        for (auto r:{outer,inner}) {
            if (!r) break;
            auto side_ix=r==outer ? outer_face : inner_face;
            Id h=Id(b.half_edges.size()),p=Id(g.knots.size()),l=Id(b.loops.size());
            Id f=cap,d=side_ix;
            if ((angle==begin)==(r==inner)) std::swap(f,d);
            b.loops.push_back({h,f});
            b.loops.push_back({h+1,d});
            b.faces[f].loops.push_back(l);
            b.faces[d].loops.push_back(l+1);
            g.knots.push_back(w.point(Z(R)+r,0));
            g.knots.push_back(w.point(R,r));
            g.knots.push_back(w.point(Z(R)-r,0));
            g.knots.push_back(w.point(R,-r));
            for (Id i=0;i<4;++i) {
                auto k=Id(b.edges.size()),j=h+2*i,u=p+i,v=p+(i+1)%4;
                b.edges.push_back({u,v,j,j+1,{-1}});
                b.half_edges.push_back({u,h+2*((i+1)%4),j+1,l,k});
                b.half_edges.push_back({v,h+2*((i+3)%4)+1,j,l+1,k});
            }
        }
    }
    g.compute=[=](std::size_t bits) {
        // The origin lies on the axis and in both radial closing planes. Their flux is zero and the lateral
        // flux per azimuth is constant.
        auto circuit=[&](Coord r) {
            return ::revolution::flux({{},vertical,R,r},{},bits,1);
        };
        auto sum=circuit(outer);
        if (inner) sum=sum-circuit(inner);
        return sum*(end-begin)/360000;
    };
    g.mesh=[=](const BRep& bound){return torus_mesh(bound,R,outer,inner,begin,end);};
    return b;
}

// Inside the original sphere a box is a height strip if the four side walls fully enclose the largest disk of
// the strip. Only subtract and intersect keep the result inside that original sphere.
std::optional<BRep> sphere_zones(const std::vector<Operation>& ops) {
    if (ops.size()<2) return std::nullopt;
    auto row=ops;
    if (row[0].shape==Shape::box && row[1].shape==Shape::sphere && row[1].kind==OpKind::cut) {
        std::swap(row[0],row[1]);
        std::swap(row[0].kind,row[1].kind);
    }
    const auto& sphere=row[0];
    if (sphere.shape!=Shape::sphere) return std::nullopt;
    for (auto k:{0,1,2}) {
        auto out=row;
        bool past=true;
        for (Id i=1;i<out.size();++i) {
            auto& b=out[i];
            if (b.shape!=Shape::box || (b.kind!=OpKind::min && b.kind!=OpKind::cut))
                return std::nullopt;
            Z l=Z(b.corner[k])-sphere.corner[k],h=l+b.sizes[k];
            Z distance=l.sign()>0 ? l : h.sign()<0 ? -h : Z(0);
            Z r2=Z(sphere.radius)*sphere.radius-distance*distance;
            if (r2.sign()>0) {
                for (int j=0;j<3;++j) if (k!=j) {
                    Z a=Z(sphere.corner[j])-b.corner[j],e=b.sizes[j]-a;
                    if (a.sign()<0 || e.sign()<0 || compare(a*a,r2)<0 || compare(e*e,r2)<0)
                        past=false;
                }
            }
            auto level=b.corner[k];
            b.shape=Shape::cyl;
            b.corner=sphere.corner;
            b.corner[k]=level;
            b.direction={};
            b.direction[k]=1;
            b.radius=b.end_radius=sphere.radius;
            b.length=b.sizes[k];
        }
        if (past) return revolution(out);
    }
    return std::nullopt;
}
} // namespace

int sphere_region(const Operation& b,Point p,Coord r) {
    if (r<=0 || (b.shape!=Shape::torus && b.shape!=Shape::rev)) return 0;
    const Z x=Z(p[0])-b.corner[0],y=Z(p[1])-b.corner[1],z=Z(p[2])-b.corner[2];
    const Z r2=Z(r)*r;
    const auto rho=Radical::root(x*x+y*y);
    if (b.shape==Shape::torus) {
        // The distance to the center line of the full ring varies over the sphere by at most r. Then limit the
        // angle with the two directed boundary planes. Above 180° we take the union of the half-spaces.
        const auto width=Z(b.angles[1])-b.angles[0];
        if (b.radius<=b.end_radius || b.end_radius<=0 || width.sign()<=0 ||
            compare(width,360000)>0) return 0;
        const auto dr=rho-b.radius;
        const auto distance2=dr*dr+z*z;
        const Z outer=Z(b.end_radius)+r,inner=Z(b.end_radius)-r;
        if (compare(distance2,outer*outer)>0) return 1;
        bool past=inner.sign()>0 && compare(distance2,inner*inner)<0;
        if (!compare(width,360000)) return past ? -1 : 0;
        auto flank=[&](Coord angle,int sense) {
            if (360000/std::gcd(angle%360000,Coord(360000))>96) return 0;
            auto w=rotate(angle);
            auto f=(w.x*y-w.y*x)*sense;
            if (sign(f-w.d*r,w.t)>0) return -1;
            if (sign(f+w.d*r,w.t)<0) return 1;
            return 0;
        };
        auto l=flank(b.angles[0],1),h=flank(b.angles[1],-1);
        auto angle_region=compare(width,180000)>0 ? std::min(l,h) : std::max(l,h);
        return angle_region>0 ? 1 : past ? angle_region : 0;
    }

    // The shortest distance to a revolved segment is reached in the same meridian plane. First judge the
    // perpendicular projection or the nearest end point, then the parity on the positive radius.
    if (b.profile.size()<3) return 0;
    auto a=b.profile.back();
    bool inner=false;
    for (auto e:b.profile) {
        if (a[0]<0 || e[0]<0) return 0;
        Z u=Z(e[0])-a[0],v=Z(e[1])-a[1],n=u*u+v*v;
        if (n.sign() && (a[0] || e[0])) {
            auto s=rho-a[0];
            Z t=z-a[1];
            auto h=s*u+t*v,det=u*Radical(t)-s*v;
            if (h.sign()<=0) {
                if (compare(s*s+t*t,r2)<=0) return 0;
            } else if (compare(h,n)>=0) {
                auto sx=s-u;
                if (compare(sx*sx+(t-v)*(t-v),r2)<=0) return 0;
            } else if (compare(det*det,r2*n)<=0) return 0;
            if ((t.sign()<0)!=(compare(t,v)<0) && det.sign()==v.sign())
                inner=!inner;
        }
        a=e;
    }
    return inner ? -1 : 1;
}

bool on_radial(const Geometry& g,Id surface,Id node) {
    const auto& a=g.radians.at(surface);
    const auto& p=g.knots.at(node);
    auto faceX=algebra::face({1,0,0},0),faceY=algebra::face({0,1,0},0);
    if (!sign(faceX,a)) return !sign(faceX,p);
    if (!sign(faceY,a)) return !sign(faceY,p);
    // On a torus the four nodes of the radial end circle lie at the two radius extremes and the two height
    // extremes. Use the same angle parameter, so no independent resultants are needed for the products of a
    // coordinate and a normal.
    auto t=P::x();
    Angle w{a.parameter(),1-t*t,2*t,1+t*t};
    for (const auto& d:g.surfaces) if (d.kind==algebra::Kind::torus)
        for (auto r:{d.r,-d.r})
            if (equal(p,w.point(Z(d.R)+r,0)) || equal(p,w.point(d.R,r))) return true;
    return false;
}

std::optional<BRep> revolution(const std::vector<Operation>& ops) {
    if (ops.empty()) return std::nullopt;
    if (ops.front().shape==Shape::torus) return sector(ops);
    if (ops.front().shape==Shape::box || (ops.size()>1 && ops[1].shape==Shape::box)) return sphere_zones(ops);
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    auto o=std::make_shared<Partition>();
    if (!profiles(ops,g,*o)) return std::nullopt;
    auto z=levels(*o,g);
    std::vector<std::vector<Id>> slices(z.size()+1);
    for (Id i=1;i<z.size();++i) slices[i]=section(*o,ops,z[i-1],z[i]);
    for (Id i=0;i<o->strips.size();++i) {
        auto& s=o->strips[i];
        face(b,*o,s.part,s.sense,i);
    }
    for (Id i=0;i<z.size();++i) close(b,*o,z[i],slices[i],slices[i+1]);
    shells(b,*o);
    g.compute=[o](std::size_t bits) {
        // Divergence of the half radial vector is 1. The planar closing rings contribute nothing. On a lateral
        // with radius²=q(t)/d the flux per azimuth is q(t)|n|/(2d) dt. So the directed upper and lower edges
        // evaluate the same cubic antiderivative.
        using namespace algebra::volume;
        const Series zero{bits+32,{{}}};
        auto sum=zero;
        for (const auto& s:o->strips) {
            const auto& d=o->parts[s.part];
            const auto& q=d.q;
            auto primitive=[&](const X& edge) {
                auto t=zero.constant(bounds(edge,zero.bits));
                return t*(6*q[0]+t*(3*q[1]+t*(2*q[2])));
            };
            sum=sum+(primitive(s.high)-primitive(s.low))*s.sense/d.d;
        }
        const auto pi=zero.constant(cylinder(1,1,zero.bits));
        const auto v=(sum*root(zero.constant(dot(o->n,o->n)))*pi).c[0];
        return G{v.l,v.h,(6*o->scale*o->scale*o->scale).shift(zero.bits)};
    };
    g.mesh=[o](const BRep& bound){return sample_mesh(bound,*o);};
    return b;
}

} // namespace wkern::freeform
