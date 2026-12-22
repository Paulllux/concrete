// Coaxial tori, cylinders and profiles of revolution, cut exactly in the half-plane (ρ, z).
#include "solids/meridian.h"
#include "solids/radical.h"
#include "solids/surface_integrals.h"
#include <algorithm>
#include <set>
#include <tuple>
#include "core/libm.h"

namespace wkern::freeform {
// Close the parameter rectangle via the same meridian back and forth. The pole is a real boundary vertex. There
// is no edge with radius zero.
void pole_seam(BRep& b,Id face,algebra::Point pole) {
    Id l=b.faces.at(face).loops.at(0),j=b.loops.at(l).begin;
    Id slot=j;
    while (b.half_edges[slot].next!=j) slot=b.half_edges[slot].next;
    Id a=b.half_edges[j].begin,p=Id(b.freeform->knots.size());
    b.freeform->knots.push_back(std::move(pole));
    Id h=Id(b.half_edges.size()),r=Id(b.edges.size());
    b.half_edges[slot].next=h;
    b.half_edges.push_back({a,h+1,h+1,l,r});
    b.half_edges.push_back({p,j,h,l,r});
    // Direct the meridian from the pole to the parallel.
    b.edges.push_back({p,a,h+1,h,{-1}});
}
namespace {
using R=Radical;
using Q=algebra::Fraction;
using Z=BigInt;
using boundary::S;
constexpr Point z_axis{0,0,1};
struct Point2 {
    R x,y;
    bool operator<(const Point2& b) const {
        int c=compare(x,b.x);
        return c?c<0:compare(y,b.y)<0;
    }
};
R kw(R a) { return a*a; }
struct Shape2 {
    OpKind op;
    Coord l,r,a,b; // rectangle [l,r] x [a,b], or circle (l,a) with radius r
    bool round;
};
struct Part {
    Point2 a,b;
    Coord x,y,r; // meridian circle, r=0 for a straight piece
    int sense;
    bool vertical() const { return !r && !compare(a.x,b.x); }
};

struct Profile {
    Point origin{};
    Coord square=0;
    std::vector<Shape2> shapes;
    std::vector<Part> parts;
    bool read(const std::vector<Operation>& ops) {
        auto it=std::find_if(ops.begin(),ops.end(),[](auto& b){return b.shape==Shape::torus;});
        if (it==ops.end()) return false;
        origin={it->corner[0],it->corner[1],0};
        Coord range=0;
        for (auto& b:ops) {
            if (b.kind!=OpKind::base && b.kind!=OpKind::plus && b.kind!=OpKind::min &&
                b.kind!=OpKind::cut && b.kind!=OpKind::section) return false;
            if (b.fine || b.axis_placement || b.radius<0) return false;
            // Two additions of input sizes and their difference fit in a signed 64-bit number under this
            // condition.
            auto past=[](Coord x){return x>=-(Coord(1)<<59) && x<=(Coord(1)<<59);};
            for (auto x:b.corner) if (!past(x)) return false;
            if (!past(b.radius) || !past(b.end_radius) || !past(b.length)) return false;
            if (b.shape!=Shape::box && (b.corner[0]!=origin[0] || b.corner[1]!=origin[1])) return false;
            Coord h=b.corner[2];
            if (b.shape==Shape::torus) {
                if (b.end_radius<=0 || b.radius<=0 || (b.end_radius>=b.radius && ops.size()>1) ||
                    compare(Z(b.angles[1])-b.angles[0],360000)) return false;
                shapes.push_back({b.kind,b.radius,b.end_radius,h,0,true});
                range=std::max(range,b.radius+b.end_radius);
                continue;
            }
            Coord l=0,r=b.radius,a=h,e=h;
            if (b.shape==Shape::cyl) {
                if (b.direction[0] || b.direction[1] || !b.direction[2] || b.length<=0) return false;
                if (b.direction[2]<0) a-=b.length; else e+=b.length;
            } else if (b.shape==Shape::rev) {
                auto& p=b.profile;
                if (p.size()!=4 && !(p.size()==5 && p.front()==p.back())) return false;
                for (int j=0;j<4;++j) {
                    int k=(j%2)^(p[0][0]==p[1][0]?0:1);
                    if (p[j][k]!=p[(j+1)%4][k] || p[j][1-k]==p[(j+1)%4][1-k]) return false;
                    for (auto x:p[j]) if (!past(x)) return false;
                }
                l=std::min(p[0][0],p[2][0]); r=std::max(p[0][0],p[2][0]);
                a+=std::min(p[0][1],p[2][1]); e+=std::max(p[0][1],p[2][1]);
            } else if (b.shape==Shape::box) {
                // A fully enclosing square plate is extended in the outermost strip to the actual perimeter.
                if (ops.size()!=2 || ops.back().kind!=OpKind::plus) return false;
                for (auto m:b.sizes) if (!past(m) || m<=0) return false;
                square=r=b.sizes[0]/2;
                for (int j=0;j<2;++j) if (b.sizes[j]!=2*r || b.corner[j]+r!=origin[j]) return false;
                e+=b.sizes[2];
            } else return false;
            if (l<0 || l>=r || a>=e) return false;
            shapes.push_back({b.kind,l,r,a,e,false});
            range=std::max(range,r);
        }
        if (square) {
            const auto& plate=shapes[it==ops.begin()?1:0];
            if (square<range || it->corner[2]<=plate.a || it->corner[2]>=plate.b) return false;
        }
        return true;
    }

    // Open cells on the left and right side of the part. For coincident straight supports all contributions are
    // toggled at the same time.
    bool material(Point2 p,R nx,R ny) const {
        auto neg=[](R x,R d){return x.sign()?x.sign()<0:d.sign()<0;};
        auto inner=[&](const Shape2& v) {
            if (!v.round) return neg(v.l-p.x,-nx) && neg(p.x-v.r,nx) && neg(v.a-p.y,-ny) && neg(p.y-v.b,ny);
            auto x=p.x-v.l,y=p.y-v.a;
            return neg(kw(x)+kw(y)-kw(v.r),x*nx+y*ny);
        };
        bool m=false;
        for (std::size_t j=0;j<shapes.size();) {
            auto op=shapes[j].op;
            bool b=inner(shapes[j++]);
            while (j<shapes.size() && shapes[j].op==OpKind::section) {
                b=b && inner(shapes[j]); ++j;
            }
            m=op==OpKind::min?m&&!b:op==OpKind::cut?m&&b:m||b;
        }
        return m;
    }

    void cut() {
        std::set<Coord> vertical,horizontal;
        vertical.insert(0);
        std::set<std::tuple<Coord,Coord,Coord>> circles;
        for (auto& v:shapes) {
            if (v.round) circles.emplace(v.l,v.a,v.r);
            else {
                vertical.insert(v.l); vertical.insert(v.r);
                horizontal.insert(v.a); horizontal.insert(v.b);
            }
        }
        using List=std::vector<R>;
        std::map<Coord,List> xsection,ysection;
        auto point=[&](Coord x,Coord y){ xsection[x].push_back(y); ysection[y].push_back(x); };
        for (Coord x:vertical) for (Coord y:horizontal) point(x,y);
        auto sort=[](List& v) {
            std::stable_sort(v.begin(),v.end(),[](auto& a,auto& b){return compare(a,b)<0;});
            v.erase(std::unique(v.begin(),v.end(),[](auto& a,auto& b){return !compare(a,b);}),v.end());
        };
        for (auto [x,y,r]:circles) {
            std::vector<Point2> knots;
            for (Coord l:vertical) {
                auto w=kw(r)-kw(R(l)-x);
                if (w.sign()<0) continue;
                auto d=R::root(w.fraction());
                for (auto h:{y+d,y-d}) { xsection[l].push_back(h); knots.push_back({l,h}); }
            }
            for (Coord h:horizontal) {
                auto w=kw(r)-kw(R(h)-y);
                if (w.sign()<0) continue;
                auto d=R::root(w.fraction());
                for (auto l:{x+d,x-d}) { ysection[h].push_back(l); knots.push_back({l,h}); }
            }
            for (auto [u,v,s]:circles) {
                R a=u-x,b=v-y,d=kw(a)+kw(b);
                if (!d.sign()) continue;
                auto l=(kw(r)-kw(s)+d)/(2*d),q=kw(r)/d-kw(l);
                if (q.sign()<0) continue;
                auto h=R::root(q.fraction());
                for (auto w:{h,-h}) knots.push_back({x+l*a-w*b,y+l*b+w*a});
            }
            // Four rational quadrant charts with t = tan(phi/2).
            for (auto [i,j]:{std::pair{1,0},{0,1},{-1,0},{0,-1}}) {
                List t{0,1};
                for (auto& p:knots) {
                    auto a=(p.x-x)*i+(p.y-y)*j,b=(p.y-y)*i-(p.x-x)*j;
                    if (a.sign()>0 && b.sign()>0) t.push_back(b/(r+a));
                }
                sort(t);
                auto at=[&](R u) {
                    auto a=r*(1-kw(u))/(1+kw(u)),b=2*r*u/(1+kw(u));
                    return Point2{x+i*a-j*b,y+j*a+i*b};
                };
                for (std::size_t k=1;k<t.size();++k) {
                    // A rational in the open interval avoids dividing by a sum of independent roots.
                    Q l=0,h=1,m;
                    for (;;) {
                        m=(l+h)/2;
                        if (compare(m,t[k-1])<=0) l=m;
                        else if (compare(m,t[k])>=0) h=m;
                        else break;
                    }
                    auto p=at(m);
                    // Only the part of the meridian disk with rho>0 generates the outer boundary of a spindle
                    // torus.
                    if (p.x.sign()<=0) continue;
                    bool left=material(p,x-p.x,y-p.y),right=material(p,p.x-x,p.y-y);
                    if (left==right) continue;
                    auto a=at(t[k-1]),b=at(t[k]);
                    if (!left) std::swap(a,b);
                    parts.push_back({a,b,x,y,r,left?1:-1});
                }
            }
        }
        auto lines=[&](bool upright,Coord c,List& row) {
            sort(row);
            auto at=[&](R v){return upright?Point2{c,v}:Point2{v,c};};
            for (std::size_t i=1;i<row.size();++i) {
                auto p=at((row[i-1]+row[i])/2);
                bool min=material(p,upright?-1:0,upright?0:-1),plus=material(p,upright?1:0,upright?0:1);
                if (min==plus) continue;
                auto j=i;
                while (j+1<row.size()) {
                    auto q=at((row[j]+row[j+1])/2);
                    if (min!=material(q,upright?-1:0,upright?0:-1) ||
                        plus!=material(q,upright?1:0,upright?0:1)) break;
                    ++j;
                }
                auto a=at(row[i-1]),b=at(row[j]);
                if (min!=upright) std::swap(a,b);
                parts.push_back({a,b,upright?c:0,upright?0:c,0,min?1:-1});
                i=j;
            }
        };
        for (auto& [x,v]:xsection) if (x) lines(true,x,v);
        for (auto& [y,v]:ysection) lines(false,y,v);
    }
};


bool angle(const Profile& p,const Point2& a) {
    return p.square && !compare(a.x,p.square);
}

// Every open strip runs from a to b with the material on the left. So the start circle runs counterclockwise
// and the end circle clockwise.
struct Bound {
    BRep b;
    const Profile& p;
    std::map<Point2,Id> ring;
    std::map<std::pair<Id,Id>,Id> open;
    explicit Bound(const Profile& source):p(source) { b.freeform=std::make_shared<Geometry>(); }
    Id face(algebra::Surface d,int sense) {
        Id i=Id(b.faces.size());
        b.freeform->surfaces.push_back(std::move(d));
        Surface k{-1,0}; k.definition=i;
        b.faces.push_back({k,sense,none,{}});
        return i;
    }
    Id ring_loop(const Point2& q) {
        auto& knots=b.freeform->knots;
        auto [it,created]=ring.emplace(q,Id(knots.size()));
        if (created) {
            R y=angle(p,q)?q.x:R{};
            for (auto v:{Point2{q.x,y},Point2{-y,q.x},Point2{-q.x,-y},Point2{y,-q.x}})
                knots.push_back(radical_point({v.x,v.y,q.y},{},R{}));
        }
        return it->second;
    }
    void loop(Id f,std::array<Id,4> row) {
        Id j=Id(b.half_edges.size()),l=Id(b.loops.size());
        b.loops.push_back({j,f});
        b.faces[f].loops.push_back(l);
        for (Id i=0;i<4;++i) {
            auto a=row[i],c=row[(i+1)%4];
            Id h=j+i,r=Id(b.edges.size());
            auto t=open.find({c,a});
            Id opposite=none;
            if (t==open.end()) {
                if (!open.emplace(std::make_pair(a,c),h).second) throw Unsupported("multiple meridian edge");
                b.edges.push_back({a,c,h,none,{-1}});
            } else {
                opposite=t->second; open.erase(t);
                b.half_edges[opposite].opposite=h;
                r=b.half_edges[opposite].edge;
                b.edges[r].back=h;
            }
            b.half_edges.push_back({a,j+(i+1)%4,opposite,l,r});
        }
    }
    void strip(const Part& d) {
        if (d.vertical() && angle(p,d.a)) {
            Id l=ring_loop(d.a),h=ring_loop(d.b);
            for (Id i=0;i<4;++i) {
                Point n{}; n[1-i%2]=i==0 || i==3 ? 1:-1;
                Id f=face(algebra::face(n,p.square),1),j=(i+1)%4;
                loop(f,{l+i,l+j,h+j,h+i});
            }
            return;
        }
        auto surface=d.r?algebra::torus({0,0,d.y},z_axis,d.x,d.r):
                    d.vertical()?algebra::cylinder({},z_axis,d.x):algebra::face(z_axis,d.y);
        auto f=face(std::move(surface),d.sense);
        if (d.a.x.sign()) { Id l=ring_loop(d.a); loop(f,{l,l+1,l+2,l+3}); }
        if (d.b.x.sign()) { Id h=ring_loop(d.b); loop(f,{h,h+3,h+2,h+1}); }
        if (d.r && (!d.a.x.sign() || !d.b.x.sign())) {
            auto& pole=d.a.x.sign()?d.b:d.a;
            pole_seam(b,f,radical_point({0,0,pole.y},{},R{}));
        }
        auto& v=b.faces[f].loops;
        if (!d.r && !d.vertical() && v.size()==2 && compare(d.a.x,d.b.x)<0) std::swap(v[0],v[1]);
    }
    void shells() {
        if (!open.empty()) throw Unsupported("open meridian profile");
        for (Id f=0;f<b.faces.size();++f) if (b.faces[f].shell==none) {
            Id s=Id(b.shells.size());
            auto& row=b.shells.emplace_back().faces;
            b.faces[f].shell=s;
            row.push_back(f);
            for (std::size_t j=0;j<row.size();++j) for (Id l:b.faces[row[j]].loops) {
                Id begin=b.loops[l].begin,h=begin;
                do {
                    auto& t=b.half_edges[h];
                    Id neighbor=b.loops[b.half_edges[t.opposite].loop].face;
                    if (b.faces[neighbor].shell==none) { b.faces[neighbor].shell=s; row.push_back(neighbor); }
                    h=t.next;
                } while (h!=begin);
            }
        }
    }
};

S disk(const R& r) {
    return r.rational()?boundary::number(r.fraction()):boundary::ree(r.real());
}

// Integrate the radial field with divergence 1 over every strip. For a full turn dV = pi rho² dz. The plate has
// a square outer perimeter with section 4 a². The horizontal parts contribute zero.
boundary::G volume(const Profile& p,std::size_t bits) try {
    using namespace boundary;
    if (bits>192) throw Unsupported("rounding of the meridian volume");
    S sum;
    for (auto& d:p.parts) {
        if (d.vertical()) {
            sum=sum+(angle(p,d.a)?S(4):pi())*number(d.x)*number(d.x)*disk(d.b.y-d.a.y);
        } else if (d.r) {
            auto direction=[&](Point2 u) {
                return V{disk(u.x-d.x)/number(d.r),disk(u.y-d.y)/number(d.r),0};
            };
            auto a=direction(d.a),b=direction(d.b);
            const S scale=std::scalbn(1.,std::ilogb(double(d.x)));
            auto R0=number(d.x)/scale,r=number(d.r)/scale;
            // On one quadrant 1+cos(delta) is at least 1.
            auto c=in(a,b);
            V v=(b-a*c)*(1/(1+c));
            auto q=in(v,v);
            auto integral=boundary::integral([&](S u) {
                auto y=q*u*u,h=1/(1+y);
                auto rho=R0+r*((1-y)*a[0]+2*u*v[0])*h;
                auto dz=r*((1-y)*v[1]-2*q*u*a[1])*2*h*h;
                return rho*rho*dz;
            },bits>96);
            sum=sum+pi()*integral*scale*scale*scale;
        }
    }
    return range(sum);
} catch (const boundary::Split&) {throw Unsupported("undecided meridian interval");}

Mesh mesh(const Profile& p) {
    Mesh n;
    constexpr Id count=128;
    const double pi=pi_d;
    std::map<Point2,Id> rings;
    auto append=[&](double x,double y,bool square) {
        Id a=Id(n.samples.size());
        for (Id j=0;j<(x? count:1);++j) {
            double t=pi*(.25+2.*j/count),u=dmath::cos(t),v=dmath::sin(t);
            double rho=square?x/std::max(std::abs(u),std::abs(v)):x;
            n.samples.push_back({double(p.origin[0])+rho*u,double(p.origin[1])+rho*v,y});
        }
        return a;
    };
    auto ring=[&](const Point2& q) {
        // The two fans at the axis of a horn torus each have their own topological pole, with the same exact
        // position.
        if (!q.x.sign()) return append(0,q.y.value(),false);
        auto [it,created]=rings.emplace(q,0);
        if (created) it->second=append(q.x.value(),q.y.value(),angle(p,q));
        return it->second;
    };
    auto connect=[&](Id a,Id b,bool low,bool high) {
        for (Id i=0;i<count;++i) {
            Id j=(i+1)%count;
            if (!low) n.triangles.push_back({a+i,a+j,b+(high?0:j)});
            if (!high) n.triangles.push_back({a+(low?0:i),b+j,b+i});
        }
    };
    for (auto& d:p.parts) {
        Id a=ring(d.a),b=ring(d.b);
        if (d.r) {
            auto phase=[&](Point2 q){return dmath::atan2((q.y-d.y).value(),(q.x-d.x).value());};
            double l=phase(d.a),h=phase(d.b);
            if ((h-l)*d.sense<0) h+=d.sense*2*pi;
            int m=std::max(2,int(std::ceil(std::abs(h-l)*32/pi)));
            for (int j=1;j<m;++j) {
                double t=l+(h-l)*j/m;
                Id v=append(double(d.x)+double(d.r)*dmath::cos(t),double(d.y)+double(d.r)*dmath::sin(t),false);
                connect(a,v,j==1 && !d.a.x.sign(),false);
                a=v;
            }
        }
        connect(a,b,!d.r && !d.a.x.sign(),!d.b.x.sign());
    }
    return n;
}
}

std::optional<BRep> meridian(const std::vector<Operation>& ops) {
    auto p=std::make_shared<Profile>();
    if (!p->read(ops)) return {};
    p->cut();
    Bound bound(*p);
    std::vector<Id> faces;
    for (auto& d:p->parts) {
        faces.push_back(Id(bound.b.faces.size()));
        bound.strip(d);
    }
    bound.shells();
    if (bound.b.shells.size()>1) {
        std::vector<Profile> shells(bound.b.shells.size());
        for (auto& q:shells) q.square=p->square;
        for (Id i=0;i<faces.size();++i)
            shells[bound.b.faces[faces[i]].shell].parts.push_back(p->parts[i]);
        for (Id i=0;i<shells.size();++i) {
            auto v=volume(shells[i],96);
            if (v.low.sign()<=0 && v.high.sign()>=0)
                throw Unsupported("undecided meridian shell");
            bound.b.shells[i].cavity=v.high.sign()<0;
        }
    }
    auto& g=*bound.b.freeform;
    g.meridian=true;
    g.unit=ops[0].unit;
    g.origin=p->origin;
    g.rotation=ops[0].rotation;
    g.compute=[p](std::size_t bits){return volume(*p,bits);};
    g.mesh=[p](const BRep&){return mesh(*p);};
    return std::move(bound.b);
}
}
