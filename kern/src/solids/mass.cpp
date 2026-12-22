#include <cstdio>
// Measurement of a B-rep: area, volume, centroid and inertia with error bound.
#include "solids/mass.h"
#include "solids/surface_integrals.h"
#include "solids/ring_mass.h"
#include "solids/crossing_cylinders.h"
#include "solids/takeover.h"
#include "solids/rotated_blocks.h"

namespace wkern {
namespace measurement {
using namespace freeform::boundary;
using Type=algebra::Kind;
using Geo=freeform::Geometry;

V point(const algebra::Point& p) {
    auto row=p.enclose(200);
    V v;
    for (int i=0;i<3;++i) {
        auto& a=row[i][0]; auto& b=row[i][1];
        v[i]=from({a.t*b.n,b.t*a.n,a.n*b.n});
    }
    return v;
}

struct Base {
    V p{};
    std::array<V,3> column{axis(0),axis(1),axis(2)};
    S scale=1;
    V rotate(const V& x) const {
        return column[0]*x[0]+column[1]*x[1]+column[2]*x[2];
    }
    V world(const V& x) const { return p+rotate(x)*scale; }
};

Base location(const freeform::Geometry::PartChart& k) {
    Base a;
    a.scale=number(algebra::Fraction(1,k.size));
    if (k.axis!=Point{0,0,1}) {
        auto z=one(vector(k.axis)),x=transverse(z);
        a.column={x,cross(z,x),z};
    }
    a.p=vector(k.origin)+a.column[2]*number(k.translation);
    return a;
}

Base placement(const Placement& d,Coord unit) {
    Base a;
    const auto m=freeform::motion(d,unit,200);
    for (int i=0;i<3;++i) {
        for (int j=0;j<3;++j) a.column[j][i]=from(m[4*i+j]);
        a.p[i]=from(m[4*i+3]);
    }
    return a;
}

struct Side {
    Field f;
    S R;
};
struct Chart {
    const BRep& b;
    const Geo& g;
    std::vector<V> points;
    std::vector<Side> sides;
    V origin{};
    S scale=1;
    bool fine;
    Chart(const BRep& bound,bool accurate):b(bound),g(*b.freeform),fine(accurate) {
        if (g.ring_section) {
            scale=std::scalbn(1.,std::ilogb(g.ring_section->R.h));
            return;
        }
        if (g.cut_bound) {
            auto& m=g.cut_bound->model;
            origin=m.origin;
            scale=m.scale;
            for (auto& d:m.d) {
                auto p=d.p;
                if (d.shape==Shape::cone) p=p-d.w*(d.r/d.k);
                sides.push_back({{d.shape,p,d.w,d.r,d.k,d.pole}});
            }
            return;
        }
        if (g.polytope) polyhedron(*g.polytope);
        else algebraic();
        if (g.torus_halves!=Point{} || g.bend!=Point{}) origin=sides.at(0).f.p;
        else if (!points.empty()) origin=points[0];
        else if (!sides.empty()) origin=sides[0].f.p;
        double size=0;
        for (auto x:points) for (auto t:x-origin) size=std::max(size,abs(t.h));
        for (auto& d:sides) size=std::max(size,d.f.r.h+d.R.h);
        if (size>0) scale=std::scalbn(1.,std::ilogb(size));
        for (auto& p:points) p=(p-origin)*(1/scale);
        for (auto& d:sides) {
            d.f.p=(d.f.p-origin)*(1/scale);
            d.f.r=d.f.r/scale;
            d.R=d.R/scale;
        }
    }

    void polyhedron(const freeform::Polytope& poly) {
        for (auto& op:poly.ops) {
            auto a=op.rotation?placement(*op.rotation,g.unit):Base{};
            for (int j=0;j<6;++j) {
                auto x=vector(op.corner);
                if (j%2) x[j/2]=x[j/2]+number(op.sizes[j/2]);
                sides.push_back({{Shape::box,a.world(x),a.column[j/2]}});
            }
        }
        for (auto& row:poly.knots) {
            const auto& a=sides[row[0]].f;
            const auto& d=sides[row[1]].f;
            const auto& e=sides[row[2]].f;
            auto n=cross(d.w,e.w);
            points.push_back(a.p+(cross(e.w,a.w)*in(d.w,d.p-a.p)+
                cross(a.w,d.w)*in(e.w,e.p-a.p))*(1/in(a.w,n)));
        }
    }

    void algebraic() {
        auto first=location({0,0,g.origin,g.axis,g.size,g.translation}),chart=first;
        std::size_t j=0;
        for (auto& k:g.knots) {
            while (j<g.charts.size() && g.charts[j].node<=points.size())
                chart=location(g.charts[j++]);
            points.push_back(chart.world(point(k)));
        }
        j=0; chart=first;
        for (auto& d:g.surfaces) {
            Id i=Id(sides.size());
            while (j<g.charts.size() && g.charts[j].surface<=i)
                chart=location(g.charts[j++]);
            auto c=vector(d.p);
            if (auto t=g.caps.find(i);t!=g.caps.end()) {
                auto& k=t->second;
                if (k.center) c=c+point(*k.center);
                if (k.extra.sign()) c=c+one(vector(k.axis))*number(k.extra);
            }
            V w{};
            if (d.axis!=Point{}) w=one(vector(d.axis));
            if (auto t=g.radians.find(i);t!=g.radians.end())
                w=cross(axis(2),point(t->second));
            Shape kind=Shape::box;
            S slope;
            switch (d.kind) {
            case Type::sphere: kind=Shape::sphere; break;
            case Type::cylinder: kind=Shape::cyl; break;
            case Type::torus: kind=Shape::torus; break;
            case Type::cone: kind=Shape::cone; slope=root(number(d.tan2)); break;
            default: break;
            }
            sides.push_back({{kind,chart.world(c),chart.rotate(w),number(d.r)*chart.scale,slope},
                              number(d.R)*chart.scale});
        }
    }
    const Face& face(Id h) const { return b.faces[b.loops[b.half_edges[h].loop].face]; }
    Id neighbor(Id h) const { return face(b.half_edges[h].opposite).surface.definition; }
    V point_at(Id h) const { return points[b.half_edges[h].begin]; }
    Id follow(Id h) const { return b.half_edges[h].next; }
    Sum cut(const Face& f,Field field) const;
    Sum side(const Face& f) const;
    Sum edge_piece(const Field& f,Id h) const;
    Sum cross_arc(const Field& field,const freeform::IntersectArc& k,bool forward) const;
    Sum torus(const Face& f,const Side& d) const;
    Sum torus_halves() const;
    Sum sum() const {
        if (g.torus_halves!=Point{}) return torus_halves();
        if (g.bend!=Point{}) return pipe_bend(g.bend,scale,fine);
        if (g.ring_section) return slanted_ring(*g.ring_section,scale,fine);
        Sum result;
        for (auto& f:b.faces) {
            Sum part=g.cut_bound ? cut(f,sides.at(f.surface.definition).f) : side(f);
            part.a=part.a*f.sense;
            if (part.a.sign()<0) throw Unsupported("negative signed face area");
            result=result+part;
        }
        return result;
    }
};

// Half meridian disk in (u,z), with u=rho-R. The integrals of 1, u² (or z²), |z| and u²|z| are A, B, C and D.
// The Jacobian is R+u. In the chosen z half-plane the azimuth runs over 2π, in the other over π with integral
// 2n of the radial unit vector.
Sum Chart::torus_halves() const {
    if (b.shells.size()!=1 || b.faces.size()!=5)
        throw Unsupported("compound chart of half tori");
    const auto& d=sides.at(0);
    auto n=vector(g.torus_halves);
    S R=d.R,r=d.f.r,p=pi(),r2=r*r;
    S A=p*r2*.5,B=A*r2*.25,C=2*r*r2/3,D=C*r2/5;
    Sum s;
    // Three quarters of the lateral, half a closing ring and two half disks.
    s.a=3*p*p*R*r+2*p*R*r+p*r2;
    // The common measurement route expects the fluxes 3V, 4M and 5Q.
    s.v=9*p*R*A;
    for (int j=0;j<2;++j) {
        s.m[j]=8*n[j]*(R*R*A+B);
        s.q[j][j]=7.5*p*R*(R*R*A+3*B);
        s.q[j][2]=s.q[2][j]=-10*n[j]*n[2]*(R*R*C+D);
    }
    s.m[2]=4*p*R*C*n[2];
    s.q[2][2]=15*p*R*B;
    return s;
}

Sum Chart::cut(const Face& f,Field field) const {
    if (f.loops.empty()) return whole_sphere(field.p,field.r,f.sense);
    Sum sum;
    const bool circles=g.cut_bound->model.d[f.surface.definition].circles;
    if (circles) sum=round_field(field.p,field.p,{},circle_area(b,*g.cut_bound,f),field.r);
    auto flux=[&](const V& x,const V& dx) { return circles?round_field(field.p,x,dx,{},field.r):field(x,dx); };
    for (auto l:f.loops) {
        Id begin=b.loops[l].begin,h=begin;
        do {
            auto r=b.half_edges[h].edge;
            auto& e=g.cut_bound->arcs[r];
            sum=sum+along(flux,e,e.l,e.h,fine)*(h==b.edges[r].forward?1:-1);
            h=follow(h);
        } while (h!=begin);
    }
    return sum;
}

// Every root argument is a concave quadratic or linear function of x. In barycentric coordinates it is (1-t)Q0
// + t Q1 + t(1-t)L². Remove a single zero at the left or right bound with t=u² and split if both bounds are
// zero.
Sum Chart::cross_arc(const Field& field,const freeform::IntersectArc& k,bool forward) const {
    auto read=[](const std::array<freeform::Radical,3>& v) {
        V p;
        for (int i=0;i<3;++i) p[i]=ree(v[i].real());
        return p;
    };
    auto u=read(k.u),p=(read(k.p)-origin)*(1/scale);
    auto R=ree(k.R.real())/scale,r=ree(k.r.real())/scale,d=ree(k.d.real())/scale;
    S l=ree(k.x0)/scale,h=ree(k.x1)/scale;
    if (!forward) std::swap(l,h);
    struct Term { V c; S a,b,e; };
    std::vector<Term> row;
    auto append=[&](V c,S a,S b,S e) {
        if (!zero(c)) row.push_back({c,a,b,e});
    };
    auto A=[&](S x){return (R-x)*(R+x);};
    auto B=[&](S x){return (r-x+d)*(r+x-d);};
    append(read(k.a),A(l),A(h),kw(h-l));
    append(read(k.b),B(l),B(h),kw(h-l));
    append(read(k.h),A(l)-B(l),A(h)-B(h),0);
    auto half=[&](bool around) {
        auto begin=around?h:l,dx=(around?l-h:h-l)*.5;
        auto part=integral([&](S t) {
            auto x=p+u*(begin+dx*t*t),v=u*(2*dx*t);
            for (auto& z:row) {
                auto a=around?z.b:z.a,b=around?z.a:z.b;
                auto q=(b-a+z.e*(1-t*t*.5))*.5;
                S w,dw;
                if (!a.sign()) {
                    auto y=root(q);
                    w=t*y; dw=y-z.e*t*t/(4*y);
                } else {
                    w=root(a+t*t*q); dw=t*(q-z.e*t*t*.25)/w;
                }
                x=x+z.c*w; v=v+z.c*dw;
            }
            return field(x,v);
        },fine);
        return part*(around?-1:1);
    };
    return half(false)+half(true);
}

// A full circuit of a trigonometric polynomial up to degree 7 is integrated exactly with eight evenly spaced
// directions.
template<class F> Sum circuit(const V& x,const V& y,const F& f) {
    auto h=root(S(.5));
    Sum s;
    for (auto v:{x,y,(x+y)*h,(x-y)*h}) s=s+f(v)+f(v*(-1));
    return s*(pi()*.25);
}

Sum Chart::torus(const Face& f,const Side& d) const {
    auto c=d.f.p,w=d.f.w;
    auto r=d.f.r,R=d.R;
    auto x=transverse(w),y=cross(w,x);
    auto mon=[&](V u,S cosine,S sine) {
        auto n=u*cosine+w*sine,p=c+u*R+n*r;
        auto a=(R+r*cosine)*r;
        return sample_flux(a*f.sense,a*in(p,n)*f.sense,p);
    };
    auto whole=[&](V u) {
        return circuit(axis(0),axis(1),[&](V t){return mon(u,t[0],t[1]);});
    };
    if (f.loops.empty()) return circuit(x,y,whole);
    auto& surface=g.surfaces[f.surface.definition];
    if (f.loops.size()==1 && surface.R<=surface.r) {
        // At the axis rho=0 and one boundary circle disappears. The remaining loop determines in which half the
        // arc lies.
        auto v=point_at(b.loops[f.loops.front()].begin)-c;
        auto z=in(v,w)/r;
        if (!z.sign()) throw Unsupported("undecided torus pole");
        V l{(length(radial(v,w))-R)/r,z,0};
        V h{-R/r,surface.R==surface.r?S{}:root((r-R)*(r+R))/r*z.sign(),0};
        if (z.sign()<0) std::swap(l,h);
        return arc(l,h,[&](V t,V dt) {
            return circuit(x,y,[&](V u){return mon(u,t[0],t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
        },fine);
    }
    if (f.loops.size()!=2) throw Unsupported("unknown torus boundary");
    Id a=b.loops[f.loops[0]].begin,e=b.loops[f.loops[1]].begin;
    if (g.meridian) {
        auto direction=[&](Id h) {
            auto v=point_at(h)-c;
            return V{(length(radial(v,w))-R)/r,in(v,w)/r,0};
        };
        // The arc follows the material boundary. mon already handles the normal sense, so take the positive
        // angle measure of the quadrant part here.
        if (f.sense<0) std::swap(a,e);
        return arc(direction(a),direction(e),[&](V t,V dt) {
            return circuit(x,y,[&](V u){return mon(u,t[0],t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
        },fine);
    }
    if (g.radians.count(neighbor(a)) && g.radians.count(neighbor(e))) {
        if (face(b.half_edges[a].opposite).sense>0) std::swap(a,e);
        auto u=one(radial(point_at(a)-c,w)),v=one(radial(point_at(e)-c,w));
        auto piece=[&](V l,V h) {
            return arc(l,h,[&](V q,V dq){return whole(q)*in(w,cross(q,dq));},fine);
        };
        auto m=cross(w,u);
        if (in(m,v).sign()<0)
            return circuit(x,y,whole)+piece(v,u)*(-1);
        if (in(u,v).h<-.5) return piece(u,m)+piece(m,v);
        return piece(u,v);
    }
    // Fillet of a full circular edge. The equator lies at the cylinder lateral and a height extreme at the
    // closing face.
    if (sides[neighbor(a)].f.kind==Shape::box) std::swap(a,e);
    if (sides[neighbor(a)].f.kind!=Shape::cyl || sides[neighbor(e)].f.kind!=Shape::box)
        throw Unsupported("unknown touch loops of torus");
    int i=(length(radial(point_at(a)-c,w))-R).sign(),j=in(point_at(e)-c,w).sign();
    if (!i || !j) throw Unsupported("undetermined meridian quadrant");
    return arc(axis(0),axis(1),[&](V t,V dt) {
        return circuit(x,y,[&](V u){return mon(u,i*t[0],j*t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
    },fine);
}

// A full circle between two parallel profile bounds. For the cone the axis between both loops can change
// surface sense.
Sum Chart::side(const Face& f) const {
    auto& d=sides.at(f.surface.definition);
    auto field=d.f;
    auto kind=field.kind;
    if (kind==Shape::torus) return torus(f,d);
    if (f.loops.empty()) {
        if (kind!=Shape::sphere) throw Unsupported("no edge loop");
        return whole_sphere(field.p,field.r,f.sense);
    }
    auto top=point_at(b.loops[f.loops[0]].begin);
    if (kind==Shape::box) field.p=top;
    if (kind==Shape::cone) field.k=field.k*in(top-field.p,field.w).sign();
    Sum s;
    if (kind==Shape::sphere) {
        V v{};
        for (auto l:f.loops) {
            Id j=b.loops[l].begin,h=j;
            do {
                v=v+(point_at(h)-field.p);
                // A spherical lune can have only two antipodal nodes. Also include the middle of the two
                // branches.
                if (auto t=freeform::cross_point(b,b.half_edges[h].edge,.5)) {
                    V x{(*t)[0],(*t)[1],(*t)[2]};
                    v=v+((x-origin)*(1/scale)-field.p);
                }
                h=follow(h);
            } while (h!=j);
        }
        field.pole=zero(v)?axis(0):one(v)*(-1);
    }
    for (Id l:f.loops) {
        Id j=b.loops[l].begin,h=j;
        auto& other=sides[neighbor(j)].f;
        bool circle=kind!=Shape::box || other.kind!=Shape::box;
        Id n=0;
        do {
            circle=circle && neighbor(h)==neighbor(j);
            ++n; h=follow(h);
        } while (h!=j);
        if (circle && n==4) {
            V x=point_at(j),y=point_at(follow(j)),z=point_at(follow(follow(j))),t=point_at(follow(follow(follow(j))));
            V c=(x+z)*.5,u=x-c,v=y-c;
            if (zero((y+t)*.5-c) && !(in(u,u)-in(v,v)).sign() && !zero(cross(u,v))) {
                auto w=one(cross(u,v));
                bool transverse=true;
                for (auto* a:{&d.f,&other})
                    if ((a->kind==Shape::cyl || a->kind==Shape::cone) && !zero(cross(a->w,w)))
                        transverse=false;
                if (transverse) {
                    if (kind==Shape::sphere) {
                        auto r=field.r;
                        auto a=2*pi()*r*(r-in(c-field.p,w));
                        s=s+round_field(field.p,field.p,{},a,r);
                    }
                    // The first and the third harmonic vanish per diametral pair, the second through the
                    // quadrant step.
                    auto v0=cross(w,u);
                    for (auto q:{u,v0,u*(-1),v0*(-1)}) {
                        auto dx=cross(w,q);
                        s=s+(kind==Shape::sphere ? round_field(field.p,c+q,dx,0,field.r)
                                               : field(c+q,dx))*(pi()*.5);
                    }
                    continue;
                }
            }
        }
        do { s=s+edge_piece(field,h); h=follow(h); } while (h!=j);
    }
    if (kind==Shape::sphere) {
        // The free pole determines the solid angle modulo 4π. A bounded spherical face with a nonempty boundary
        // has area in (0,4πr²).
        auto full=whole_sphere(field.p,field.r,f.sense);
        for (std::size_t n=0;n<=f.loops.size();++n) {
            if ((s.a*f.sense).sign()<0) s=s+full;
            else if (((s.a-full.a)*f.sense).sign()>0) s=s+full*(-1);
            else break;
        }
    }
    return s;
}

Sum Chart::edge_piece(const Field& f,Id h) const {
    auto p=point_at(h),q=point_at(follow(h));
    auto& e=b.edges[b.half_edges[h].edge];
    if (auto k=freeform::intersect_arc(b,b.half_edges[h].edge))
        return cross_arc(f,*k,e.forward==h);
    auto a=sides[neighbor(h)].f;
    if (a.kind==Shape::box) a.p=p;
    // A pair of cylinders with skew axes. The branch is split where one of the two roots becomes zero.
    if (f.kind==Shape::cyl && a.kind==Shape::cyl && !zero(cross(f.w,a.w))) {
        auto x=one(cross(f.w,a.w)),y=cross(f.w,x),z=cross(a.w,x);
        auto l=in(x,p-f.p),r=in(x,q-f.p);
        auto v=in(y,p-f.p)+in(y,q-f.p),w=in(z,p-a.p)+in(z,q-a.p);
        if (!v.sign() || !w.sign()) throw Unsupported("undetermined branch of cylinder crossing");
        auto d=in(x,a.p-f.p),k=in(z,f.w);
        auto half=[&](S u,S t) {
            auto dx=(t-u)*.5;
            auto width=[&](S s,S radius,S start,int sense) {
                auto c=(radius-start)*(radius+start),h0=-dx*(2*start+dx*s*s);
                S b,db;
                if (!c.sign()) {
                    auto m=root(h0);
                    b=s*m; db=m-dx*dx*s*s/m;
                } else {
                    b=root(c+s*s*h0); db=-2*dx*s*(start+dx*s*s)/b;
                }
                return std::pair{b*sense,db*sense};
            };
            return integral([&](S s){
                auto [m,dm]=width(s,f.r,u,v.sign());
                auto [n,dn]=width(s,a.r,u-d,w.sign());
                auto X=f.p+x*(u+dx*s*s)+y*m,dX=x*(2*dx*s)+y*dm;
                return f(X+f.w*((n-in(z,X-a.p))/k),dX+f.w*((dn-in(z,dX))/k));
            },fine);
        };
        return half(l,r)+half(r,l)*(-1);
    }
    if (f.kind==Shape::sphere || a.kind==Shape::sphere) {
        auto& sphere=f.kind==Shape::sphere ? f:a;
        V c=sphere.p;
        auto& other=f.kind==Shape::sphere ? a:f;
        if (other.kind==Shape::box) c=c+other.w*in(other.w,p-c);
        else if (other.kind==Shape::sphere && !g.surfaces.empty()) {
            // The transverse arcs on a sphere lie in a plane perpendicular to the line connecting the sphere
            // center with the bore axis.
            for (auto& d:sides) if (d.f.kind==Shape::cyl) {
                auto ex=radial(d.f.p-c,d.f.w);
                if (!zero(ex) && !in(ex,p-q).sign()) {
                    c=c+ex*(in(ex,p-c)/in(ex,ex)); break;
                }
            }
        }
        auto r=length(p-c);
        return arc((p-c)*(1/r),(q-c)*(1/r),[&](V u,V v){return f(c+u*r,v*r);},fine);
    }
    auto line=[&] {
        if (f.kind==Shape::box) return triangle(f.p,p,q,f.w);
        if (f.kind==Shape::cyl) return Sum{};
        return integral([&](S t){return f(p+(q-p)*t,q-p);},fine);
    };
    const auto& lateral=f.kind==Shape::box ? a:f;
    if (lateral.kind==Shape::box) return line();
    auto& face_part=f.kind==Shape::box ? f:a;
    if (lateral.kind==Shape::torus) throw Unsupported("partial arc on torus");
    auto w=lateral.w,c=lateral.p;
    auto u=radial(p-c,w),v=radial(q-c,w);
    if (zero(u-v) || zero(u) || zero(v)) return line();
    if (face_part.kind!=Shape::box) {
        if (in(w,p-q).sign()) throw Unsupported("unknown lateral seam");
        auto m=c+w*in(w,p-c);
        auto r=length(u);
        return arc(one(u),one(v),[&](V t,V dt) {return f(m+t*r,dt*r);},fine);
    }
    auto n=face_part.w;
    if (!in(n,w).sign()) return line();
    auto k=lateral.k;
    if (lateral.kind==Shape::cone) k=(k.h<0?-k:k)*in(p-c,w).sign();
    return arc(one(u),one(v),[&](V t,V dt) {
        auto r=lateral.r;
        auto h0=in(n,w+t*k);
        auto z=in(n,p-c-t*r)/h0;
        auto dz=-(r+z*k)*in(n,dt)/h0;
        return f(c+t*(r+k*z)+w*z,dt*(r+k*z)+(w+t*k)*dz);
    },fine);
}

bool surface_area(S x,Fraction& result) {
    auto g=range(x);
    auto l=round_off(g.low,g.denominator),h=round_off(g.high,g.denominator);
    if (!std::isfinite(l) || l!=h) return false;
    result={0,0,l,std::nextafter(round_off(g.high-g.low,g.denominator*2),INFINITY)};
    return true;
}

double with_error(S x,double& error) {
    if (!std::isfinite(x.norm())) throw Unsupported("unbounded moment");
    double y=x.sign() ? x.h:0;
    error=(x-y).norm();
    return y;
}

MassMeasurement compute(const BRep& bound,const Fraction* vol_exact) {
    if (bound.faces.empty()) return {};
    if (!bound.freeform) {
        BRep freeform;
        freeform.freeform=std::make_shared<Geo>();
        freeform::adopt_bound(freeform,bound,{},false); // the integrals follow from the surfaces and vertices
        return compute(freeform,vol_exact);
    }
    const auto& g=*bound.freeform;
    for (bool fine:{false,true}) {
        Chart chart(bound,fine);
        auto s=chart.sum();
        auto mm=1/(1000*number(g.unit)),l=chart.scale*mm;
        MassMeasurement m;
        if (!surface_area(s.a*l*l,m.total_area)) continue;
        if (!vol_exact) return m;
        m.volume=*vol_exact;
        if (s.v.sign()!=1) throw Unsupported("undetermined mass from the edge loops");
        // The separate volume route decides the rounding of the volume. The flux of the measurement serves as
        // an independent closure check.
        S v=s.v/3;
        auto y=vol_exact->value();
        if ((v*l*l*l-y).norm()>std::abs(y)*1e-10+vol_exact->error)
            throw Unsupported("edge moment and volume differ");
        auto z=s.m*(1/(4*v));
        auto o=chart.origin;
        if (g.axis_placement) for (int j=0;j<3;++j)
            o[j]=o[j]+number(algebra::Fraction(g.axis_placement->origin[j],g.axis_placement->denominator));
        auto base=g.rotation?placement(*g.rotation,g.unit):Base{};
        auto center=base.world(o+z*chart.scale)*mm;
        std::array<V,3> q{};
        auto l5=l*l*l*l*l;
        for (int j=0;j<3;++j) {
            m.centroid[j]=with_error(center[j],m.error_centroid[j]);
            auto row=base.rotate(s.q[j]*(S(1)/5)-z*(z[j]*v));
            for (int k=0;k<3;++k) q[k]=q[k]+row*(base.column[j][k]*l5);
        }
        for (int i=0;i<3;++i) for (int j=i;j<3;++j) {
            int k=(i+1)%3,t=(i+2)%3;
            auto x=i==j?q[k][k]+q[t][t]:-q[i][j];
            m.inertia[i][j]=m.inertia[j][i]=with_error(x,m.error_inertia[i][j]);
            m.error_inertia[j][i]=m.error_inertia[i][j];
        }
        return m;
    }
    throw Unsupported("area interval does not decide the rounding");
}
} // namespace measurement

MassMeasurement measure(const BRep& b) try {
    // Work: 20 000 quadratures plus 4 000 per edge (the bank needs at most 663 per edge, the golf ball 22 558
    // in total). A measurement that splits further (a very small spherical cap at an edge: hundreds of
    // thousands of subintervals, tens of seconds) thus refuses within a second.
    freeform::boundary::work=0;
    freeform::boundary::work_bound=20000+4000*b.edges.size();
    struct Back { ~Back() { freeform::boundary::work_bound=0; } } back;
    auto vol_exact=volume(b);
    auto m=measurement::compute(b,&vol_exact);
    if (environment_set("WKERN_QUADRATURE_COUNT")) std::fprintf(stderr,"quadratures %zu\n",freeform::boundary::work);
    return m;
} catch (const freeform::boundary::Split&) { throw Unsupported("undecided moment interval"); }
  catch (const Unsupported&) {
    if (environment_set("WKERN_QUADRATURE_COUNT")) std::fprintf(stderr,"quadratures %zu (refused)\n",freeform::boundary::work);
    throw;
}

Fraction total_area(const BRep& b) try {
    return measurement::compute(b,nullptr).total_area;
} catch (const freeform::boundary::Split&) { throw Unsupported("undecided area interval"); }
} // namespace wkern
