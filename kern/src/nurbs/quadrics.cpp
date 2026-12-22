// Quadrics as NURBS patches: ruled surfaces, revolutions of conics, tori and their cuts.
#include "nurbs/nurbs.h"
#include "solids/revolved.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using revolved::Conic;
using parameters::W;

double number(const W& w) {
    require(w.kind=='#',"number expected for quadric");
    const double x=std::stod(w.s);
    require(std::isfinite(x),"non-finite parameter for quadric");
    return x;
}
P vector3(const W& w) {
    require(w.a.size()==3,"quadric expects three coordinates");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}

// Both edges counterclockwise seen from +z, also for an inner wall.
struct Edges { Loop lower,upper; };
void close(Solid& l,const Edges& r) {
    if (!r.lower.empty()) l.face(times(r.lower));
    if (!r.upper.empty()) l.face(r.upper);
}
// Ruled surface between ellipses, possibly rotated relative to each other. Equal weights in the two rows give
// straight rulings at fixed u.
Edges ruled_lateral(Solid& l,P c,double a,double b,double h,double angle,bool hole=false) {
    require(a>0 && b>0 && h>0,"ellipse prism with non-positive size");
    require(std::abs(dmath::cos(angle/2))>1e-10,"ruled surface pinches closed on its axis");
    const double cs=dmath::cos(angle),sn=dmath::sin(angle);
    const P axis[]={{a,0,0},{0,b,0},{-a,0,0},{0,-b,0},{a,0,0}};
    Loop arcs;
    for (int i=0;i<4;++i) {
        const P p=axis[i],q=axis[i+1];
        arcs.push_back(bezier({c+p,c+(p+q),c+q},{1,std::sqrt(.5),1}));
    }
    auto lower=chain(arcs),upper=lower;
    for (auto& t:upper.p) {
        P d=t-c;
        t=c+P{cs*d.x-sn*d.y,sn*d.x+cs*d.y,h};
    }
    l.append(ruled(lower,upper),hole);
    return {{lower},{upper}};
}

// Revolution of an oriented meridian from bottom to top. Two different radial scales give elliptical parallels.
Edges roll(Solid& l,const Curve& k,P c={},double sx=1,double sy=1) {
    Edges r;
    Patch patch=rotate(k,0,2*pi);
    for (auto& row:patch.p) for (auto& p:row) p=c+P{sx*p.x,sy*p.y,p.z};
    l.append(patch);
    if (k.p.front().x>0) r.lower.push_back(edge(patch,0));
    if (k.p.back().x>0) r.upper.push_back(times(edge(patch,2)));
    return r;
}

double square(Conic s,double z) { return (s.a*z+s.b)*z+s.c; }
double radius(Conic s,double z) {
    const double f=square(s,z);
    const double tol=8e-15*(std::abs(s.a*z*z)+std::abs(s.b*z)+std::abs(s.c));
    require(f>=-tol,"meridian outside the real part of the quadric");
    return f<=tol?0:std::sqrt(f);
}

// A conic in the (r,z) plane as a rational quadratic Bézier. With center (0,m) the polar form is r₁r₂ -
// a(z₁-m)(z₂-m). Normalized by f(m) it gives the cos or cosh of the angle between the end points. The
// half-angle weight determines the intersection of their tangents.
Curve meridian(Conic s) {
    if (s.a<0) {
        const double m=-s.b/(2*s.a);
        if (m>s.u && m<s.v)
            return chain({meridian({s.u,m,s.a,s.b,s.c}),meridian({m,s.v,s.a,s.b,s.c})});
    }
    const P p{radius(s,s.u),0,s.u},q{radius(s,s.v),0,s.v};
    require(p.x+q.x>0,"split conic with two poles first");
    if (s.a==0) {
        if (s.b==0) return line(p,q);
        return bezier({p,{(p.x+q.x)/2,0,s.u+(s.v-s.u)*p.x/(p.x+q.x)},q});
    }
    const double m=-s.b/(2*s.a),f=square(s,m);
    if (f==0) return line(p,q);
    const double t=1+(p.x*q.x-s.a*(s.u-m)*(s.v-m))/f;
    require(t>0,"conic runs past the asymptote");
    return bezier({p,{(p.x+q.x)/t,0,m+((s.u-m)+(s.v-m))/t},q},{1,std::sqrt(t/2),1});
}

// Booleans between coaxial quadrics come from the meridian of the revolved module. A jump in the radius leaves
// a planar ring.
void revolution(Solid& l,const std::vector<Conic>& pieces) {
    Loop previous;
    double r=0,z=0;
    bool first=true;
    auto append=[&](Conic s) {
        auto k=roll(l,meridian(s));
        const double lower=radius(s,s.u);
        require(first || (z==s.u && r>0 && lower>0),"separate quadrics do not form a single shell");
        if (first && lower>0) l.face(times(k.lower));
        else if (r>lower+1e-10) l.face(previous,{times(k.lower)});
        else if (r<lower-1e-10) l.face(times(k.lower),{previous});
        previous=k.upper;
        r=radius(s,s.v);
        z=s.v;
        first=false;
    };
    for (auto s:pieces) append(s);
    if (!previous.empty()) l.face(previous);
}

void ellipsoid(Solid& l,P c,P axis,double lower) {
    require(axis.x>0 && axis.y>0 && axis.z>0,"non-positive semi-axis");
    const double v=std::max(-1.,(lower-c.z)/axis.z);
    require(v<1,"half-space leaves no ellipsoid");
    auto k=meridian({v,1,-1,0,1});
    for (P& p:k.p) p.z*=axis.z;
    const auto r=roll(l,k,c,axis.x,axis.y);
    if (!r.lower.empty()) l.face(times(r.lower));
}

struct Block {
    P p,q;
    void walls(Solid& l,const std::vector<Loop>& lower,const std::vector<Loop>& upper) const {
        const P h{0,0,q.z-p.z};
        const P angle[]={p,{q.x,p.y,p.z},{q.x,q.y,p.z},{p.x,q.y,p.z},p};
        Loop a,b;
        for (int i=0;i<4;++i) {
            const P u=angle[i],v=angle[i+1];
            a.push_back(line(u,v));
            b.push_back(line(u+h,v+h));
            l.face({a.back(),line(v,v+h),times(b.back()),line(u+h,u)});
        }
        l.face(times(a),lower);
        l.face(b,upper);
    }
    void pierce(Solid& l,P m,double x,double y,double h) const {
        require(m.z<=p.z && m.z+h>=q.z,"blind elliptical bore");
        require(m.x-x>p.x && m.y-y>p.y && m.x+x<q.x && m.y+y<q.y,"ellipse touches the side wall");
        auto r=ruled_lateral(l,{m.x,m.y,p.z},x,y,q.z-p.z,0,true);
        walls(l,{r.lower},{times(r.upper)});
    }
    // If all sections in the common height interval fall inside the rectangle, the intersection loop lies on
    // the top face.
    void unite(Solid& l,Conic s) const {
        require(s.u>=p.z && s.u<q.z && s.v>q.z,"quadric must stick out of the top of the block");
        const double clearance=std::min({-p.x,-p.y,q.x,q.y});
        double maximum=std::max(square(s,s.u),square(s,q.z));
        if (s.a<0) maximum=std::max(maximum,square(s,std::clamp(-s.b/(2*s.a),s.u,q.z)));
        require(clearance>0 && maximum<clearance*clearance,"quadric touches the side wall of the block");
        s.u=q.z;
        require(radius(s,s.u)>0,"quadric touches the block only at a point");
        auto r=roll(l,meridian(s));
        walls(l,{},{times(r.lower)});
        if (!r.upper.empty()) l.face(r.upper);
    }
};

// Torus as revolution of a circle in the meridian plane, from the innermost point so that a possible pole lies
// on a patch edge.
void ring(Solid& l,P c,double R,double r) {
    require(R>=r && r>0,"circle of revolution intersects the axis");
    const P axis[]={{-r,0,0},{0,0,-r},{r,0,0},{0,0,r},{-r,0,0}};
    const P m{R,0,0};
    Loop arcs;
    for (int i=0;i<4;++i)
        arcs.push_back(bezier({m+axis[i],m+(axis[i]+axis[i+1]),m+axis[i+1]},{1,std::sqrt(.5),1}));
    if (R==r) {
        // The two poles fall on the same point in space. Split the chart at the outer perimeter so that a
        // projection of a trim edge always meets one pole per surface.
        roll(l,chain({arcs[0],arcs[1]}),c);
        roll(l,chain({arcs[2],arcs[3]}),c);
    } else roll(l,chain(arcs),c);
}

// Cut a ring torus with a bitangent plane through the center. In the local basis the condition is d z <= r x,
// d² = R²-r². Set θ=α+β and t=α-β. The tube circle gets the rational parameter ρ=d²/(R-r sin t), z=-r d cos
// t/(R-r sin t). The cut then becomes cos t + cos θ = 2 cos α cos β >= 0. So the whole kept part has a
// rectangular chart |α|,|β| <= π/2. After the addition formulas the homogeneous coordinates are bilinear in the
// two circle triplets.
void bitangent(Solid& l,P c,double R,double r,P normal,double level) {
    const double q=dmath::hypot(normal.x,normal.y),g=norm(normal);
    require(R>r && r>0 && q>0 && std::abs(dot(c,normal)-level)<1e-10*g &&
        std::abs(q*R-r*g)<1e-12*R*g,"torus cut requires a bitangent plane");
    const P x={-normal.x/q,-normal.y/q,0},z={0,0,normal.z>0?1.:-1.},y=cross(z,x);
    const double d=std::sqrt((R-r)*(R+r));
    int n=2; // extra knots keep the weights positive also for a small opening
    while (dmath::cos(pi/n)<r/R) {
        require(n<32,"torus opening too small for the bitangent chart");
        n*=2;
    }
    auto pole=[&](int i) {
        double angle=pi*(double(i)/(2*n)-.5);
        return P{dmath::cos(angle),dmath::sin(angle),i%2?dmath::cos(pi/(2*n)):1.};
    };
    auto knots=[](int m) {
        Row k{0,0,0};
        for (int i=1;i<=m;++i) k.insert(k.end(),2,double(i)/m);
        k.push_back(1);
        return k;
    };
    // The opposite corners coincide in pairs in the two touch points. Split along both middle lines, so that
    // every separate patch has only one touch point on the edge.
    Loop edges[4];
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        Patch s{2,2,knots(n/2),knots(n/2),{},{}};
        for (int u=0;u<=n;++u) {
            s.p.emplace_back();
            s.w.emplace_back();
            const P a=pole(i*n+u);
            for (int v=0;v<=n;++v) {
                const P b=pole(j*n+v);
                const double w=R*a.z*b.z-r*(a.y*b.x-a.x*b.y);
                const P radial=x*(a.x*b.x-a.y*b.y)+y*(a.y*b.x+a.x*b.y);
                s.p.back().push_back(c+(radial*d-z*(r*(a.x*b.x+a.y*b.y)))*(d/w));
                s.w.back().push_back(w/R);
            }
        }
        l.append(s,true);
        if (j==0) edges[0].push_back(edge(s,0));
        if (i==1) edges[1].push_back(edge(s,1));
        if (j==1) edges[2].insert(edges[2].begin(),edge(s,2));
        if (i==0) edges[3].insert(edges[3].begin(),edge(s,3));
    }
    for (int i:{0,1}) {
        auto& arc=edges[i];
        auto& back=edges[3-i];
        arc.insert(arc.end(),back.begin(),back.end());
        l.face(arc);
    }
}

std::vector<Conic> profile(const W& ops,std::size_t begin) {
    W steps;
    steps.kind='[';
    steps.a.assign(ops.a.begin()+begin,ops.a.end());
    steps.a.front().a.front().s="base";
    // Horizontal half-planes clip the height intervals of the resulting meridian. Only end cuts commute here.
    double low=-INFINITY,high=INFINITY;
    while (steps.a.size()>1) {
        const auto& op=steps.a.back().a;
        if (op.size()!=2 || op[0].s!="intersect" || op[1].a.size()!=2) break;
        const auto& face=op[1].a;
        if (face[0].s=="bottom") high=std::min(high,number(face[1]));
        else if (face[0].s=="top") low=std::max(low,number(face[1]));
        else break;
        steps.a.pop_back();
    }
    std::string text;
    parameters::write(steps,text);
    std::vector<Conic> out;
    for (auto s:revolved::profile_quadric(text)) {
        s.u=std::max(s.u,low);
        s.v=std::min(s.v,high);
        if (s.u<s.v) out.push_back(s);
    }
    require(!out.empty(),"half-space leaves no part of the quadric");
    return out;
}
}

bool quadric(Solid& l,const W& ops) {
    if (ops.a.size()<2 || ops.a[1].a.size()!=2 || ops.a[1].a[0].s!="base") return false;
    const auto& b=ops.a[1].a[1].a;
    if (b.empty()) return false;
    const auto& kind=b[0].s;
    const bool single=ops.a.size()==2;
    const auto second=[&](const std::string& operation,const std::string& shape) {
        return ops.a.size()==3 && ops.a[2].a.size()==2 && ops.a[2].a[0].s==operation &&
               !ops.a[2].a[1].a.empty() && ops.a[2].a[1].a[0].s==shape;
    };
    if (kind=="quadric") {
        revolution(l,profile(ops,1));
    } else if (kind=="ruled_surface" && single && b.size()==5) {
        const double r=number(b[1]),u=number(b[2]),v=number(b[3]);
        close(l,ruled_lateral(l,{0,0,u},r,r,v-u,number(b[4])*pi/180));
    } else if (kind=="ellipsoid" && b.size()==3 && (single || second("intersect","top"))) {
        const P c=vector3(b[1]),axis=vector3(b[2]);
        ellipsoid(l,c,axis,single?c.z-axis.z:number(ops.a[2].a[1].a.at(1)));
    } else if (kind=="cylinder" && single && b.size()==6) {
        double r=number(b[3]),z=number(b[4]);
        close(l,ruled_lateral(l,{number(b[1]),number(b[2]),z},r,r,number(b[5])-z,0));
    } else if (kind=="ellipse_prism" && single && b.size()==4 && b[2].a.size()==2) {
        close(l,ruled_lateral(l,vector3(b[1]),number(b[2].a[0]),number(b[2].a[1]),number(b[3]),0));
    } else if (kind=="box" && b.size()==3) {
        const P p=vector3(b[1]),h=vector3(b[2]);
        require(h.x>0 && h.y>0 && h.z>0,"block with non-positive size");
        const Block block{p,p+h};
        if (second("subtract","ellipse_prism")) {
            const auto& e=ops.a[2].a[1].a;
            require(e.size()==4 && e[2].a.size()==2,"ellipse prism expects position, semi-axes and height");
            block.pierce(l,vector3(e[1]),number(e[2].a[0]),number(e[2].a[1]),number(e[3]));
        } else if (second("add","ellipse_prism")) {
            const auto& e=ops.a[2].a[1].a;
            require(e.size()==4 && e[2].a.size()==2,"ellipse prism expects position, semi-axes and height");
            auto c=vector3(e[1]),q=p+h;
            double a=number(e[2].a[0]),above=number(e[2].a[1]);
            require(c.z>=p.z && c.z<=q.z && c.x-a>p.x && c.x+a<q.x && c.y-above>p.y && c.y+above<q.y,
                "ellipse prism does not connect within the plate");
            auto r=ruled_lateral(l,{c.x,c.y,q.z},a,above,c.z+number(e[3])-q.z,0);
            block.walls(l,{},{times(r.lower)});
            l.face(r.upper);
        } else if (second("add","quadric")) {
            const auto s=profile(ops,2);
            require(s.size()==1,"block with more than one quadric segment");
            block.unite(l,s.front());
        } else return false;
    } else if (kind=="torus" && b.size()>=4) {
        const P c=vector3(b[1]);
        const double R=number(b[2]),r=number(b[3]);
        require(b.size()==4 || (b.size()==6 && number(b[5])-number(b[4])==360),"not a full torus");
        if (single) ring(l,c,R,r);
        else if (second("intersect","half_space")) {
            const auto& e=ops.a[2].a[1].a;
            require(e.size()==3,"half-space expects normal and level");
            bitangent(l,c,R,r,vector3(e[1]),number(e[2]));
        } else return false;
    } else return false;
    return true;
}
}
