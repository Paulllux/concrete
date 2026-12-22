// Offset curves and surfaces and rolling ball transitions as NURBS, with checked error.
#include "nurbs/lobatto_fit.h"

namespace wkern::nurbs {
namespace {
using namespace fitting;
const P z{0,0,1};

Curve translate(Curve k,P d) {
    for (auto& p:k.p) p=p+d;
    return k;
}
P displace(const Curve& k,double t,P axis,double distance) {
    auto [p,d]=k.touch(t);
    P n=cross(d,axis);
    require(norm(n)>1e-13,"no normal along the profile");
    return p+n*(distance/norm(n));
}

struct Pair { Curve base,parallel; };

// Use the same homogeneous denominator for both curves. Then the input of degree <= 10 stays exact under degree
// elevation and all linear combinations of the two curves are again splines with the same knots.
// regular: the caller has proven that the parallel curve has no cusp between a and b.
Pair parallel(Solid& g,const Curve& k,P axis,double d,double a=0,double b=1,bool regular=false) {
    require(k.g<=degree && a>=0 && a<b && b<=1 && d!=0,"unusable parallel curve");
    const Interpolation fit;
    const double tol=std::min(5e-10,2e-9*std::abs(d));
    Pair out{{degree,Row(degree+1,0),{},{}},{degree,Row(degree+1,0),{},{}}};
    auto append=[&](Curve& target,const Curve& arc,double ending) {
        auto i=target.p.empty()?0:1;
        target.p.insert(target.p.end(),arc.p.begin()+i,arc.p.end());
        target.w.insert(target.w.end(),arc.w.begin()+i,arc.w.end());
        target.k.insert(target.k.end(),degree,(ending-a)/(b-a));
    };
    auto cell=[&](auto& self_index,double u,double v,int depth)->void {
        RowPoles p,q,w;
        auto time=[&](double t){return t==1?v:u+(v-u)*t;};
        const P o=k(u);
        for (int i=0;i<=degree;++i) {
            double t=time(fit.t[i]),h=k.weight(t);
            w[i]={h,0,0};
            p[i]=(k(t)-o)*h;
            q[i]=(displace(k,t,axis,d)-o)*h;
        }
        p=fit.fit(p); q=fit.fit(q); w=fit.fit(w);
        std::vector<P> x,y;
        Row gew;
        for (int i=0;i<=degree;++i) {
            require(w[i].x>0,"invalid weight in offset");
            gew.push_back(w[i].x);
            x.push_back(o+p[i]/w[i].x);
            y.push_back(o+q[i]/w[i].x);
        }
        auto l=bezier(x,gew),r=bezier(y,gew);
        double error=0;
        // Independent measuring points. In the second direction of the rolling face and the ruled surface the
        // weights are positive. So the error on every intermediate row is at most that of the worst row.
        for (int i=0;i<=4*degree+1;++i) {
            double s=double(i)/(4*degree+1),t=time(s);
            error=std::max({error,norm(k(t)-l(s)),norm(displace(k,t,axis,d)-r(s))});
        }
        if (error>tol) {
            require(depth<12,"measured error of parallel curve too large");
            self_index(self_index,u,(u+v)/2,depth+1);
            self_index(self_index,(u+v)/2,v,depth+1);
            return;
        }
        for (int i=0;i<=2*degree && !regular;++i) {
            double t=double(i)/(2*degree);
            auto touch=l.touch(t).second;
            require(dot(touch,r.touch(t).second)>1e-7*dot(touch,touch),
                "parallel curve reaches a cusp in the kept interval");
        }
        g.deviation=std::max(g.deviation,error);
        require(out.base.p.size()+degree<=1024,"too many intervals in the parallel curve");
        append(out.base,l,v);
        append(out.parallel,r,v);
    };
    for (std::size_t i=k.g;i<k.p.size();++i) {
        double u=std::max(a,k.k[i]),v=std::min(b,k.k[i+1]);
        if (u<v) cell(cell,u,v,0);
    }
    out.base.k.push_back(1);
    out.parallel.k.push_back(1);
    return out;
}

// In every normal plane an arc has its two touch points A,B and the intersection point C of the tangents. For
// the rolling ball the center is A+B-C. The weights give the quarter circle, also after anisotropic scaling.
Curve section(P a,P c,P b,Transition o) {
    if (o.kind==Transition::segment) return line(a,b);
    if (o.kind==Transition::g2) return bezier({a,(a+c)/2,c,(c+b)/2,b});
    if (o.kind==Transition::given) {
        std::vector<P> p{a};
        for (std::size_t i=1;i+1<o.poles.size();++i) p.push_back(c+(a-c)*o.poles[i][0]+(b-c)*o.poles[i][1]);
        p.push_back(b);
        return bezier(p);
    }
    double w=std::sqrt(.5);
    if (o.kind==Transition::conical) {
        require(o.rho>0 && o.rho<1,"rho of conic outside (0,1)");
        w=o.rho/(1-o.rho);
    }
    return bezier({a,c,b},{1,w,1});
}

Patch transition(const Curve& a,const Curve& c,const Curve& b,Transition o) {
    require(a.k==b.k && a.k==c.k && a.w==b.w && a.w==c.w,"incompatible tangents");
    Patch l;
    l.gu=a.g; l.ku=a.k;
    for (std::size_t i=0;i<a.p.size();++i) {
        auto k=section(a.p[i],c.p[i],b.p[i],o);
        l.gv=k.g; l.kv=k.k;
        l.p.push_back(k.p);
        for (auto& w:k.w) w*=a.w[i];
        l.w.push_back(k.w);
    }
    return l;
}

// One straight extrusion with a smooth side wall that closes around. The cover faces may contain other outer
// and inner loops.
P direction(const Patch& l) {
    require(l.gv==1 && l.p.front().size()==2,"straight extrusion with two rows expected");
    P h=l.p[0][1]-l.p[0][0];
    require(norm(h)>0,"extrusion without height");
    for (std::size_t i=0;i<l.p.size();++i) {
        auto& row=l.p[i];
        require(norm(row[1]-row[0]-h)<1e-11 && l.w[i][0]==l.w[i][1] &&
            std::abs(dot(row[0]-l.p[0][0],h))<1e-11*norm(h),
            "variable or skew extrusion");
    }
    return h;
}
const Field& lateral(const Solid& g) {
    g.check();
    const Field* m=nullptr;
    for (auto& v:g.fields) if (v.patch.gu || v.radius) {
        require(!m && v.complete && v.side[0] && v.side[2] && v.side[1]==-v.side[3],
            "one closed prism lateral expected");
        m=&v;
    }
    require(m && g.cavities.empty(),"no single prism lateral");
    P h=direction(m->patch);
    require(norm(cross(h,z))<1e-12 && h.z>0,"upward extrusion expected");
    return *m;
}

void pull(Solid& g,const Loop& profile,P h) {
    Loop upper;
    for (auto& k:profile) {
        auto b=translate(k,h);
        upper.push_back(b);
        if (k.g==1) g.face({k,line(k.p.back(),b.p.back()),times(b),line(b.p.front(),k.p.front())});
        else g.append(ruled(k,b));
    }
    g.face(times(profile));
    g.face(upper);
}
}

void edit_edge(Solid& g,const Solid& base,const std::string& choice,Transition o) {
    const auto& m=lateral(base);
    const bool foot=choice=="foot",hole=m.around;
    require((hole && choice=="hole_top") || (!hole && (foot || choice=="top")),
        "edge choice does not match prism lateral");
    auto h=direction(m.patch);
    require(o.width>0 && o.height>0 && o.height<h.z,"transition does not fit on the lateral");
    auto lower=edge(m.patch,0),upper=times(edge(m.patch,2));
    const P step=z*(foot?o.height:-o.height);
    auto pairing=parallel(g,foot?lower:upper,z,(hole || foot)?o.width:-o.width);
    auto& edge_face=pairing.parallel;
    if (foot) lower=translate(lower,step);
    else upper=translate(upper,step);
    g.append(ruled(lower,upper),hole);
    g.append(transition(translate(pairing.base,step),pairing.base,edge_face,o),foot || hole);

    const int rib=m.side[foot?0:2];
    for (auto& v:base.fields) if (&v!=&m) {
        std::vector<Loop> holes;
        Loop outer;
        bool modified=false;
        for (std::size_t i=0;i<v.loops.size();++i) {
            auto& loop=i?holes.emplace_back():outer;
            for (int id:v.loops[i]) {
                if (std::abs(id)==std::abs(rib)) {
                    require(i==std::size_t(hole || foot),"wrong inner or outer loop chosen");
                    loop.push_back(hole || foot?times(edge_face):edge_face);
                    modified=true;
                } else {
                    auto& k=base.edges[std::abs(id)-1].curve;
                    loop.push_back(id>0?k:times(k));
                }
            }
        }
        if (modified && (hole || foot)) {
            require(holes.size()==1,"several openings in the touch face");
            for (auto& k:outer) {
                require(k.g==1,"non-straight outline of the plate");
                for (auto p:edge_face.p)
                    require(cross(k.p.back()-k.p.front(),p-k.p.front()).z>0,"transition touches plate edge");
            }
        }
        g.face(outer,holes);
    }
}

void edit_angle(Solid& g,P low,P high,int axis,int s,int t,Transition o) {
    // The chosen edge runs parallel to the axis. The two signs choose which of the four parallel edges is
    // processed.
    const P e[]={{1,0,0},{0,1,0},z};
    require(axis>=0 && axis<3 && std::abs(s)==1 && std::abs(t)==1,"invalid block edge");
    P u=e[(axis+1)%3]*s,v=e[(axis+2)%3]*t,w=cross(u,v);
    auto size=[&](P a){return std::abs(dot(high-low,a));};
    P x=u*size(u),y=v*size(v),h=w*size(w);
    require(high.x>low.x && high.y>low.y && high.z>low.z && o.width>0 && o.height>0 &&
        o.width<size(u) && o.height<size(v),"transition does not fit on the block edge");
    P p=(low+high-x-y-h)/2,c=p+x+y,a=c-v*o.height,b=c-u*o.width;
    pull(g,{line(p,p+x),line(p+x,a),section(a,c,b,o),line(b,p+y),line(p+y,p)},h);
}

void thicken(Solid& g,const Patch& l,double d) {
    auto h=direction(l);
    auto k=edge(l,0);
    auto q=parallel(g,k,h/norm(h),d).parallel;
    Loop loop{k,line(k.p.back(),q.p.back()),times(q),line(q.p.front(),k.p.front())};
    pull(g,d>0?times(loop):loop,h);
}

// The medial axis of an ellipse lies on the major axis. After a fold-over the inner parallel intersects its
// mirror image there. Find the nontrivial zero of the short coordinate on the first quarter and leave out the
// loop at both ends. The two pieces get their own vertical edges.
void shrink(Solid& g,Curve k,P h,double d) {
    require(k.g==2 && k.p.size()==9 && k.k==Row{0,0,0,.25,.25,.5,.5,.75,.75,1,1,1},
        "shrinking past the curvature needs an ellipse in four quarters");
    const P c=(k.p[0]+k.p[4])/2;
    if (norm(k.p[2]-c)>norm(k.p[0]-c)) {
        auto p=k.p;
        for (int i=0;i<9;++i) k.p[i]=p[(i+2)%8];
    }
    const P x=k.p[0]-c,y=k.p[2]-c;
    const double a=norm(x),b=norm(y);
    require(d<b && std::abs(dot(x,y))<1e-12*a*b,"shrinking leaves no ellipse prism");
    const P axis[]={x,y,x*(-1),y*(-1),x};
    for (int i=0;i<4;++i)
        require(norm(k.p[2*i]-c-axis[i])<1e-11 && norm(k.p[2*i+1]-c-axis[i]-axis[i+1])<1e-11 &&
            k.w[2*i]==1 && std::abs(k.w[2*i+1]-std::sqrt(.5))<1e-13,
            "quadratic arc is not an ellipse quarter");
    if (d<b*b/a) {
        pull(g,{parallel(g,k,z,-d).parallel},h);
        return;
    }
    double u=0,v=.25;
    for (int i=0;i<54;++i) {
        double t=(u+v)/2;
        if (dot(displace(k,t,z,-d)-c,y)<0) u=t;
        else v=t;
    }
    auto upper=parallel(g,k,z,-d,v,.5-v).parallel;
    auto lower=parallel(g,k,z,-d,.5+v,1-v).parallel;
    pull(g,{upper,lower},h);
}

void offset_prism(Solid& g,const Solid& base,double d) {
    auto& m=lateral(base);
    require(base.fields.size()==3 && !m.around,"offset expects a massive prism");
    const P h=direction(m.patch);
    auto k=edge(m.patch,0);
    if (d<0) {
        require(h.z+2*d>0,"no height after shrinking");
        shrink(g,translate(k,z*(-d)),h+z*(2*d),-d);
        return;
    }
    auto pairing=parallel(g,k,z,d);
    auto& a=pairing.base;
    auto& b=pairing.parallel;
    // The normal turns along both edges from the lateral normal to the normal of the corresponding cover face.
    g.append(ruled(b,translate(b,h)));
    for (int i:{0,1}) {
        P angle=h*i,face=angle+z*(i?d:-d);
        auto arc=transition(translate(b,angle),translate(b,face),translate(a,face),{d,d});
        g.append(arc,!i);
        g.face({i?times(edge(arc,2)):edge(arc,2)});
    }
}

// On a patch of revolution the normal lies in the meridian plane, also at the poles via the one-sided limit.
// Check the tensor product of the given patch before determining the offset in that chart.
void offset_revolution(Solid& g,const Solid& base,double d,bool cavity) {
    base.check();
    require(base.fields.size()==1 && base.fields.front().complete,"closed patch of revolution expected");
    const auto& l=base.fields.front().patch;
    auto k=times(edge(l,3));
    P c=k.p.front();
    c.z=0;
    k=translate(k,c*(-1));
    require(k.p.back().x==0 && k.p.back().y==0,"two poles on the same axis expected");
    auto test=rotate(k,0,2*pi);
    require(test.ku==l.ku && test.gu==l.gu,"expected circle parallels in four quarters");
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<k.p.size();++j)
        require(norm(test.p[i][j]+c-l.p[i][j])<1e-10 && std::abs(test.w[i][j]-l.w[i][j])<1e-12,
            "the NURBS is not a patch of revolution about z");
    auto q=parallel(g,k,{0,-1,0},d).parallel;
    for (auto p:{&q.p.front(),&q.p.back()}) {
        require(std::abs(p->x)<1e-10,"offset does not close on the axis");
        p->x=0;
    }
    auto out=rotate(q,0,2*pi);
    for (auto& row:out.p) for (auto& p:row) p=p+c;
    if (cavity) g.cavities.push_back(Id(g.fields.size()));
    g.append(out,cavity);
}

// The meridian at latitude parameter u: (a c, b u) with c^2 + u^2 = 1 and w^2 = b^2 c^2 + a^2 u^2. Moved inward by t it is
// (c (a - b t / w), u (b - a t / w)), and it stands still where t is the radius of curvature w^3 / (a b).
// Longer than wide (b > a), w falls from the equator to the poles, where that radius is a^2 / b. Up to there all of the curve
// stays. Beyond, the normals of one latitude meet on the axis at w = b t / a, and what lies between that latitude and the pole
// drops out; w^3 > a b t on the rest, because t > a^2 / b there. For a > b the roles of the two coordinates change: the two halves
// meet in the plane of the equator, at w = a t / b, and what is nearer to the equator drops out.
bool shrink_spheroid(Solid& g,const algebra::Fraction& a,const algebra::Fraction& b,P c,const algebra::Fraction& t,bool cavity) {
    using Q=algebra::Fraction;
    const bool upright=compare(b,a)>0;
    const Q &small=upright?a:b,&large=upright?b:a,least=small*small/large; // the least radius of curvature
    // Well below it the general way does.
    if (!compare(a,b) || compare(t*Q(1024),least*Q(1023))<0) return false;
    require(compare(t,small)<0,"shrinking leaves nothing of the ellipsoid");
    // The square of the coordinate across the crossing line where the curve is cut off, 0 when it is not.
    const Q w=large*t/small,cut=compare(t,least)>0?(w*w-small*small)/(large*large-small*small):Q();
    const double across=std::sqrt(cut.value()),along=std::sqrt((Q(1)-cut).value());
    // An arc of the unit circle, stretched to the ellipse.
    auto arc=[&](P p,P q) {
        const double f=1+dot(p,q);
        Curve k=bezier({p,(p+q)/f,q},{1,std::sqrt(f/2),1});
        for (P& s:k.p) s={s.x*a.value(),0,s.z*b.value()};
        return k;
    };
    auto append=[&](const Curve& meridian,bool lower_pole,bool upper_pole) {
        auto q=parallel(g,meridian,{0,-1,0},-t.value(),0,1,true).parallel;
        for (auto [p,pole]:{std::pair{&q.p.front(),lower_pole},{&q.p.back(),upper_pole}}) {
            double& zero=pole?p->x:p->z;
            require(std::abs(zero)<1e-10,"offset does not close");
            zero=0;
        }
        // At the least radius of curvature the meridian leaves the axis as s^3: poles on the axis but for rounding.
        for (P& p:q.p) {
            require(p.x>-1e-10,"offset crosses the axis");
            p.x=std::max(p.x,0.);
        }
        auto out=rotate(q,0,2*pi);
        for (auto& row:out.p) for (auto& p:row) p=p+c;
        g.append(out,cavity);
        g.fields.back().turned=c;
    };
    if (cavity) g.cavities.push_back(Id(g.fields.size()));
    if (upright) append(chain({arc({across,0,-along},{1,0,0}),arc({1,0,0},{across,0,along})}),true,true);
    else {
        append(arc({0,0,-1},{along,0,-across}),true,false);
        append(arc({along,0,across},{0,0,1}),false,true);
    }
    return true;
}
}

