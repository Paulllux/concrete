// Bores, chambers, grooves and round walls in the loop model, with volume and area.
#include "features/feature_model.h"

namespace wkern::feat {
namespace {

R kw(const R& x) { return x*x; }
P op(P p,int k,R z) { p[k]=z; return p; }
P radius(int i,int k=2) {
    const int j=i%4;
    auto v=axis((k+1+j%2)%3);
    return j<2 ? v : -v;
}
P flat(P p) { return op(p,2,0); }
R distance2(P p,P c) { auto v=flat(p-c); return dot(v,v); }

// Only the designations may be rounded. Opposite faces and distances of the model are checked exactly.
bool on_lateral(P p,P c,R r,R a,R b) {
    return a<p[2] && p[2]<b && abs(distance2(p,c)-r*r)<r*r/500000000;
}
bool chosen(const Op& o,P p,P q) {
    R margin2=dot(p-q,p-q)/kw(R(1000000000));
    bool found=false;
    for (const auto& pairing:o.edges) {
        bool good=true;
        for (int i=0;i<3;++i) {
            R a=pairing[0][i],b=pairing[1][i];
            if ((kw(p[i]-a)>=margin2 || kw(q[i]-b)>=margin2) &&
                (kw(p[i]-b)>=margin2 || kw(q[i]-a)>=margin2)) { good=false; break; }
        }
        if (good && found) return false;
        found=found || good;
    }
    return found;
}
bool ring_choice(const Op& o,P c,R r) {
    P v={r,r,0};
    return chosen(o,c-v,c+v);
}

Loop circle(P c,R r,int k=2) {
    Loop l;
    for (int i=0;i<4;++i) l.push_back(arc(c+radius(i,k)*r,c));
    return l;
}
Loop rectangle(P a,P b,R z) {
    return {op(a,2,z),P{b[0],a[1],z},op(b,2,z),P{a[0],b[1],z}};
}
void walls(Model& m,P a,P b,bool inner=false) {
    auto l=rectangle(a,b,a[2]);
    for (int i=0;i<4;++i) {
        auto p=l[i].p,q=l[(i+1)%4].p;
        Loop edge={p,q,op(q,2,b[2]),op(p,2,b[2])};
        m.face(inner?times(edge):edge);
    }
}
void block(Model& m,P a,P b,std::vector<Loop> lower={},std::vector<Loop> upper={}) {
    auto d=b-a;
    walls(m,a,b);
    m.face(times(rectangle(a,b,a[2])),lower);
    m.face(rectangle(a,b,b[2]),upper);
    m.volume=m.volume+d[0]*d[1]*d[2];
    m.area=m.area+2*(d[0]*d[1]+d[1]*d[2]+d[2]*d[0]);
}
bool past(P a,P b,P c,R r) {
    for (int k:{0,1}) if (c[k]-r<=a[k] || c[k]+r>=b[k]) return false;
    return true;
}

// For a directed meridian piece from (r,z) to (s,w) the positive normal is (dw,-dr). The two quantities are
// π∫ρ² dz and 2π∫ρ ds. The planar covers count only for the area.
struct Circuit {
    Model& m;
    P axis_spot;
    int k=2;
    P center(R z) const { return op(axis_spot,k,z); }
    Loop ring(R r,R z) const { return circle(center(z),r,k); }
    void straight(R r,R z,R s,R w,int count=4) const {
        P a=center(z),b=center(w);
        const R h=w-z;
        if (h==0 && s==r) return;
        const int grow=sign(s-r);
        for (int i=0;i<count;++i) {
            auto v=radius(i,k),u=radius(i+1,k);
            Loop l={arc(a+r*v,a),a+r*u,arc(b+s*u,b),b+s*v};
            if (!grow) m.cylinder(l,a,axis(k),r);
            else m.cone(l,a,axis(k)*(grow*sign(h)),r,atan(abs((s-r)/h)));
        }
        m.volume=m.volume+pi()*count*h*(kw(r)+r*s+kw(s))/12;
        m.area=m.area+pi()*count*(r+s)*root(kw(h)+kw(s-r))/4;
    }
    // R and d are the major and minor radius. Start and end of the profile arc lie in the same half circle,
    // |angle| < π.
    void round(R large,R d,R level,R r,R z,R s,R w,R angle,int count=4) const {
        P c=center(level),a=center(z),b=center(w);
        for (int i=0;i<count;++i) {
            P v=radius(i,k),u=radius(i+1,k);
            Loop l;
            if (r>0) l.push_back(arc(a+r*v,a));
            l.push_back(arc(a+r*u,c+large*u));
            if (s>0) l.push_back(arc(b+s*u,b));
            l.push_back(arc(b+s*v,c+large*v));
            m.torus(l,c,axis(k),large,d);
        }
        const R y=z-level,v=w-level;
        // ρ = R + d cos(t), z = level + d sin(t).
        m.volume=m.volume+pi()*count*((kw(large)+kw(d))*(v-y)+
            large*(kw(d)*angle+v*(s-large)-y*(r-large))-(v*v*v-y*y*y)/3)/4;
        m.area=m.area+pi()*count*d*abs(large*angle+v-y)/2;
    }
};

// Shift the bore edge along the circle until it reaches the axis or the raised floor. Decide the order before
// taking the root.
void grow_hole(const Circuit& o,R r,R d,R lower,R upper,bool through) {
    auto& m=o.m;
    const R p=through?R(0):std::max(R(0),d-(upper-lower));
    const bool is_closed=kw(r)+kw(p)<=kw(d);
    const R u=is_closed?r:root(kw(d)-kw(p));
    const R q=is_closed?root(kw(d)-kw(r)):p;
    const R s=is_closed?R(0):r-u;
    const R angle=q==0?pi()/2:atan(u/q);
    o.round(r,d,upper,r,upper+d,s,upper+q,angle);
    m.area=m.area-pi()*r*r;
    if (through) {
        o.round(r,d,lower,s,lower-q,r,lower-d,angle);
        m.area=m.area-pi()*r*r;
    }
    if (is_closed) return;
    if (!through) {
        m.face(o.ring(s,lower+d));
        m.area=m.area+pi()*s*s;
    }
    if (through || upper>lower+d) o.straight(s,upper,s,through?lower:lower+d);
}

// All twelve edges of the box a..b, each chosen exactly once.
bool all_twelve(P a,P b,const Op& o) {
    if (o.edges.size()!=12) return false;
    std::vector<std::array<int,4>> seen;
    for (const auto& e:o.edges) {
        int axis=-1; std::array<int,4> key{};
        for (int k=0;k<3;++k) {
            const bool p0=e[0][k]==a[k]||e[0][k]==b[k], p1=e[1][k]==a[k]||e[1][k]==b[k];
            if (!p0 || !p1) return false;
            if (e[0][k]!=e[1][k]) { if (axis>=0) return false; axis=k; }
            else key[1+k]=e[0][k]==b[k];
        }
        if (axis<0) return false;
        key[0]=axis; key[1+axis]=0;
        for (const auto& x:seen) if (x==key) return false;
        seen.push_back(key);
    }
    return true;
}

bool grow(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    if (o.kind!="offset" || o.d<=0 || o.cut) return false;
    const P a=ops.front().angle,b=a+ops.front().sizes;
    // A box with all edges filleted (radius s) is its core a+s..b−s grown by s; the bores lie inside the planar
    // part of the top face, so their growth depends only on the growth itself.
    std::size_t first=1;
    P ka=a,kb=b;
    R s=0;
    if (ops.size()>3 && ops[1].kind=="fillet") {
        const auto& f=ops[1];
        if (!f.course.empty() || !(f.d>0) || !all_twelve(a,b,f)) return false;
        s=f.d;
        for (int k=0;k<3;++k) { ka[k]=a[k]+s; kb[k]=b[k]-s; if (!(ka[k]<kb[k])) return false; }
        first=2;
    }
    std::vector<Loop> lower,upper;
    for (std::size_t j=first;j+1<ops.size();++j) {
        const auto& g=ops[j];
        if (g.kind!="subtract" || g.shape!="cyl" || g.axis!=2 ||
            !past(ka,kb,g.angle,g.radius) || g.angle[2]>=b[2] || g.angle[2]+g.length<b[2]) return false;
        for (std::size_t k=first;k<j;++k)
            if (distance2(g.angle,ops[k].angle)<=kw(g.radius+ops[k].radius)) return false;
    }
    for (std::size_t j=first;j+1<ops.size();++j) {
        const auto& g=ops[j];
        const bool through=g.angle[2]<=a[2];
        const Circuit hole{m,g.angle};
        if (through) lower.push_back(hole.ring(g.radius,a[2]-o.d));
        upper.push_back(times(hole.ring(g.radius,b[2]+o.d)));
        grow_hole(hole,g.radius,o.d,std::max(a[2],g.angle[2]),b[2],through);
    }
    grow_box(m,ka,kb,s+o.d,lower,upper);
    return true;
}

bool plate(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    if (o.kind!="thicken" || o.points.empty()) return false;
    const P a=ops.front().angle,b=a+ops.front().sizes;
    const R z=o.points[0][2];
    if (z!=b[2] && z!=a[2]) return false;
    for (auto p:o.points) if (p[2]!=z || !past(a,b,p,0)) return false;
    for (std::size_t j=1;j+1<ops.size();++j) {
        const auto& g=ops[j];
        if (g.kind!="subtract" || g.shape!="cyl" || g.axis!=2 || !past(a,b,g.angle,g.radius) ||
            g.angle[2]>a[2] || g.angle[2]+g.length<b[2]) return false;
        for (auto p:o.points) if (distance2(p,g.angle)<=kw(g.radius)) return false;
        for (std::size_t k=1;k<j;++k)
            if (distance2(g.angle,ops[k].angle)<=kw(g.radius+ops[k].radius)) return false;
    }
    const R lo=o.side==(z==b[2]?"outside":"inside")?z:z-o.d;
    const R hi=o.side==(z==b[2]?"inside":"outside")?z:z+o.d;
    std::vector<Loop> lower,upper;
    for (std::size_t j=1;j+1<ops.size();++j) {
        const auto& g=ops[j];
        const Circuit hole{m,g.angle};
        hole.straight(g.radius,hi,g.radius,lo);
        lower.push_back(hole.ring(g.radius,lo));
        upper.push_back(times(hole.ring(g.radius,hi)));
        m.area=m.area-2*pi()*kw(g.radius);
    }
    block(m,op(a,2,lo),op(b,2,hi),lower,upper);
    return true;
}


// Section of the cavity if the skin of the bore continues into the side wall. Walk along the kept circular arc,
// away from the right wall.
void incised(Model& m,P a,P b,P c,R r,Loop& cap) {
    const R x=b[0]-c[0],y=root(kw(r)-kw(x)),z=a[2],w=b[2];
    P p=op(c,2,z),v=p+P{x,-y,0},u=p+P{x,y,0};
    Loop l={op(a,2,z),P{b[0],a[1],z},arc(v,p),arc(p-r*axis(1),p),
           arc(p-r*axis(0),p),arc(p+r*axis(1),p),u,op(b,2,z),P{a[0],b[1],z}};
    Loop upper;
    for (std::size_t i=0;i<l.size();++i) {
        const auto& edge=l[i];
        const P q=edge.p,t=l[(i+1)%l.size()].p,V=op(q,2,w),U=op(t,2,w);
        if (edge.kind.empty()) {
            upper.push_back(V);
            m.face({q,V,U,t});
        } else {
            const P d=op(p,2,w);
            upper.push_back(arc(V,d));
            m.cylinder({q,arc(V,d),U,arc(t,p)},c,axis(2),r);
        }
    }
    m.face(l);
    cap=times(upper);
    auto d=b-a;
    const R angle=pi()-atan(y/x);
    const R average=d[0]*d[1]-(r*r*angle+x*y);
    const R perimeter=2*(d[0]+d[1]-y+r*angle);
    m.volume=m.volume-d[2]*average;
    m.area=m.area+d[2]*perimeter;
}

bool cavity(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    const auto& g=ops[1];
    if (o.kind!="shell" || o.side!="inside" || o.points.empty() || g.kind!="subtract") return false;
    const P a=ops.front().angle,b=a+ops.front().sizes,c=g.angle;
    const R r=g.radius,t=o.d;
    if (!past(a,b,c,r) || c[2]>a[2] || c[2]+g.length<b[2]) return false;
    bool hole=false,upper=false;
    for (auto p:o.points) {
        if (on_lateral(p,c,r,a[2],b[2])) hole=true;
        else if (p[2]==b[2] && past(a,b,p,0) && distance2(p,c)>r*r) upper=true;
        else return false;
    }
    if (hole==upper) return false;
    const Circuit h{m,c};
    const R s=hole?r:r+t;
    const P v=a+P{t,t,t},u=b-P{t,t,upper?R(0):t};
    for (int k=0;k<3;++k) if (v[k]>=u[k]) return false;
    if (!past(v,u,c,s)) {
        if (!upper || c[0]>=u[0] || c[0]+s==u[0] || c[0]-s<=v[0] ||
            c[1]-s<=v[1] || c[1]+s>=u[1]) return false;
        // The opening and the floor have the same section. Their area contributions relative to the block
        // cancel.
        Loop cap;
        incised(m,v,u,c,s,cap);
        block(m,a,b,{h.ring(r,a[2])},{cap,times(h.ring(r,b[2]))});
        h.straight(r,b[2],r,a[2]);
        m.area=m.area-2*pi()*kw(r);
        return true;
    }
    if (hole) {
        block(m,a,b,{h.ring(r,a[2])},{times(h.ring(r,b[2]))});
        h.straight(r,b[2],r,u[2]);
        h.straight(r,v[2],r,a[2]);
        m.face(times(rectangle(v,u,u[2])),{h.ring(r,u[2])});
        m.area=m.area+2*(u[0]-v[0])*(u[1]-v[1])-4*pi()*r*r;
    } else {
        block(m,a,b,{h.ring(r,a[2])},{times(rectangle(v,u,b[2]))});
        m.face(h.ring(s,b[2]),{times(h.ring(r,b[2]))});
        h.straight(r,b[2],r,a[2]);
        h.straight(s,v[2],s,b[2]);
        m.area=m.area-2*pi()*r*r;
    }
    m.face(rectangle(v,u,v[2]),{times(h.ring(s,v[2]))});
    walls(m,v,u,true);
    auto d=u-v;
    m.volume=m.volume-d[0]*d[1]*d[2];
    m.area=m.area+2*(d[0]+d[1])*d[2];
    return true;
}

bool vertical_lateral(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    const auto& g=ops[1];
    const P a=ops.front().angle,b=a+ops.front().sizes,c=g.angle;
    const R r=g.radius,d=o.d;
    const bool ridge=g.kind=="add";
    if (!past(a,b,c,r)) return false;
    if (ridge ? c[2]!=b[2] : (g.kind!="subtract" || c[2]>a[2] || c[2]+g.length<b[2])) return false;
    const R z=ridge?b[2]:a[2],w=ridge?c[2]+g.length:b[2];
    const Circuit wall{m,c};
    R low,high;
    if (o.kind=="draft") {
        if (o.points.empty() || o.separation || o.direction[0]!=0 || o.direction[1]!=0 ||
            o.direction[2]==0 || abs(o.angle_degrees)>=90) return false;
        for (auto p:o.points) if (!on_lateral(p,c,r,z,w)) return false;
        R k=tan(pi()*o.angle_degrees/180)*sign(o.direction[2])*(ridge?-1:1);
        low=r+(z-o.neutral[2])*k;
        high=r+(w-o.neutral[2])*k;
        if (low<=0 || high<=0 || !past(a,b,c,low) || !past(a,b,c,high)) return false;
        if (ridge) wall.straight(low,z,high,w);
        else wall.straight(high,w,low,z);
    } else {
        if ((o.kind!="fillet" && o.kind!="chamfer") || o.edges.size()!=2 || !ring_choice(o,wall.center(z),r) ||
            !ring_choice(o,wall.center(w),r) || !o.course.empty() ||
            o.with_angle || o.d2!=d || !o.points.empty() || 2*d>w-z ||
            !past(a,b,c,r+d) || (ridge && r<=d)) return false;
        low=r+d;
        high=ridge?r-d:r+d;
        auto edge=[&](R rr,R zz,R ss,R ww,R level,R large,int sense) {
            if (o.kind=="fillet") wall.round(large,d,level,rr,zz,ss,ww,pi()*sense/2);
            else wall.straight(rr,zz,ss,ww);
        };
        if (ridge) {
            edge(low,z,r,z+d,z+d,low,-1);
            wall.straight(r,z+d,r,w-d);
            edge(r,w-d,high,w,w-d,high,1);
        } else {
            edge(high,w,r,w-d,w-d,high,1);
            wall.straight(r,w-d,r,z+d);
            edge(r,z+d,low,z,z+d,low,1);
        }
    }
    if (ridge) {
        block(m,a,b,{}, {times(wall.ring(low,z))});
        m.face(wall.ring(high,w));
        m.area=m.area+pi()*(kw(high)-kw(low));
    } else {
        block(m,a,b,{wall.ring(low,z)},{times(wall.ring(high,w))});
        m.area=m.area-pi()*(kw(high)+kw(low));
    }
    return true;
}


// Draft of the two end faces of a cross bore. The axis interval is affine in z, so the mean over both disk and
// lateral is the value on the axis. The intersection curves on the end faces are ellipses.
bool transverse(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    if (o.kind!="draft" || g.kind!="subtract" || o.points.empty() || o.separation ||
        o.direction[0]!=0 || o.direction[1]!=0 || o.direction[2]==0 ||
        abs(o.angle_degrees)>=90 || o.angle_degrees==0) return false;
    const P a=ops.front().angle,b=a+ops.front().sizes,c=g.angle,d=b-a;
    const R r=g.radius;
    for (int j:{1,2}) if (c[j]-r<=a[j] || c[j]+r>=b[j]) return false;
    bool before=false,behind=false;
    for (auto p:o.points) {
        if (p[1]<=a[1] || p[1]>=b[1] || p[2]<=a[2] || p[2]>=b[2] ||
            kw(p[1]-c[1])+kw(p[2]-c[2])<=r*r) return false;
        if (p[0]==a[0]) before=true;
        else if (p[0]==b[0]) behind=true;
        else return false;
    }
    if (!before || !behind) return false;
    const R k=tan(pi()*o.angle_degrees/180)*sign(o.direction[2]),h=o.neutral[2];
    auto width=[&](R z){return d[0]-2*k*(z-h);};
    for (auto z:{a[2],b[2]}) if (width(z)<=0 || a[0]+k*(z-h)<c[0] ||
        b[0]-k*(z-h)>c[0]+g.length) return false;
    auto edge=[&](R z){
        return rectangle(a+axis(0)*(k*(z-h)),b-axis(0)*(k*(z-h)),z);
    };
    auto l=edge(a[2]),u=edge(b[2]);
    m.face(times(l)); m.face(u);
    Loop holes[2];
    P middle[2];
    for (int i=0;i<2;++i) {
        int j=2*i,e=i?1:3;
        m.face({l[j].p,l[j+1].p,u[j+1].p,u[j].p});
        int sense=i?-1:1;
        auto& p=middle[i]=op(c,0,(i?b[0]:a[0])+sense*k*(c[2]-h));
        for (auto v:{axis(1),axis(2)+axis(0)*(k*sense),-axis(1),-axis(2)-axis(0)*(k*sense)})
            holes[i].push_back(ellipse(p+v*r,p));
        m.face({l[e].p,l[(e+1)%4].p,u[(e+1)%4].p,u[e].p},{i?times(holes[i]):holes[i]});
    }
    for (int i=0;i<4;++i) {
        int j=(i+1)%4;
        m.cylinder({holes[1][i],holes[1][j].p,ellipse(holes[0][j].p,middle[0]),holes[0][i].p},c,axis(0),r);
    }
    const R B=width(a[2])+width(b[2]),L=width(c[2]);
    m.volume=d[1]*d[2]*B/2-pi()*r*r*L;
    m.area=B*(d[1]+d[2])+2*root(1+k*k)*(d[1]*d[2]-pi()*r*r)+2*pi()*r*L;
    return true;
}

bool half_tube(const Ops& ops,Model& m) {
    const auto& g=ops[0];
    const auto& x=ops[1];
    const auto& o=ops[2];
    if (g.axis!=2 || x.kind!="intersect" || x.shape!="box" || o.kind!="thicken" || o.points.empty()) return false;
    const P c=g.angle,a=x.angle,b=a+x.sizes;
    const R z=c[2],w=z+g.length,r=g.radius;
    if (a[0]>c[0]-r || b[0]<c[0]+r || a[1]!=c[1] || b[1]<c[1]+r ||
        a[2]>z || b[2]<w) return false;
    for (auto p:o.points) if (p[1]<=c[1] || !on_lateral(p,c,r,z,w)) return false;
    R s=o.side=="outside"?r:r-o.d,t=o.side=="inside"?r:r+o.d;
    if (s<=0) return false;
    Circuit lateral{m,c};
    lateral.straight(s,w,s,z,2);
    lateral.straight(t,z,t,w,2);
    for (int i:{-1,1}) {
        auto p=op(c,2,i>0?w:z),q=op(c,2,i>0?z:w);
        Loop l={arc(p+t*axis(0),p),arc(p+t*axis(1),p),p-t*axis(0),
               arc(p-s*axis(0),p),arc(p+s*axis(1),p),p+s*axis(0)};
        m.face(i>0?l:times(l));
        auto v=i*axis(0);
        m.face({p+t*v,p+s*v,q+s*v,q+t*v});
    }
    m.area=m.area+pi()*(kw(t)-kw(s))+2*g.length*(t-s);
    return true;
}

bool half_ring(const Ops& ops,Model& m) {
    const auto& g=ops.front();
    const auto& o=ops.back();
    if (o.kind!="shell" || g.begin!=0 || g.end!=180 || o.side!="inside") return false;
    const P c=g.angle;
    const R R0=g.radius,r=g.end_radius,s=r-o.d;
    if (s<=0 || R0<=r) return false;
    bool left=false,right=false;
    for (auto p:o.points) {
        if (p[1]!=c[1] || kw(abs(p[0]-c[0])-R0)+kw(p[2]-c[2])>=r*r) return false;
        if (p[0]<c[0]) left=true; else right=true;
    }
    if (!left || !right) return false;
    Circuit ring{m,c};
    for (int sense:{1,-1}) {
        const R d=sense>0?r:s;
        for (int i=0;i<4;++i) {
            auto a=radius(i),b=radius(i+1);
            if (sense<0) std::swap(a,b);
            ring.round(R0,d,c[2],R0+d*a[0],c[2]+d*a[1],R0+d*b[0],c[2]+d*b[1],sense*pi()/2,2);
        }
        const P p=c+sense*R0*axis(0);
        auto loop=[&](R t){
            Loop l;
            for (auto v:{axis(0),axis(2),-axis(0),-axis(2)}) l.push_back(arc(p+v*t,p));
            return l;
        };
        m.face(loop(r),{times(loop(s))});
    }
    m.area=m.area+2*pi()*(kw(r)-kw(s));
    return true;
}


// Straight extruded section with straight and round pieces. Project the directed chords onto the normal and add
// for every arc the circle sector minus its triangle.
Loop side_wall(Model& m,const Loop& l,P n,R height,R& perimeter,R& surface_area) {
    P d=n*height;
    Loop upper;
    for (std::size_t i=0;i<l.size();++i) {
        const auto& edge=l[i];
        const P p=edge.p,q=l[(i+1)%l.size()].p;
        surface_area=surface_area+dot(n,cross(p,q))/2;
        if (edge.kind.empty()) {
            upper.push_back(p+d);
            m.face({p,q,q+d,p+d});
            perimeter=perimeter+norm(q-p);
        } else {
            const P c=edge.c,u=p-c,v=q-c;
            const R y=dot(n,cross(u,v)),angle=atan2(y,dot(u,v)),r=norm(u);
            upper.push_back(arc(p+d,c+d));
            m.cylinder({edge,q,arc(q+d,c+d),p+d},c,n,r);
            surface_area=surface_area+(kw(r)*angle-y)/2;
            perimeter=perimeter+r*abs(angle);
        }
    }
    return upper;
}
void stretch(Model& m,const Loop& l,P n,R height,const std::vector<Loop>& holes={}) {
    R perimeter,surface_area;
    auto upper=side_wall(m,l,n,height,perimeter,surface_area);
    std::vector<Loop> low,high;
    for (auto& hole:holes) {
        low.push_back(times(hole));
        high.push_back(side_wall(m,hole,n,height,perimeter,surface_area));
    }
    m.face(times(l),low);
    m.face(upper,high);
    m.volume=surface_area*height;
    m.area=2*surface_area+perimeter*height;
}

bool cross_profile(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    const P a=ops.front().angle,b=a+ops.front().sizes,c=op(g.angle,1,b[1]);
    const R r=g.radius,t=o.d;
    if ((o.kind!="fillet" && o.kind!="chamfer") || !o.points.empty() ||
        !o.course.empty() || g.angle[1]>a[1] || g.angle[1]+g.length<b[1]) return false;
    auto edge=[&](P p){return chosen(o,op(p,1,a[1]),op(p,1,b[1]));};
    P left=op(a,1,b[1]),right=op(left,0,b[0]);
    Loop l;
    if (g.kind=="subtract" && o.edges.size()==2) {
        if (c[0]-r!=a[0] || c[0]+r!=b[0] || c[2]!=b[2] || c[2]-r<=a[2] ||
            !edge(c-r*axis(0)) || !edge(c+r*axis(0))) return false;
        // The arc centers lie at distance r+t from the center of the groove. For the chamfer the chord gives
        // the angle.
        const bool round=o.kind=="fillet";
        if (t>=(round?r:root(2)*r)) return false;
        R h=round?2*root(r*t):t;
        if (c[2]-h<=a[2]) return false;
        P p=c+P{r,0,-h},q=c+P{-r,0,-h},u=p-t*axis(0),v=q+t*axis(0);
        R x=round?r*(r-t)/(r+t):r-t*t/(2*r);
        R z=round?r*h/(r+t):root(kw(r)-kw(x));
        l={left,right,round?arc(p,u):LoopEdge(p),arc(c+P{x,0,-z},c),
           round?arc(c+P{-x,0,-z},v):LoopEdge(c+P{-x,0,-z}),q};
    } else if (g.kind=="add" && o.kind=="fillet" && o.edges.size()==4) {
        if (g.angle[1]!=a[1] || g.length!=b[1]-a[1] || c[2]<=a[2] || c[2]>=b[2] ||
            c[0]-r<a[0] || c[0]+r>b[0]) return false;
        l={left};
        for (int sense:{-1,1}) {
            R z=sense<0?a[2]:b[2],h=sense*(z-c[2]);
            if (h>=r) return false;
            R x=root(kw(r)-kw(h)),u=root(kw(r+t)-kw(h+t));
            if (c[0]-u<=a[0] || c[0]+u>=b[0] ||
                !edge(c+P{-x,0,z-c[2]}) || !edge(c+P{x,0,z-c[2]})) return false;
            P p=c+P{sense*u,0,sense*(h+t)},q=c+P{-sense*u,0,sense*(h+t)};
            l.push_back(arc(op(p,2,z),p));
            l.push_back(arc(c+(p-c)*r/(r+t),c));
            l.push_back(arc(c+(q-c)*r/(r+t),q));
            l.push_back(op(q,2,z));
            if (sense<0) { l.push_back(right); l.push_back(b); }
            else l.push_back(op(left,2,b[2]));
        }
    } else return false;
    stretch(m,l,-axis(1),b[1]-a[1]);
    return true;
}

// A half cylinder with all edges filleted is the sum of a sphere and a shortened prism on a circle segment. The
// two ends of the chord give two cylinder strips and four sphere corners.
bool hemisphere(const Ops& ops,Model& m) {
    const auto& g=ops[0];
    const auto& x=ops[1];
    const auto& o=ops[2];
    if (g.axis!=2 || x.kind!="intersect" || x.shape!="box" || o.kind!="fillet" ||
        o.edges.size()!=6 || !o.course.empty()) return false;
    const P c=g.angle,a=x.angle,b=a+x.sizes,X=axis(0),Y=axis(1),ZAxis=axis(2),high=g.length*ZAxis;
    const R r=g.radius,t=o.d;
    if (a[0]>c[0]-r || b[0]<c[0]+r || a[1]!=c[1] || b[1]<c[1]+r ||
        a[2]>c[2] || b[2]<c[2]+g.length || 2*t>=r || 2*t>=g.length) return false;
    for (auto p:{c,c+high}) if (!chosen(o,p-r*X,p+r*X) || !chosen(o,p-r*X,p+r*(X+Y))) return false;
    for (auto v:{X,-X}) if (!chosen(o,c+r*v,c+r*v+high)) return false;
    R s=r-t,h=g.length-2*t,l=root(kw(s)-kw(t)),angle=atan(l/t);
    R surface_area=s*s*angle-t*l,perimeter=2*(s*angle+l);
    m.volume=h*(surface_area+t*perimeter+pi()*t*t)+
        2*t*(surface_area+pi()*perimeter*t/4+2*pi()*t*t/3);
    m.area=h*(perimeter+2*pi()*t)+2*surface_area+pi()*perimeter*t+4*pi()*t*t;
    const P p=t*Y-l*X,q=t*Y+l*X,u=s*Y,d=t*ZAxis,f=h*ZAxis;
    Loop border={p-t*Y,arc(q-t*Y,q),arc(q*r/s,P{}),
                    arc(Y*r,P{}),arc(p*r/s,p)};
    auto from=c+d;
    for (std::size_t i=0;i<border.size();++i) {
        auto& e=border[i];
        P v=from+e.p,w=from+border[(i+1)%border.size()].p;
        if (i==0) m.face({v,w,w+f,v+f});
        else {
            P k=from+e.c;
            m.cylinder({arc(v,k),w,arc(w+f,k+f),v+f},k,ZAxis,i==1 || i==4?t:r);
        }
    }
    for (int sense:{-1,1}) {
        P middle=sense<0?from:from+f,end=middle+sense*d;
        auto loop=[&](Loop small_loop){return sense<0?times(small_loop):small_loop;};
        m.face(loop({end+p,arc(end+q,end),arc(end+u,end)}));
        m.cylinder(loop({middle+p-t*Y,arc(middle+q-t*Y,middle+q),end+q,
                          arc(end+p,middle+p)}),middle+p,X,t);
        for (int k:{0,1}) {
            P v=k?u:q,w=k?p:u;
            m.torus(loop({arc(middle+v*r/s,middle),arc(middle+w*r/s,middle+w),
                         arc(end+w,end),arc(end+v,middle+v)}),middle,ZAxis,s,t);
            P j=k?p:q,aa=k?j*r/s:j-t*Y,bb=k?j-t*Y:j*r/s;
            m.sphere(loop({arc(middle+aa,middle+j),arc(middle+bb,middle+j),
                       arc(end+j,middle+j)}),middle+j,t);
        }
    }
    return true;
}


// A rounded rectangle is fixed by the four arc centers. At a negative distance the circle has passed the axis
// and two shifted planes meet directly.
struct Chamber {
    Model& m;
    P a,b;                            // base plate
    P v,u;                            // rectangle of the arc centers
    R z,w,r;                          // start, end and original radius
    bool ridge=false,through=false;
    P angle(int i,R level) const {
        return {i%4==0 || i%4==3?u[0]:v[0],i%4<2?u[1]:v[1],level};
    }
    R area() const { return (u[0]-v[0])*(u[1]-v[1]); }
    R perimeter() const { return 2*(u[0]-v[0]+u[1]-v[1]); }
    R section(R t) const { return area()+perimeter()*t+(t>0?pi():R(4))*kw(t); }
    Loop loop(R t,R level) const {
        Loop l;
        for (int i=0;i<4;++i) {
            P c=angle(i,level);
            if (t>0) {
                l.push_back(arc(c+t*radius(i),c));
                l.push_back(c+t*radius(i+1));
            } else l.push_back(c+t*(radius(i)+radius(i+1)));
        }
        return l;
    }
    bool chosen_floor(const Op& o) const {
        if (o.edges.size()!=8) return false;
        for (int i=0;i<4;++i) {
            auto c=angle(i,z);
            if (!chosen(o,c+r*radius(i),c+r*radius(i+1)) ||
                !chosen(o,c+r*radius(i+1),angle(i+1,z)+r*radius(i+1))) return false;
        }
        return true;
    }
    bool chosen_sides(const Op& o) const {
        bool faces[8]={};
        for (auto& p:o.points) {
            if (p[2]<=z || p[2]>=w) return false;
            bool found=false;
            for (int i=0;i<4;++i) {
                auto c=angle(i,z),d=angle(i+1,z);
                auto n=radius(i+1),e=radius(i);
                if (dot(p-c,n)==r && dot(p-c,e)<0 && dot(p-d,e)>0)
                    found=faces[2*i]=true;
                if (dot(p-c,n)>0 && dot(p-c,e)>0 && on_lateral(p,c,r,z,w))
                    found=faces[2*i+1]=true;
            }
            if (!found) return false;
        }
        return std::all_of(faces,faces+8,[](bool k){return k;});
    }
    Loop directed(Loop l) const {return ridge?l:times(l);}
    void straight(R low,R high,R s,R t) const {
        const R h=high-low;
        if (s<=0) {
            auto l=loop(s,low),g=loop(s,high);
            for (int i=0;i<4;++i) {
                int j=(i+1)%4;
                m.face(directed({l[i].p,l[j].p,g[j].p,g[i].p}));
            }
            m.volume=m.volume-h*section(s);
            m.area=m.area+h*(perimeter()+8*s);
            return;
        }
        const int grow=sign(t-s);
        for (int i=0;i<4;++i) {
            auto p=angle(i,low),q=angle(i,high),n=radius(i),e=radius(i+1);
            m.face(directed({p+s*e,angle(i+1,low)+s*e,angle(i+1,high)+t*e,q+t*e}));
            auto l=directed({arc(p+s*n,p),p+s*e,arc(q+t*e,q),q+t*n});
            if (grow==0) m.cylinder(l,p,axis(2),s);
            else m.cone(l,p,grow*axis(2),s,atan(abs((t-s)/h)));
        }
        m.volume=m.volume+(ridge?1:-1)*h*(area()+perimeter()*(s+t)/2+pi()*(s*s+s*t+t*t)/3);
        m.area=m.area+root(kw(h)+kw(t-s))*(perimeter()+pi()*(s+t));
    }
    void floor_slab(R t) const {
        const int sense=ridge?-1:1;
        const R s=r-sense*t;
        block(m,a,b,{}, {times(ridge?loop(s,z):loop(r,w))});
        m.face(ridge?loop(r,w):loop(s,z));
        m.area=m.area+sense*(section(s)-section(r));
        straight(z+t,w,r,r);
        for (int i=0;i<4;++i) {
            P p=angle(i,z),q=angle(i,z+t),u0=angle(i+1,z),u1=angle(i+1,z+t);
            P n=radius(i),e=radius(i+1);
            m.cylinder(directed({p+s*e,arc(u0+s*e,u1+s*e),u1+r*e,arc(q+r*e,q+s*e)}),
                       q+s*e,n,t);
            Loop l;
            if (s>0) l.push_back(arc(p+s*n,p));
            l.push_back(arc(p+s*e,q+s*e));
            l.push_back(arc(q+r*e,q));
            l.push_back(arc(q+r*n,q+s*n));
            if (s>0) m.torus(directed(l),q,axis(2),s,t);
            else m.sphere(directed(l),q,t);
        }
        const R L=perimeter()+2*pi()*s;
        m.volume=m.volume-sense*t*(section(s)+sense*pi()*L*t/4+2*pi()*kw(t)/3);
        m.area=m.area+pi()*t*(L/2+sense*2*t);
    }
};


// A square boss on a plate with four filleted upright edges and a filleted foot: the rounded rectangle of the
// boss (four arc centers) and the floor fillet.
bool chamber(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    if (g.shape!="box" || g.kind!="add") return false;
    const P a=ops.front().angle,b=a+ops.front().sizes;
    P lower=g.angle,upper=g.angle+g.sizes;
    const R z=lower[2],w=upper[2];
    if (ops.size()!=4 || lower[2]!=b[2] || ops[2].kind!="fillet" ||
        ops[2].edges.size()!=4 || !ops[2].course.empty()) return false;
    const R r=ops[2].d;
    if (r<=0) return false;
    P v=lower+P{r,r,0},u=upper-P{r,r,0};
    for (int j:{0,1}) if (lower[j]<=a[j] || upper[j]>=b[j] || u[j]<=v[j]) return false;
    Chamber k{m,a,b,v,u,z,w,r,true,z==a[2]};
    for (int i=0;i<4;++i) {
        auto n=radius(i)+radius(i+1);
        if (!chosen(ops[2],k.angle(i,z)+r*n,k.angle(i,w)+r*n)) return false;
    }
    if (k.through) return false;
    if (o.kind=="fillet" && k.chosen_floor(o)) {
        if (!o.course.empty()) return false;
        if (o.d>=w-z || !past(a,b,u,r+o.d) || !past(a,b,v,r+o.d)) return false;
        k.floor_slab(o.d);
        return true;
    }
    return false;
}



// The same chamber wall with reversed sense serves as a filleted box. At t ≥ r the arc leaves the inner wall
// and the two straight sides intersect at the shifted corner.
bool rounded_box(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[1].kind!="fillet" || ops[1].edges.size()!=4 ||
        !ops[1].course.empty()) return false;
    const auto& g=ops[0];
    const auto& o=ops.back();
    const P a=g.angle,b=a+g.sizes;
    const R z=a[2],w=b[2],r=ops[1].d;
    if (2*r>=g.sizes[0] || 2*r>=g.sizes[1]) return false;
    const P v=a+P{r,r,0},u=b-P{r,r,0};
    Chamber k{m,a,b,v,u,z,w,r,true};
    for (int i=0;i<4;++i) {
        P d=r*(radius(i)+radius(i+1));
        if (!chosen(ops[1],k.angle(i,z)+d,k.angle(i,w)+d)) return false;
    }
    if (o.kind=="draft") {
        if (o.separation || o.direction[0]!=0 || o.direction[1]!=0 ||
            o.direction[2]==0 || !k.chosen_sides(o)) return false;
        R slope=-sign(o.direction[2])*tan(o.angle_degrees*pi()/180);
        R s=r+(z-o.neutral[2])*slope,t=r+(w-o.neutral[2])*slope;
        if (s<=0 || t<=0) return false;
        k.straight(z,w,s,t);
        m.face(times(k.loop(s,z)));
        m.face(k.loop(t,w));
        m.area=m.area+k.section(s)+k.section(t);
        return true;
    }
    if (o.kind!="shell" || o.side!="inside" || o.points.empty()) return false;
    for (auto p:o.points) {
        R rest;
        for (int j:{0,1}) rest=rest+kw(p[j]-std::clamp(p[j],v[j],u[j]));
        if (p[2]!=w || rest>=r*r) return false;
    }
    k.straight(z,w,r,r);
    m.face(times(k.loop(r,z)));
    m.area=m.area+2*k.section(r);
    const R d=o.d,s=r-d;
    if (z+d>=w || 2*d>=g.sizes[0] || 2*d>=g.sizes[1]) {
        m.face(k.loop(r,w));
        return true;
    }
    k.ridge=false;
    k.straight(z+d,w,s,s);
    m.face(k.loop(r,w),{times(k.loop(s,w))});
    m.face(k.loop(s,z+d));
    return true;
}

// Cross section of a block with parallel bores. Always start before the side with outward normal radius(i,k),
// material on the left.
Loop frame(P a,P b,int k) {
    return {op(a,(k+1)%3,b[(k+1)%3]),op(b,k,a[k]),op(a,(k+2)%3,b[(k+2)%3]),a};
}
struct Hole {
    P c;
    R r;
    // -1 is a full circle, 0..3 a cut with exactly one side face. Refuse touching contacts, vanished holes and
    // a cut at a corner.
    int slice(P a,P b,int k) const {
        int flank=-1;
        for (int i=0;i<4;++i) {
            R x=dot((i<2?b:a)-c,radius(i,k));
            if (x>r) continue;
            if (x<=-r || x==r || flank!=-1)
                throw Unsupported("bore touches or passes the boundary of the block");
            flank=i;
        }
        return flank;
    }
    // From one intersection line to the other along the outside of the opening. Via the farthest point both
    // arcs are shorter than π.
    void arc_pair(Loop& l,const P& begin,const P& normal) const {
        l.push_back(arc(begin,c));
        l.push_back(arc(c-r*normal,c));
    }
};

// Intersect the new surfaces with each other. An opening may end on a side or merge with another opening. The
// section itself determines both the sizes and the oriented loops for the output.
void drill_profile(Model& m,P a,P b,int k,std::vector<Hole> holes) {
    const P n=axis(k);
    auto ground=frame(a,b,k);
    std::array<Loop,4> inlet;
    std::vector<Loop> inner;
    const auto count=holes.size();
    std::vector<std::size_t> neighbor(count,count);
    for (std::size_t i=0;i<count;++i) {
        auto& g=holes[i];
        g.c[k]=a[k];
        for (std::size_t j=0;j<i;++j) {
            const auto& h=holes[j];
            const P d=g.c-h.c;
            R d2=dot(d,d);
            if (d2>kw(g.r+h.r)) continue;
            if (d2==kw(g.r+h.r) || d2<=kw(g.r-h.r) || neighbor[i]!=count || neighbor[j]!=count)
                throw Unsupported("touching contact, containment or multiply intersecting bores");
            neighbor[i]=j;
            neighbor[j]=i;
        }
    }
    for (std::size_t i=0;i<count;++i) {
        const auto& g=holes[i];
        int s=g.slice(a,b,k);
        if (s>=0) {
            auto& l=inlet[s];
            if (!l.empty() || neighbor[i]!=count)
                throw Unsupported("multiple cut at the block side");
            P u=radius(s,k);
            R x=dot(ground[s].p-g.c,u);
            P middle=g.c+x*u,arm=root(kw(g.r)-kw(x))*cross(n,u);
            g.arc_pair(l,middle-arm,u);
            l.emplace_back(middle+arm);
        } else if (neighbor[i]==count) {
            inner.push_back(times(circle(g.c,g.r,k)));
        } else if (i<neighbor[i]) {
            // The common chord is perpendicular to the center line. Use the same end points for both laterals.
            const auto& h=holes[neighbor[i]];
            P d=h.c-g.c,u=one(d);
            R d2=dot(d,d),t=(d2+kw(g.r)-kw(h.r))/(2*d2);
            P middle=g.c+t*d,arm=root(kw(g.r)-kw(t)*d2)*cross(n,u);
            auto& l=inner.emplace_back();
            g.arc_pair(l,middle-arm,u);
            h.arc_pair(l,middle+arm,-u);
        }
    }
    Loop outer;
    for (int i=0;i<4;++i) {
        outer.push_back(ground[i]);
        outer.insert(outer.end(),inlet[i].begin(),inlet[i].end());
    }
    stretch(m,outer,n,b[k]-a[k],inner);
}

// Determine the choices on the old boundary, also if the operation removes them. An offset follows the material
// normal, so for a bore wall toward the axis. The cutting length of the drill then no longer matters: both end
// faces bound the whole lateral.
bool modify_holes(const Ops& ops,Model& m,int k) {
    P a=ops.front().angle,b=a+ops.front().sizes;
    const auto& o=ops.back();
    std::vector<Hole> holes;
    bool open=false;
    for (std::size_t i=1;i+1<ops.size();++i) {
        const auto& g=ops[i];
        if (g.kind!="subtract" || g.shape!="cyl" || g.axis!=k ||
            g.angle[k]>a[k] || g.angle[k]+g.length<b[k]) return false;
        Hole hole{op(g.angle,k,a[k]),g.radius};
        for (auto& h:holes) {
            P d=h.c-hole.c;
            if (dot(d,d)<=kw(h.r+hole.r)) return false;
        }
        if (hole.slice(a,b,k)>=0) open=true;
        holes.push_back(hole);
    }
    std::array<bool,6> face{};
    std::vector<bool> wall(holes.size());
    for (auto& p:o.points) {
        int f=-1;
        for (int j=0;j<3;++j) {
            if (p[j]>a[j] && p[j]<b[j]) continue;
            if (f!=-1 || (p[j]!=a[j] && p[j]!=b[j])) return false;
            f=2*j+(p[j]==b[j]);
        }
        bool found=false;
        for (std::size_t j=0;j<holes.size();++j) {
            auto& g=holes[j];
            P d=op(p-g.c,k,0);
            R rest=dot(d,d)-kw(g.r);
            if (rest>0) continue;
            if (rest<0 || f!=-1 || o.kind=="move_faces" || found || wall[j]) return false;
            found=wall[j]=true;
        }
        if (!found) {
            if (f<0 || open || face[f] || o.kind=="delete_faces") return false;
            face[f]=true;
        }
    }
    for (int f=0;f<6;++f) if (face[f]) {
        int j=f/2;
        R& x=(f%2?b:a)[j];
        x=x+(o.kind=="move_faces"?o.shift[j]:(f%2?o.d:-o.d));
    }
    for (int j=0;j<3;++j) if (a[j]>=b[j]) return false;
    std::vector<Hole> over;
    for (std::size_t i=0;i<holes.size();++i) {
        auto g=holes[i];
        if (wall[i]) {
            if (o.kind=="delete_faces") continue;
            g.r=g.r-o.d;
            if (g.r<=0) return false;
        }
        over.push_back(g);
    }
    drill_profile(m,a,b,k,std::move(over));
    return true;
}

// In the meridian the edge joins a vertical wall and a horizontal opening or floor. Removing that transition
// puts both ends back on (r,z). Another edge keeps its profile.
bool modify_drill_edge(const Ops& ops,Model& m,int k) {
    const auto &g=ops[1],&edge=ops[2],&o=ops.back();
    if (g.kind!="subtract" || g.shape!="cyl" || o.kind!="delete_faces" ||
        (edge.kind!="fillet" && edge.kind!="chamfer") || edge.with_angle ||
        !edge.course.empty() || !edge.points.empty() || edge.d!=edge.d2) return false;
    const P a=ops.front().angle,b=a+ops.front().sizes,c=g.angle;
    const R r=g.radius,d=edge.d;
    R z[]={std::max(a[k],c[k]),std::min(b[k],c[k]+g.length)};
    const bool freeform[]={z[0]==a[k],z[1]==b[k]};
    if (!freeform[0] && !freeform[1]) return false;
    const Circuit hole{m,c,k};
    const P diagonal=r*(radius(0,k)+radius(1,k));
    bool on[2]{};
    std::size_t count=0;
    R width=r;
    for (int i:{0,1}) {
        P p=hole.center(z[i]);
        if (!chosen(edge,p-diagonal,p+diagonal)) continue;
        if (!freeform[i] && d>=r) return false;
        if (freeform[i]) width=r+d;
        on[i]=true;
        ++count;
    }
    if (count!=edge.edges.size() || z[1]-z[0]<=(on[0]+on[1])*d ||
        Hole{c,width}.slice(a,b,k)>=0) return false;
    for (auto& p:o.points) {
        int i=on[0] && p[k]<z[0]+d?0:1;
        R t=(i?-1:1)*(p[k]-z[i]);
        if (!on[i] || t<=0 || t>=d) return false;
        P v=op(p-c,k,0);
        R u=(freeform[i]?1:-1)*(norm(v)-r);
        if (u<=0 || u>=d) return false;
        if (edge.kind=="fillet" ? kw(d-t)+kw(d-u)!=kw(d) : t+u!=d) return false;
        on[i]=false;
    }
    auto ground=frame(a,b,k);
    R perimeter,surface_area,h=b[k]-a[k];
    auto cover=side_wall(m,ground,axis(k),h,perimeter,surface_area);
    m.volume=h*surface_area;
    m.area=2*surface_area+h*perimeter;
    for (int i:{0,1}) {
        R s=r;
        if (on[i]) {
            const int sense=freeform[i]?1:-1;
            s=r+sense*d;
            R w=z[i]+(i?-d:d);
            R r0=i?s:r,r1=i?r:s,z0=i?z[i]:w,z1=i?w:z[i];
            if (edge.kind=="fillet") hole.round(s,d,w,r0,z0,r1,z1,sense*pi()/2);
            else hole.straight(r0,z0,r1,z1);
        }
        Loop l=hole.ring(s,z[i]);
        if (i) l=times(l);
        Loop cap=i?cover:times(ground);
        if (freeform[i]) m.face(cap,{l});
        else { m.face(cap); m.face(l); }
        m.area=m.area+(freeform[i]?-1:1)*pi()*kw(s);
    }
    hole.straight(r,z[1]-(on[1]?d:R(0)),r,z[0]+(on[0]?d:R(0)));
    return true;
}

// A through slot with a round head. The straight walls touch the cylinder at the diameter. After removing the
// chain both neighbors lie on the same side face and the mouth becomes one segment.
bool close_slot(const Ops& ops,Model& m,int k) {
    const auto &g=ops[1].shape=="cyl"?ops[1]:ops[2],&f=ops[1].shape=="box"?ops[1]:ops[2];
    const auto& o=ops.back();
    if (g.shape!="cyl" || f.shape!="box" || g.kind!="subtract" || f.kind!="subtract" ||
        o.kind!="delete_faces" || o.points.size()!=3) return false;
    const P a=ops.front().angle,b=a+ops.front().sizes,c=g.angle,v=f.angle,w=v+f.sizes;
    R r=g.radius;
    if (v[k]>a[k] || w[k]<b[k] || c[k]>a[k] || c[k]+g.length<b[k] ||
        Hole{c,r}.slice(a,b,k)>=0) return false;
    for (int i=0;i<4;++i) {
        P u=radius(i,k),t=radius(i+1,k);
        R mouth=dot((i<2?b:a)-c,u);
        int j=(k+2-i%2)%3;
        if (dot((i<2?v:w)-c,u)!=0 || dot((i<2?w:v)-c,u)<mouth ||
            v[j]!=c[j]-r || w[j]!=c[j]+r) continue;
        bool seen[3]{};
        for (auto& p:o.points) {
            if (p[k]<=a[k] || p[k]>=b[k]) return false;
            R x=dot(p-c,u),y=dot(p-c,t);
            if (x<0 && kw(x)+kw(y)==kw(r)) seen[0]=true;
            else if (x>0 && x<mouth && abs(y)==r) seen[y>0?1:2]=true;
            else return false;
        }
        if (!seen[0] || !seen[1] || !seen[2]) return false;
        block(m,a,b);
        return true;
    }
    return false;
}

} // namespace

bool edit_bore9(const Ops& ops,Model& m) {
    if (ops.front().shape!="box" || ops.size()<3) return false;
    const int k=ops[1].shape=="cyl"?ops[1].axis:ops[2].axis;
    if (k<0) return false;
    if (ops.size()==4 && (ops[1].shape=="box" || ops[2].shape=="box")) return close_slot(ops,m,k);
    if (ops.size()==4 && ops[2].shape.empty()) return modify_drill_edge(ops,m,k);
    return modify_holes(ops,m,k);
}

bool bore9(const Ops& ops,Model& m) {
    if (ops.size()<2) return false;
    for (auto& g:ops) if (g.rotate) return false;
    if (ops.front().shape=="torus" && ops.size()==2) return half_ring(ops,m);
    if (ops.size()<3) return false;
    if (ops.front().shape=="cyl" && ops.size()==3) return half_tube(ops,m) || hemisphere(ops,m);
    if (ops.front().shape!="box") return false;
    if (grow(ops,m) || plate(ops,m) || chamber(ops,m) || rounded_box(ops,m)) return true;
    if (ops.size()!=3 || ops[1].shape!="cyl") return false;
    if (ops[1].axis==0) return transverse(ops,m);
    if (ops[1].axis==1) return cross_profile(ops,m);
    if (ops[1].axis!=2) return false;
    return cavity(ops,m) || vertical_lateral(ops,m);
}

// Determine all cutting faces of a rectangular cutter on a round shaft. If only the heads and the original
// laterals remain, their new intersection circles are fixed, also for a flat on a cone.
bool edit_axis9(const Ops& ops,Model& m) {
    if (ops.size()!=3 && ops.size()!=4) return false;
    for (auto& o:ops) if (o.rotate) return false;
    const auto &g=ops.front(),&f=ops[ops.size()-2],&o=ops.back();
    if (g.kind!="base" || (g.shape!="cyl" && g.shape!="cone") || g.axis<0 ||
        f.shape!="box" || (f.kind!="subtract" && f.kind!="intersect") ||
        o.kind!="delete_faces" || o.points.empty()) return false;
    const int k=g.axis,x=(k+1)%3,y=(k+2)%3;
    const P c=g.angle,a=f.angle-c,b=a+f.sizes;
    const R h=g.length,r=g.radius,s=g.end_radius,small=std::min(r,s),large=std::max(r,s);
    R hole=0;
    if (ops.size()==4) {
        const auto& d=ops[1];
        if (d.kind!="subtract" || d.shape!="cyl" || d.axis!=k ||
            d.angle[x]!=c[x] || d.angle[y]!=c[y] || d.angle[k]>c[k] ||
            d.angle[k]+d.length<c[k]+h) return false;
        hole=d.radius;
    }
    if (hole>=small || a[k]>=h || b[k]<=0) return false;

    // Prove that every surface keeps a piece and every cut face is connected. An outer cut stays outside the
    // bore. From inside one end lies entirely in the bore and the other entirely in the material. So every
    // strip connects to that last end, also on an intermediate end face of the cutter.
    auto farthest=[&](int i){return std::max(kw(a[i]),kw(b[i]));};
    if (f.kind=="intersect") {
        if (a[k]>0 || b[k]<h || farthest(x)+farthest(y)<=kw(large)) return false;
        for (int i:{x,y}) if (a[i]>=-hole || b[i]<=hole) return false;
    } else {
        bool open=false;
        for (int i:{x,y}) for (int t:{-1,1}) {
            const R u=t>0?a[i]:-b[i],v=t>0?b[i]:-a[i],w=farthest(i==x?y:x);
            if ((u>hole && v>=large) ||
                (kw(u)+w<kw(hole) && v>hole && kw(v)+w<kw(small))) open=true;
        }
        if (!open) return false;
    }

    // The radial distances on a rectangle fill an interval. The outer radius is affine in the height. Positive
    // area requires strict overlap with the open disk or ring at that height.
    auto outer=[&](R z){return r+(s-r)*z/h;};
    std::size_t count=0;
    for (int i=0;i<3;++i) for (auto level:{a[i],b[i]}) {
        if (i==k && (level<=0 || level>=h)) continue;
        const P p=op(a,i,level),q=op(b,i,level);
        auto is_closed=[&](int j){return kw(std::clamp(R(0),p[j],q[j]));};
        auto far=[&](int j){return std::max(kw(p[j]),kw(q[j]));};
        const R lim=std::max(outer(std::max(R(0),p[k])),outer(std::min(h,q[k])));
        if (is_closed(x)+is_closed(y)>=kw(lim) || far(x)+far(y)<=kw(hole)) continue;
        const int j=(i+1)%3,l=(i+2)%3;
        auto on_it=[&](const P& point) {
            P v=point-c;
            if (v[i]!=level || v[j]<=p[j] || v[j]>=q[j] || v[l]<=p[l] || v[l]>=q[l] ||
                v[k]<=0 || v[k]>=h) return false;
            R d=kw(v[x])+kw(v[y]);
            return (hole==0 || d>kw(hole)) && d<kw(outer(v[k]));
        };
        if (std::count_if(o.points.begin(),o.points.end(),on_it)!=1) return false;
        ++count;
    }
    if (count!=o.points.size()) return false;

    const Circuit axis_wall{m,c,k};
    const R z=c[k],w=z+h;
    axis_wall.straight(r,z,s,w);
    std::vector<Loop> lower,upper;
    if (hole>0) {
        axis_wall.straight(hole,w,hole,z);
        lower.push_back(axis_wall.ring(hole,z));
        upper.push_back(times(axis_wall.ring(hole,w)));
    }
    m.face(times(axis_wall.ring(r,z)),lower);
    m.face(axis_wall.ring(s,w),upper);
    m.area=m.area+pi()*(kw(r)+kw(s)-2*kw(hole));
    return true;
}

} // namespace wkern::feat
