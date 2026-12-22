// Radial order of the surfaces around an edge (bundle), also with a rotated placement.
#include "solids/bundle.h"
#include "solids/rotated_blocks.h"
#include "solids/influence.h"
#include "solids/radical.h"
#include <algorithm>

namespace wkern::freeform::boundary {
namespace {
using Q=algebra::Fraction;
using R=Radical;
struct Radius {
    Id d;
    R x,y;
    Q k;
    int sense;
    bool second() const { return y.sign()<0 || (!y.sign() && x.sign()<0); }
};
int compare_angle(const Radius& a,const Radius& b) {
    if (a.second()!=b.second()) return a.second()?1:-1;
    if (int z=(a.y*b.x-a.x*b.y).sign()) return z;
    return compare(a.k,b.k);
}

struct SurfacePart {
    Id i;
    int axis,sense;
    bool face;
    Q level,r,slope;
    std::array<Q,3> p;
    bool sphere=false;
};
SurfacePart read(const Model& m,Id i,const Operation& b) {
    auto j=i;
    while (j && m.d[j-1].op==m.d[i].op) --j;
    auto f=b.fine.get();
    SurfacePart d{i,0,1,m.d[i].shape==Shape::box};
    for (int k=0;k<3;++k) d.p[k]=f?Q(f->corner[k],f->denominator):Q(b.corner[k]);
    if (b.shape==Shape::box) {
        d.axis=(i-j)/2;
        d.sense=(i-j)%2 ? 1:-1;
        d.level=d.p[d.axis];
        if (d.sense==1) d.level=d.level+(f?Q(f->sizes[d.axis],f->denominator):Q(b.sizes[d.axis]));
    } else if (b.shape==Shape::sphere) {
        d.sphere=true;
        d.r=f?Q(f->radius,f->denominator):Q(b.radius);
    } else {
        if (b.shape!=Shape::cyl && b.shape!=Shape::cone)
            throw Unsupported("unknown surface in bundle");
        int a=-1;
        for (int k=0;k<3;++k) {
            int z=f?f->direction[k].sign():(b.direction[k]>0)-(b.direction[k]<0);
            if (!z) continue;
            if (a!=-1) throw Unsupported("slanted axis at a coincident intersection arc");
            a=k; d.sense=z;
        }
        if (a==-1) throw Unsupported("zero direction in bundle");
        d.axis=a;
        Q h=f?Q(f->length,f->denominator):Q(b.length);
        d.r=f?Q(f->radius,f->denominator):Q(b.radius);
        if (d.face) {
            bool end=(i-j==2)==bool(d.r.sign());
            d.level=d.p[a]+(end?h*d.sense:Q{});
            if (!end) d.sense=-d.sense;
        } else if (b.shape==Shape::cone) {
            auto r=f?Q(f->end_radius,f->denominator):Q(b.end_radius);
            d.slope=(r-d.r)*d.sense/h;
        }
    }
    return d;
}

// An own placement is also possible if the axis stays a coordinate axis after the transformation. The integer
// grid bounds must coincide.
void place(SurfacePart& d,const Operation& b) {
    auto mat=motion(*b.rotation,b.unit,200);
    auto exact=[](const G& x) {
        if (compare(x.low,x.high)) throw Unsupported("undecided placement of bundle");
        return Q(x.low,x.denominator);
    };
    auto p=d.p;
    int axis0=d.axis,axis1=-1;
    if (d.face) p[axis0]=d.level;
    for (int j=0;j<3;++j) {
        d.p[j]=exact(mat[4*j+3]);
        for (int i=0;i<3;++i) d.p[j]=d.p[j]+exact(mat[4*j+i])*p[i];
        if (d.sphere) continue;
        auto z=exact(mat[4*j+axis0]);
        if (!z.sign()) continue;
        if (axis1>=0 || compare(z,z.sign())) throw Unsupported("slanted bundle axis");
        axis1=j;
        d.slope=d.slope*z;
        d.sense*=z.sign();
    }
    if (!d.sphere) {
        if (axis1<0) throw Unsupported("no bundle axis");
        d.axis=axis1;
        if (d.face) d.level=d.p[axis1];
    }
}
}

Q decimal(const std::string& s) {
    auto p=s.find_first_of("eE");
    auto digits=s.substr(0,p);
    std::int64_t e=p==s.npos ? 0:std::stoi(s.substr(p+1));
    if ((p=digits.find('.'))!=s.npos) {
        e-=std::int64_t(digits.size()-p-1);
        digits.erase(p,1);
    }
    if (e<-500 || e>500) throw Unsupported("scale of the rotation");
    if (e>=0) return BigInt::read(digits.append(std::size_t(e),'0'));
    return {BigInt::read(digits),BigInt::read("1"+std::string(std::size_t(-e),'0'))};
}

// An unrotated surface that the rotation maps onto itself: a plane perpendicular to the rotation axis, or a
// cylinder, cone or sphere on the rotation axis. Without translation its coordinates in the rotated frame are
// the same.
bool invariant(const SurfacePart& d,const Placement& rotate,Coord unit) {
    if (rotate.inner) return false;
    auto& t=rotate.numbers;
    int k=-1;
    for (int j=0;j<3;++j) if (decimal(t[j]).sign()) {
        if (k>=0) return false;
        k=j;
    }
    if (k<0) return false;
    for (int j=7;j<10;++j) if (decimal(t[j]).sign()) return false;
    const Q mm=Q(BigInt(unit))*Q(1000);
    auto on_axis=[&]{
        for (int j=0;j<3;++j) if (j!=k && compare(d.p[j],decimal(t[4+j])*mm)) return false;
        return true;
    };
    if (d.sphere) return on_axis();
    if (d.face) return d.axis==k;
    return d.axis==k && on_axis();
}

// Use the normal section plane of the edge. The positive half branch (-ny,nx) has the negative region on the
// left. A circle bends there with +1/r, on the opposite branch with -1/r. After merging equal surfaces this
// determines the full order of lines and circles.
std::optional<std::vector<Sector>> bundle(const Model& m,const std::vector<Operation>& ops,bool local,
                          std::pmr::vector<int>& sign,Id a,Id c,const Branch& t,S x,const V& p) {
    // A surface with an uncertain sign can only yield an edge if the whole expression depends on at least two
    // of the signs involved. Check all combinations, including the geometrically unreachable ones.
    std::vector<Id> incident;
    for (Id i=0;i<m.d.size();++i)
        if (m.source[i]==i && (i==a || i==c || !sign[i])) incident.push_back(i);
    const std::vector<Sector> empty;
    if (incident.size()<=10) {
        std::vector<bool> cells(std::size_t(1)<<incident.size());
        unsigned relevant=0;
        for (unsigned j=0;j<cells.size();++j) {
            for (unsigned k=0;k<incident.size();++k) sign[incident[k]]=(j>>k)&1 ? 1:-1;
            cells[j]=m.material(sign,none,0,none,0);
            for (unsigned bit=1;bit<=j;bit*=2)
                if ((j&bit) && cells[j]!=cells[j-bit]) relevant|=bit;
        }
        if (!(relevant&(relevant-1))) return empty;
        // The infinite surface of a far-away object can also pass through the whole arc. If the expression does
        // not depend on that sign, that surface may not own the arc.
        unsigned count=0;
        for (unsigned k=0;k<incident.size();++k) {
            bool active=(relevant&(1u<<k))!=0;
            sign[incident[k]]=active?0:-1;
            count+=active;
        }
        if (sign[a] || sign[c]) return empty;
        if (count==2) return std::nullopt;
    } else {
        sign[a]=sign[c]=0;
        auto active=influence(m,sign);
        if (!active[a] || !active[c]) return empty;
        unsigned count=0;
        for (auto i:incident) {
            if (active[i]) ++count;
            else sign[i]=-1;
        }
        if (count==2) return std::nullopt;
    }
    // Common frame: if all rotated surfaces have the same placement and the rotation maps the others onto
    // themselves, the bundle decides exactly in the local frame. Only the direction of the edge then needs the
    // rotation (with intervals).
    const Operation* frame=nullptr;
    if (!local) {
        bool can=true;
        for (Id i=0;i<m.d.size() && can;++i) if (m.source[i]==i && (i==a || i==c || !sign[i])) {
            auto& b=ops[m.d[i].op];
            if (!b.rotation) continue;
            if (!frame) frame=&b;
            else can=*b.rotation==*frame->rotation && b.unit==frame->unit;
        }
        for (Id i=0;i<m.d.size() && can && frame;++i) if (m.source[i]==i && (i==a || i==c || !sign[i])) {
            auto& b=ops[m.d[i].op];
            can=b.rotation || (b.unit==frame->unit && invariant(read(m,i,b),*frame->rotation,b.unit));
        }
        if (!can) frame=nullptr;
    }
    std::array<S,9> rot;
    if (frame) {
        auto mat=motion(*frame->rotation,frame->unit,200);
        for (int j=0;j<3;++j) for (int k=0;k<3;++k) rot[3*j+k]=from(mat[4*j+k]);
    }
    auto world=[&](const V& v) {
        V w;
        for (int j=0;j<3;++j) w[j]=rot[3*j]*v[0]+rot[3*j+1]*v[1]+rot[3*j+2]*v[2];
        return w;
    };
    auto local_frame=[&](const V& v) {
        if (!frame) return v;
        V w;
        for (int k=0;k<3;++k) w[k]=rot[k]*v[0]+rot[3+k]*v[1]+rot[6+k]*v[2];
        return w;
    };
    std::vector<SurfacePart> faces,laterals;
    for (Id i=0;i<m.d.size();++i) if (m.source[i]==i && (i==a || i==c || !sign[i])) {
        auto& b=ops[m.d[i].op];
        auto d=read(m,i,b);
        if (!local && b.rotation && !frame) place(d,b);
        (d.face?faces:laterals).push_back(std::move(d));
    }
    std::vector<Radius> row;
    auto append=[&](Id i,R nx,R ny,Q k=0) {
        row.push_back({i,-ny,nx,k,1});
        row.push_back({i,ny,-nx,-k,-1});
    };
    V normal;
    if (t.chart.line && faces.size()==2 && faces[0].axis!=faces[1].axis) {
        // The two faces give the canonical parameter, also when one of them disappears completely after
        // classification.
        auto& u=faces[0]; auto& v=faces[1];
        const int axis_line=3-u.axis-v.axis;
        for (auto& d:laterals) {
            if (d.sphere || d.axis!=axis_line || d.slope.sign()) throw Unsupported("unproven shared ruling");
            Q dx=u.level-d.p[u.axis],dy=v.level-d.p[v.axis];
            if (compare(dx*dx+dy*dy,d.r*d.r)) throw Unsupported("undecided position on ruling");
            append(d.i,dx,dy,Q(1)/d.r);
        }
        if (a!=v.i || c!=u.i) return empty;
        append(u.i,u.sense,0); append(v.i,0,v.sense);
        normal=cross(axis(u.axis),axis(v.axis));
    } else if (t.chart.line && faces.size()<=1 && laterals.size()>=2) {
        // The common ruling projects onto an intersection point of two circles. Use the radical axis and
        // determine the sign of the perpendicular offset from the enclosed branch.
        auto& u=laterals[0]; auto& v=laterals[1];
        int i=(u.axis+1)%3,j=(u.axis+2)%3;
        for (auto& d:laterals) if (d.sphere || d.axis!=u.axis || d.slope.sign())
            throw Unsupported("different axes on line bundle");
        Q dx=v.p[i]-u.p[i],dy=v.p[j]-u.p[j],l=dx*dx+dy*dy;
        if (!l.sign()) throw Unsupported("concentric line bundle");
        Q f=(l+u.r*u.r-v.r*v.r)/(2*l),q=u.r*u.r/l-f*f;
        if (q.sign()<0) throw Unsupported("no shared ruling");
        R h;
        if (q.sign()) {
            auto z=local_frame(p-m.d[u.i].p);
            auto get=[](const Q& w){return from(algebra::volume::bounds(w));};
            int s=(get(dx)*z[j]-get(dy)*z[i]).sign();
            if (!s) throw Unsupported("undecided branch of line bundle");
            h=R::root(q)*s;
        }
        R x0=R(u.p[i]+f*dx)-h*dy,y0=R(u.p[j]+f*dy)+h*dx;
        Id owner=none,other=none;
        for (auto& d:laterals) {
            R x1=x0-d.p[i],y1=y0-d.p[j];
            if (compare(x1*x1+y1*y1,R(d.r*d.r)))
                throw Unsupported("unproven line bundle");
            append(d.i,x1,y1,Q(1)/d.r);
            auto& e=m.d[d.i];
            auto z=in(p-e.p,e.w);
            // Only one active chart may issue the arc. The end caps clip it at every change of owner.
            if (z.sign()==1 && (e.h-z).sign()==1) {
                other=owner;
                owner=d.i;
            }
        }
        if (!faces.empty()) {
            auto& d=faces[0];
            if (d.axis==u.axis || compare(d.axis==i?x0:y0,R(d.level)))
                throw Unsupported("face outside line bundle");
            append(d.i,d.axis==i?d.sense:0,d.axis==j?d.sense:0);
        }
        if (other==none) {
            if (owner==none || faces.empty()) return empty;
            other=faces[0].i;
        }
        if (m.d[owner].shape==Shape::cone && m.d[other].shape==Shape::cyl)
            std::swap(owner,other);
        if (a!=owner || c!=other) return empty;
        normal=axis(u.axis);
    } else if (!t.chart.line && faces.size()==1 && laterals.size()>=2) {
        // In (rho,z) cylinder and cone are straight. The sphere gives a circle with its own signed curvature.
        auto& v=faces[0]; auto& u=laterals[0];
        auto radius2=[&](const SurfacePart& d) {
            auto z=v.level-d.p[v.axis],r=d.r+d.slope*z;
            if (!d.sphere && (v.axis!=d.axis || r.sign()<=0))
                throw Unsupported("unproven meridian in circle bundle");
            return d.sphere ? r*r-z*z:r*r;
        };
        auto r2=radius2(u);
        if (r2.sign()<=0) throw Unsupported("no bundle circle");
        for (auto& d:laterals) {
            if (compare(r2,radius2(d)))
                throw Unsupported("unproven shared end circle");
            for (int k=0;k<3;++k) if (k!=v.axis && compare(d.p[k],u.p[k]))
                throw Unsupported("different centers in circle bundle");
            if (d.sphere) append(d.i,R::root(r2),v.level-d.p[v.axis],Q(1)/d.r);
            else append(d.i,1,-d.slope);
        }
        if (a!=u.i || c!=v.i) return empty;
        append(v.i,0,v.sense);
        normal=cross(local_frame(p-m.d[a].p),axis(v.axis));
    } else throw Unsupported("unproven multiple intersection arc");

    V step;
    for (int k=0;k<3;++k) step[k]=t.chart.p[k].off(x)-p[k]*t.chart.d.off(x);
    if (frame) normal=world(normal);
    int ori=in(step,normal).sign();
    if (!ori) throw Unsupported("undecided direction of bundle");
    std::stable_sort(row.begin(),row.end(),[](auto& l,auto& r){ return compare_angle(l,r)<0; });
    for (std::size_t j=1;j<row.size();++j)
        if (!compare_angle(row[j-1],row[j])) throw Unsupported("equal signed curvature in bundle");
    for (auto& s:row) sign[s.d]=-s.sense;
    auto material=[&]{ return m.material(sign,none,0,none,0); };
    bool prior=material();
    std::vector<std::pair<Id,int>> transition;
    for (auto& s:row) {
        sign[s.d]=-s.sense;
        bool t_now=material();
        if (t_now!=prior) transition.emplace_back(s.d,t_now?s.sense:-s.sense);
        prior=t_now;
    }
    std::vector<Sector> out;
    for (std::size_t j=prior?1:0;j<transition.size();j+=2) {
        auto begin=transition[j],end=transition[(j+1)%transition.size()];
        if (begin.first!=end.first)
            out.push_back({end.first,begin.first,end.second,begin.second,ori});
    }
    return out;
}
}
