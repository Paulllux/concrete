// Ring torus cut by a skew plane through the center: exact B-rep, volume and mesh.
#include "solids/ring_section.h"
#include "solids/rotated_blocks.h"
#include "core/mesh_settings.h"
#include "solids/cut_chart.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using boundary::S;

S difference(const RingSection& s) {
    S h=s.R*s.sine;
    return (s.r-h)*(s.r+h);
}

// The bounding sphere of radius R+r excludes the five other box sides. The top face z=0 rotates about y. Use
// the decimal angle with proven bounds. Close to the double touch binary64 can swap the side.
bool recognize(const Operation& t,const Operation& tray,RingSection& s) {
    if (t.shape!=Shape::torus || t.corner!=Point{} || t.rotation || t.axis_placement || t.fine ||
        t.radius<=t.end_radius || t.end_radius<=0 ||
        compare(BigInt(t.angles[1])-t.angles[0],360000) ||
        tray.shape!=Shape::box || !tray.rotation || tray.axis_placement || tray.fine ||
        t.unit<=0 || tray.unit!=t.unit) return false;
    auto size=BigInt(t.radius)+t.end_radius;
    for (int i=0;i<3;++i) {
        auto l=BigInt(tray.corner[i]),h=l+tray.sizes[i];
        if (compare(l,-size)>=0 || (i==2 ? h.sign()!=0 : compare(h,size)<=0)) return false;
    }
    auto m=motion(*tray.rotation,t.unit,224);
    for (int j:{1,3,4,6,7,9,11}) if (m[j].low.sign() || m[j].high.sign()) return false;
    if (compare(m[5].low,m[5].denominator) || compare(m[5].high,m[5].denominator)) return false;
    s.placement=*tray.rotation;
    s.R=boundary::number(s.large=t.radius);
    s.r=boundary::number(s.small=t.end_radius);
    s.cosine=boundary::from(m[0]);
    s.sine=boundary::from(m[8]);
    return s.cosine.sign()==1 && s.sine.sign()==1 && difference(s).sign()==1;
}

// In the plane basis the torus equation at a polar angle with cosine u and radius t is (t²-(R²-r²))² = 4 t²
// (r²-R² sin²(alpha) u²). The right-hand side is strictly positive for t>0, also for u=±1. So the two positive
// solutions differ everywhere. Clip both loops at the four axes. The face runs counterclockwise outside,
// clockwise inside.
void limit(BRep& b,RingSection& s) {
    b.shells.push_back({{0,1}});
    for (Id j=0;j<2;++j) {
        Surface d{-1,0};
        d.definition=j;
        b.faces.push_back({d,1,0,{2*j,2*j+1}});
    }
    b.loops={{1,0},{9,0},{0,1},{8,1}};
    constexpr int u[]={1,0,-1,0},v[]={0,1,0,-1};
    for (Id j=0;j<8;++j) {
        const Id k=j/4,a=4*k+(j+(k?3:1))%4,c=4*k+(j+(k?1:3))%4;
        s.knots[j]={u[j%4],v[j%4],k?-1:1};
        b.edges.push_back({j,a,2*j,2*j+1,{-1}});
        b.half_edges.push_back({j,2*a,2*j+1,2+k,j});
        b.half_edges.push_back({a,2*c+1,2*j,k,j});
    }
}

// At fixed azimuth the section of the material is a truncated meridian disk. The two ends of the circular arc
// are also the bounds of the planar strip. The small radicand near the x axis is computed as a sum of two
// positive contributions.
Mesh ring_mesh(const BRep& b) {
    const auto& g=*b.freeform;
    const auto& s=*g.ring_section;
    const double R=s.R.h,r=s.r.h,c=s.cosine.h,h=s.sine.h;
    const double q=difference(s).h,delta=(R-r)*(R+r),pi=pi_d;
    auto count=[&](double size,double low,double high) {
        return Id(std::clamp(std::ceil(pi*std::sqrt(size/(1600.*g.unit))*.25),low,high))*4;
    };
    const Id n=count(R+r,detail::mesh_minimum(16.,32.),128);
    const Id m=count(r,detail::mesh_minimum(8.,16.),64);
    Mesh mesh;
    std::vector<Id> begin;
    for (Id j=0;j<n;++j) {
        begin.push_back(Id(mesh.samples.size()));
        double x=dmath::cos(2*pi*j/n),y=dmath::sin(2*pi*j/n);
        if (j%(n/2)==0) y=0;
        if (j%(n/2)==n/4) x=0;
        const double t=h*x,a2=c*c+t*t,a=std::sqrt(a2);
        const double d=std::sqrt(q+delta*(h*y)*(h*y)),angle=dmath::atan2(d,-R*t);
        // The closing chord lies in the cap. One intermediate sample is still needed to give the meridian and
        // the cap their own triangulation.
        Id k=std::max(Id(2),Id(std::ceil(m*angle/pi)));
        for (Id i=0;i<=k;++i) {
            double rho,z;
            if (i==0 || i==k) {
                double f=i ? (R*c+d)/a2:delta/(R*c+d);
                rho=c*f; z=t*f;
            } else {
                double w=(2.*i/k-1)*angle;
                rho=R+(r/a)*(c*dmath::sin(w)+t*dmath::cos(w));
                z=(r/a)*(t*dmath::sin(w)-c*dmath::cos(w));
            }
            mesh.samples.push_back({x*rho,y*rho,z});
        }
    }
    begin.push_back(Id(mesh.samples.size()));
    for (Id j=0;j<n;++j) {
        Id l=begin[j],a=begin[j+1]-1-l,k=(j+1)%n,u=begin[k],d=begin[k+1]-1-u;
        Id i=0,v=0;
        while (i<a || v<d) {
            if ((2*i+1)*d < (2*v+1)*a) {
                mesh.triangles.push_back({l+i,u+v,l+i+1});
                ++i;
            } else {
                mesh.triangles.push_back({l+i,u+v,u+v+1});
                ++v;
            }
        }
        mesh.triangles.push_back({l+a,u+d,u});
        mesh.triangles.push_back({l+a,u,l});
    }
    return mesh;
}
}

std::optional<BRep> ring_section(const std::vector<Operation>& ops) {
    if (ops.size()!=2 || ops[0].kind!=OpKind::base ||
        (ops[1].kind!=OpKind::cut && ops[1].kind!=OpKind::section)) return {};
    auto i=ops[0].shape==Shape::torus?0:1;
    auto s=std::make_shared<RingSection>();
    if (!recognize(ops[i],ops[1-i],*s)) return {};
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    g.unit=ops[i].unit;
    limit(b,*s);
    g.ring_section=s;
    g.mesh=ring_mesh;
    // Point reflection in the origin swaps the two halves.
    g.compute=[s](std::size_t bits) { return algebra::volume::torus(s->large,s->small,bits)/2; };
    return b;
}

std::size_t ring_nodes(const BRep& b) { return b.freeform->ring_section->knots.size(); }

std::string check_ring_section(const BRep& b) {
    const auto& s=*b.freeform->ring_section;
    if (s.large<=s.small || s.small<=0 || difference(s).sign()!=1 ||
        s.cosine.sign()!=1 || s.sine.sign()!=1) return "undecided branch of ring section";
    if (b.shells.size()!=1 || b.shells[0].cavity || b.shells[0].faces!=std::vector<Id>{0,1} ||
        b.faces.size()!=2 || b.loops.size()!=4 || b.half_edges.size()!=16 || b.edges.size()!=8)
        return "incomplete ring section";
    std::array<bool,16> seen{};
    for (Id f=0;f<2;++f) {
        const auto& v=b.faces[f];
        if (v.shell || v.sense!=1 || v.surface.definition!=f || v.loops.size()!=2)
            return "invalid face of ring section";
        for (Id k=0;k<2;++k) {
            const Id l=v.loops[k];
            if (l>=4 || b.loops[l].face!=f) return "unknown loop of ring section";
            Id h=b.loops[l].begin;
            for (int j=0;j<4;++j) {
                if (h>=16 || seen[h]) return "interrupted loop of ring section";
                seen[h]=true;
                const auto& t=b.half_edges[h];
                if (t.loop!=l || t.begin>=8 || t.edge>=8 || t.opposite>=16 || t.next>=16)
                    return "unknown half-edge of ring section";
                const auto& e=b.edges[t.edge];
                const auto& o=b.half_edges[t.opposite];
                if (o.opposite!=h || o.edge!=t.edge || o.begin>=8 ||
                    o.begin!=b.half_edges[t.next].begin || (f?e.forward:e.back)!=h ||
                    (f?e.a:e.b)!=t.begin || (f?e.b:e.a)!=o.begin) return "open ring section";
                const auto& a=s.knots[t.begin];
                const auto& c=s.knots[o.begin];
                int branch=k?-1:1,sense=f?branch:-branch;
                if (a.branch!=branch || c.branch!=branch || a.u*a.u+a.v*a.v!=1 ||
                    c.u!=-sense*a.v || c.v!=sense*a.u) return "wrong branch order of ring section";
                h=t.next;
            }
            if (h!=b.loops[l].begin) return "wrong circuit of ring section";
        }
    }
    return {};
}
}
