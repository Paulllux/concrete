// A ring sector screwed about its own axis. The body is the ring r0 <= r <= r1 over a region in the chart (angle, height), and the
// screw shifts that rectangle along a straight line: the region is the hexagon that the shifted rectangle covers, modulo a full turn.
// Its width at one height grows from the angle of the sector to a largest value w + min(T, H / h) and shrinks again. Where that value
// reaches a full turn (decided exactly from the numbers given) the hexagon meets itself and the section there is the whole ring; what
// remains at either end is a gap between a radial plane and a helicoid that closes linearly.
#include "sweep/sweep_body.h"
#include "sweep/swept_axis_shape.h"
#include "exact/orientation.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
void free_sector(Shell& m,const Motion& b,const Json& tool) {
    const double r[2]={tool[1][0].num(),tool[1][1].num()},z[2]={tool[2][0].num(),tool[2][1].num()},a[2]={tool[3][0].num(),tool[3][1].num()};
    if (!(r[0]>0 && r[1]>r[0] && z[1]>z[0] && a[1]>a[0] && a[1]-a[0]<=360))
        refuse("screw: ring sector with an inner radius, a height and an angle of at most a full turn expected");
    const auto s=dv::system(b.p,b.axis);
    const double turn=2*PI,h=b.pitch/turn,H=z[1]-z[0],w=(a[1]-a[0])*PI/180,T=b.until-b.from;
    // The largest width against a full turn: T + w and H / h + w, both in degrees.
    const auto k=exact::detail::integer<8>({b.given[0],b.given[1],a[0],a[1],z[0],z[1],b.pitch,360.});
    const int by_angle=(k[1]-k[0]+k[3]-k[2]-k[7]).sign();
    const int by_height=((k[5]-k[4])*k[7]+(k[3]-k[2]-k[7])*k[6]).sign();
    const bool closed=by_angle>=0 && by_height>=0;
    if (closed && !by_angle && !by_height)
        refuse("screw: the gaps at both ends of the sector meet in one radial line (edge of four faces)");
    // The chart starts at the first edge of the sector: angle 0 and height 0. With a whole ring in the middle one turn is
    // enough, and the upper boundary comes from the last turn.
    const double end=closed?turn:T+w,gap=turn-w,rise=h*T;
    // The heights at which the radial plane at either end stops: the gap has closed there, or the helicoid begins.
    const double low_gap=closed?h*gap:H,high_gap=closed?rise+H-h*gap:rise;
    if ((closed?high_gap-low_gap:gap-std::min(T,H/h))<1e-7) refuse("screw: turns of the sector closer than the resolution");
    std::vector<double> cut{0,end};
    auto add=[&](double x) {
        if (closed) { x=std::remainder(x,turn); if (x<0) x+=turn; }
        for (double& y:cut) {
            const double d=instr::abs(x-y);
            if (d<1e-12) return;
            if (d<1e-7) refuse("screw: edges of the sector closer than the resolution");
        }
        cut.push_back(x);
    };
    add(w); add(T); add(T+w);
    std::stable_sort(cut.begin(),cut.end());
    // No arc over more than a third of a turn.
    std::vector<double> t{0};
    for (std::size_t i=1;i<cut.size();++i) {
        const int n=std::max(1,int(std::ceil((cut[i]-cut[i-1])/(turn/3)-1e-12)));
        for (int j=1;j<n;++j) t.push_back(cut[i-1]+(cut[i]-cut[i-1])*j/n);
        t.push_back(cut[i]);
    }
    const double first=b.from+a[0]*PI/180,base=z[0]+h*b.from;
    const auto point=[=](double rr,double angle,double height) {
        const auto [sn,cs]=dmath::sincos(first+angle);
        return s.back({rr*cs,rr*sn,base+height});
    };
    using Height=std::function<double(double)>;
    const auto curve=[=](double rr,double a0,double a1,Height f) {
        return Curve([=](double u){ const double x=a0+(a1-a0)*u; return point(rr,x,f(x)); });
    };
    const Height flat_low=[](double){return 0.;},flat_high=[=](double){return rise+H;};
    struct Arc {double from; Curve f[2];};
    std::vector<Arc> caps[2];
    for (std::size_t i=1;i<t.size();++i) {
        const double p=t[i-1],q=t[i],middle=(p+q)/2;
        // The turn in which the upper boundary lies, and there the angle from the start of the hexagon.
        const double shift=closed?turn*std::floor((T+w-middle)/turn):0;
        const bool bottom=middle<w,top=middle+shift>T;
        const Height low=bottom?flat_low:Height([=](double x){return h*(x-w);});
        const Height high=top?flat_high:Height([=](double x){return H+h*(x+shift);});
        if (bottom) caps[0].push_back({p,{curve(r[0],p,q,low),curve(r[1],p,q,low)}});
        if (top) caps[1].push_back({p+shift,{curve(r[0],p,q,high),curve(r[1],p,q,high)}});
        for (int side=0;side<2;++side) {
            const double rr=r[side];
            // An upright edge has a node where the gap of an end closes on it.
            auto upright=[&](double x,bool right) {
                std::vector<double> node{low(x),high(x)};
                if (closed) {
                    const auto near=[&](double y){return instr::abs(std::remainder(x-y,turn))<1e-9;};
                    if (near(0)) node.push_back(low_gap);
                    if (near(T+w)) node.push_back(high_gap);
                }
                std::stable_sort(node.begin(),node.end());
                Loop l;
                for (std::size_t j=1;j<node.size();++j)
                    if (node[j]-node[j-1]>1e-9*r[1]) l.push_back(line(point(rr,x,node[j-1]),point(rr,x,node[j])));
                return right?l:around(l);
            };
            Loop l{curve(rr,p,q,low)};
            for (auto& e:upright(q,true)) l.push_back(e);
            l.push_back(curve(rr,q,p,high));
            for (auto& e:upright(p,false)) l.push_back(e);
            m.trim(cylinder(s.p,s.a,rr),side==1,side?l:around(l));
        }
        const auto helicoid=[&](const Height& f,bool up) {
            m.piece([=](double u,double v){const double x=p+(q-p)*v;return point(r[0]+(r[1]-r[0])*u,x,f(x));},{},!up);
        };
        if (!bottom) helicoid(low,false);
        if (!top) helicoid(high,true);
    }
    // The flat ends, and the radial planes from there to where their gap closes.
    for (int i=0;i<2;++i) {
        const double height=i?rise+H:0,start=i?T:0;
        std::stable_sort(caps[i].begin(),caps[i].end(),[](const Arc& x,const Arc& y){return x.from<y.from;});
        Loop l,inner;
        for (auto& x:caps[i]) { l.push_back(x.f[1]); inner.insert(inner.begin(),around(x.f[0])); }
        if (a[1]-a[0]==360) {
            m.face(i?l:around(l),{i?inner:around(inner)});
            continue;
        }
        l.push_back(line(point(r[1],start+w,height),point(r[0],start+w,height)));
        for (auto& e:inner) l.push_back(e);
        l.push_back(line(point(r[0],start,height),point(r[1],start,height)));
        m.face(i?l:around(l));
        const double angle=i?T+w:0,to=i?high_gap:low_gap;
        m.face(poly({point(r[0],angle,height),point(r[1],angle,height),point(r[1],angle,to),point(r[0],angle,to)}));
    }
}
}
