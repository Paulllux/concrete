// Sweep of a square profile along a bend: ruled surfaces, solid angle and area.
#include "features/profile_sweep.h"

namespace wkern::sweep {
using namespace feat;
using feat::Loop;
namespace {
using Ring = std::vector<P>;


// Halve asinh(x) until |sinh| <= 1. Then |tanh(half angle)| <= 1/2. In the series of atanh(t) the tail from
// degree 193 is < 2^-192.
R arsinh(R x) {
    R factor = 2;
    while (x*x > 1) {
        x = x/root(2*(1+root(1+x*x)));
        factor = factor*2;
    }
    I t = (x/(1+root(1+x*x))).i;
    I q = t*t, sum = t;
    for (int j=3; j<193; j+=2) {
        t = t*q;
        sum = sum+t/Z(j);
    }
    return factor*R(sum+sum.constant(algebra::volume::Bounds{-1,1,Z(1).shift(192)}));
}

R solid_angle(const P& a, const P& b, const P& c) {
    R x=norm(a), y=norm(b), z=norm(c);
    return 2*atan2(abs(dot(a,cross(b,c))), x*y*z+x*dot(b,c)+y*dot(c,a)+z*dot(a,b));
}

// Ruled surface X=a+u e+v f+uv g. The vector N=X_u x X_v is affine and describes a parallelogram at distance h
// from the origin. For r=|N| and y from the foot point, in that plane
//   div(y (r+h²/r)) = 3r+h⁴/r³.
// The last term integrates to h³ times the solid angle.
R ruled_area(const P& a, const P& b, const P& c, const P& d) {
    P e=b-a, f=d-a, g=c-d-e;
    P k=cross(e,f), u=cross(e,g), v=cross(g,f);
    P normal=cross(u,v);
    R J=norm(normal);
    require(J>0,"degenerate ruled surface");
    P n=normal/J;
    R h=abs(dot(k,n));
    require(h>0,"ruled surface with undecided normal");
    P p[]={k,k+u,k+u+v,k+v};
    R sum=-h*h*h*(solid_angle(p[0],p[1],p[2])+solid_angle(p[0],p[2],p[3]));
    for (int i=0; i<4; ++i) {
        P x=p[i], y=p[(i+1)%4], t=one(y-x);
        // The outward conormal t x n and its inner product s with the position vector are constant on this
        // side.
        R s=dot(x,cross(t,n)), l=root(s*s+h*h);
        R begin=dot(x,t), end=dot(y,t);
        sum=sum+s*(end*norm(y)-begin*norm(x)
                    +(l*l+2*h*h)*(arsinh(end/l)-arsinh(begin/l)))/2;
    }
    return sum/(3*J);
}

// One square contour, four long walls. h varies linearly in theta. With F'(x)=sqrt(x²+c²) the contributions of
// the horizontal and vertical sides together are d[2h(F(r+h)-F(r-h))]/dh per radian of the arc angle.
R bend_area(R r, R a, R b, R angle) {
    if (a==b) return 8*a*r*angle;
    R k=(b-a)/angle, c=abs(k);
    auto F=[&](R x) { return (x*root(x*x+c*c)+c*c*arsinh(x/c))/2; };
    auto G=[&](R h) { return 2*h*(F(r+h)-F(r-h)); };
    return (G(b)-G(a))/k;
}

// Start and end ring in their own profile plane. For the quarter bend the end ring is already turned back a
// quarter turn.
int square(const Ring& p, const P& middle, const P& axis_line) {
    P x=p[0]-middle, y=p[1]-middle;
    require(p[2]==middle-x && p[3]==middle-y && dot(x,y)==0 &&
        dot(x,x)==dot(y,y) && dot(x,x)>0 && dot(x,axis_line)==0 && dot(y,axis_line)==0,
        "profile is no centered square perpendicular to the path");
    return sign(dot(cross(x,y),axis_line));
}

void bend_wall(Model& m, const Ring& a, const Ring& b, R angle) {
    auto spiral=[](P p) {
        LoopEdge r(p);
        r.kind="spiraal";
        return r;
    };
    // The existing STEP writer approximates the spirals per 11.25°.
    constexpr int n=8;
    Ring lower=a;
    for (int i=1; i<=n; ++i) {
        R t=R(i)/n, x=i==n?R(0):cos(t*angle), y=i==n?R(1):sin(t*angle);
        Ring upper;
        for (int j=0; j<4; ++j) {
            P p=a[j]+(b[j]-a[j])*t;
            upper.push_back({x*p[0],y*p[0],p[2]});
        }
        for (int j=0; j<4; ++j) {
            int k=(j+1)%4;
            Loop l{spiral(lower[k]),upper[k],spiral(upper[j]),lower[j]};
            m.pieces.push_back({"schroefvlak",{},axis(2),0,0,{std::move(l)},m.part});
        }
        lower=std::move(upper);
    }
}
}

void varying(const Recipe& o, Model& m) {
    const bool bend=o.kind=="boog";
    const auto count=o.profile.size();
    require((bend || o.kind=="lijn") && o.path.size()==2 && (count==1 || count==2)
        && count==o.end_profile.size(),"expected square with optionally one square hole");
    P begin=o.path[0], end=o.path[1];
    if (bend) {
        require(begin==P{} && end==axis(2) && o.degrees==90,"variable profile outside the quarter bend");
        const auto& p=o.profile[0].points;
        require(p.size()==4,"four vertices expected");
        begin=end=(p[0]+p[2])/2;
        require(begin[1]==0 && begin[0]>0,"arc starts outside the positive xz half-plane");
    }
    P direction=bend?axis(1):end-begin;
    R angle=bend?pi()/2:R(0), length=bend?begin[0]*angle:norm(direction);
    require(length>0,"empty path");
    Ring outer0,outer1;
    P radius0,radius1; // in the two local profile planes, before the rotation for output
    std::vector<Loop> holes0,holes1;
    for (std::size_t i=0; i<count; ++i) {
        Ring a=o.profile[i].points, b=o.end_profile[i].points;
        require(o.profile[i].radius==0 && o.end_profile[i].radius==0 &&
            a.size()==4 && b.size()==4,"two square polygons expected");
        if (bend) for (auto& p:b) p={p[1],-p[0],p[2]};
        int sense=square(a,begin,direction), sign_loop=i?-1:1;
        require(sense==square(b,end,direction),"opposite profile senses");
        if (sense!=sign_loop) {
            std::swap(a[1],a[3]);
            std::swap(b[1],b[3]);
        }

        // The same turning direction about the axis keeps all intermediate profiles square. The first radius
        // cannot pass through zero. With holes we require a fixed orientation and strict containment at both
        // ends.
        P x=a[0]-begin, y=b[0]-end;
        bool straight=cross(x,y)==P{};
        require(dot(x,y)>0 && (straight || (!bend && count==1)),"profile twist too large or not free");
        if (!i) {
            radius0=x;
            radius1=y;
        } else {
            auto inner=[](const P& u, const P& v) {
                return cross(u,v)==P{} && dot(u,u)<dot(v,v);
            };
            require(inner(x,radius0) && inner(y,radius1),
                "hole not aligned or outside the lateral");
        }

        // The area of every section is the square of the interpolated side vector. In the bend the mean
        // distance of the section to the axis equals the path radius.
        P u=a[1]-a[0], v=b[1]-b[0];
        R A=dot(u,u), B=dot(v,v);
        m.volume=m.volume+sign_loop*length*(A+dot(u,v)+B)/3;
        m.area=m.area+sign_loop*(A+B);
        if (bend) {
            R h=abs(x[0]), k=abs(y[0]);
            require(h==abs(x[2]) && begin[0]>h && begin[0]>k,"skew square or bend touches the axis");
            m.area=m.area+bend_area(begin[0],h,k,angle);
            bend_wall(m,a,b,angle);
            for (auto& p:b) p={0,p[0],p[2]};
        } else {
            // A rotation over 90° maps the four walls onto each other.
            m.area=m.area+4*(straight?norm(cross((u+v)/2,b[0]-a[0])):ruled_area(a[0],a[1],b[1],b[0]));
            for (int j=0; j<4; ++j) {
                int k=(j+1)%4;
                Loop l{a[j],a[k],b[k],b[j]};
                if (straight) m.face(std::move(l));
                else m.pieces.push_back({"bilineair",{},{},0,0,{std::move(l)},m.part});
            }
        }
        if (!i) {
            outer0=std::move(a);
            outer1=std::move(b);
        } else {
            holes0.push_back(times(polygon(a)));
            holes1.push_back(polygon(b));
        }
    }
    m.face(times(polygon(outer0)),std::move(holes0));
    m.face(polygon(outer1),std::move(holes1));
}
} // namespace wkern::sweep
