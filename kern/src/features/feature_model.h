#pragma once
// Loop model for bores, prisms and boxes: numbers, loops, pieces and sizes.
#include "core/types.h"
#include "inhoud.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

// Sizes and coordinates in mm.
namespace wkern::feat {
using Q=algebra::Fraction;
using Z=algebra::BigInt;
using I=algebra::volume::Series;
struct R {
    I i;
    std::optional<Q> q; // exact rational value if known
    R(long long n=0);
    explicit R(Q x);
    explicit R(I x);
};
R operator+(const R&,const R&);
R operator-(const R&,const R&);
R operator-(const R&);
R operator*(const R&,const R&);
R operator/(const R&,const R&);
int sign(const R&); // undecided gives a refusal
double ben(const R&);
double filleted(const R&);
R abs(const R&);
R root(const R&);
R pi();
R atan(const R&);
R atan2(const R& y,const R& x);
R sin(const R&); // radians
R cos(const R&);
R tan(const R&);
inline bool operator<(const R&a,const R&b){return sign(a-b)<0;}
inline bool operator<=(const R&a,const R&b){return sign(a-b)<=0;}
inline bool operator>(const R&a,const R&b){return b<a;}
inline bool operator>=(const R&a,const R&b){return b<=a;}
inline bool operator==(const R&a,const R&b){return sign(a-b)==0;}
inline bool operator!=(const R&a,const R&b){return !(a==b);}
using P=std::array<R,3>;
P operator+(const P&,const P&);
P operator-(const P&,const P&);
P operator-(const P&);
P operator*(const P&,const R&);
P operator*(const R&,const P&);
P operator/(const P&,const R&);
P cross(const P&,const P&);
R dot(const P&,const P&);
R norm(const P&);
P one(const P&);
P axis(int);
struct Node {P p; R d1,d2;};
struct Op {
    std::string kind,shape; // base, intersect, etc. and box, prism_y, cyl, ...
    P angle,sizes,direction,neutral;
    R radius,end_radius,length,begin,end; // torus: degrees
    int axis=2;
    std::vector<std::array<R,2>> profile; // prism: corner[axis] and length, other axes in xyz order
    bool rotate=false;
    P rot_axis,center,shift;
    R degrees;
    std::vector<std::array<P,2>> edges;
    std::vector<P> points; // selection or reference faces
    std::vector<Node> course;
    R d,d2,angle_degrees; // d = distance/radius/thickness, d2=d for equal distances
    bool with_angle=false,separation=false,cut=false;
    std::string side;
};
using Ops=std::vector<Op>;

// A loop is given in its direction, per piece the start point. Circular arc of less than pi, or a quarter
// ellipse with perpendicular radii.
using Vec=std::array<double,3>;
using Track=std::function<Vec(double)>;
struct LoopEdge {
    P p;
    std::string kind;
    P c;
    Track track; // only for the output of space tangents
    int stretches=0; // equal stretches of the track's spline, 0: as the tolerance asks
    LoopEdge(P a):p(a){}
};
inline LoopEdge arc(P a,P c){LoopEdge r(a);r.kind="arc";r.c=c;return r;}
inline LoopEdge ellipse(P a,P c){LoopEdge r(a);r.kind="ellipse";r.c=c;return r;}
using Loop=std::vector<LoopEdge>;
Loop times(Loop);
Loop polygon(const std::vector<P>&);
struct Piece {
    std::string type; // plane, cylinder, cone, torus, sphere
    P c,n;
    R r,s; // torus R,r; cone radius and half apex angle in radians
    std::vector<Loop> loops;
    int part;
    Track center_points;
    std::function<Vec(double,double,double)> tube; // the point (u,v) radii off the center line at t, first edge the seam
};
struct Model {
    R volume,area;
    int part=0; // 0 first solid, 1 second, -1 cavity in the first
    std::vector<Piece> pieces;
    // The order of the outer loop determines the outward sense. Holes run opposite.
    void face(Loop l,std::vector<Loop> holes={});
    void cylinder(Loop l,P c,P n,R r);
    void cone(Loop l,P c,P n,R r,R angle);
    void torus(Loop l,P c,P n,R large,R small);
    void sphere(Loop l,P c,R r);
    void roll(Loop l,P c,P n,R r,R d);
    void course(Loop l);
};
// An empty result leaves a recipe to the existing build routes.
std::optional<Model> build_operation(const Ops&);
R arc_area(R r,R s,R length,R half_outer_angle);
bool course9(const Ops&,Model&);
bool half9(const Ops&,Model&);
void half_skin(Model&,P base,R radius,R height,R d1,R d2,bool round);
bool box9(const Ops&,Model&);
bool slant9(const Ops&,Model&);
bool angle9(const Ops&,Model&);
bool prism9(const Ops&,Model&);
bool bore9(const Ops&,Model&);
bool edit_profile9(const Ops&,Model&);
bool edit_box9(const Ops&,Model&);
bool edit_bore9(const Ops&,Model&);
bool edit_axis9(const Ops&,Model&);
// Filleted box with core [a,b] and radius r, including sizes. Cap holes at z=a[2]-r and b[2]+r in the sense of
// a hole. Correct the sizes yourself.
void grow_box(Model&,P a,P b,R r,std::vector<Loop> lower={},std::vector<Loop> upper={});
}
