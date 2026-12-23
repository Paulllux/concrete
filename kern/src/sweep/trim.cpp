// Bounding candidate patches. See sweep/trim.h.
//
// 1. Every patch gets a triangle mesh in its parameter domain. Intersecting triangles of different patches give
//    starting points; triangles at a shared side or corner of two patches do not count.
// 2. From every starting point the kernel follows the exact intersection curve f_a = f_b with a predictor along the
//    tangent and Newton on a perpendicular plane, until the curve leaves a domain or closes.
// 3. If two curves cross in a domain, three patches meet. The triple point is solved exactly and splits all three
//    curves.
// 4. Per patch the sides and the curve pieces form a planar graph. Every region gets the verdict of the choice
//    function at an interior point.
// 5. Kept regions become faces of the shell: a planar part stays analytic, a free part gets the patch as surface on
//    its bounding rectangle in the parameters.
#include "sweep/trim.h"
#include "sweep/phase_clock.h"
#include "core/threads.h"
#include "exact/krawczyk.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <optional>
#include <tuple>
#include <set>
#include <string>
#include <memory>
#include <unordered_map>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using X4=std::array<double,4>;
V2 plus2(V2 a,V2 b){return {a[0]+b[0],a[1]+b[1]};}
V2 min2(V2 a,V2 b){return {a[0]-b[0],a[1]-b[1]};}
V2 mul2(double s,V2 a){return {s*a[0],s*a[1]};}
double kr2(V2 a,V2 b){return a[0]*b[1]-a[1]*b[0];}
double in2(V2 a,V2 b){return a[0]*b[0]+a[1]*b[1];}
double length2(V2 a){return dmath::hypot(a[0],a[1]);}
bool trace() {static bool s=std::getenv("WKERN_TRIM_TRACE")!=nullptr; return s;}
// The tasks of one phase. Every task reads what earlier phases made and writes only its own slot; the phase applies the
// slots afterwards in order. With the trace on they run one after the other, so that the log keeps its order.
template<class F> void each(size_t n,const F& f) {
    if(trace()) for(size_t i=0;i<n;++i) f(i);
    else threads::for_all(n,f);
}

template<int N> bool loose(std::array<std::array<double,N>,N> A,std::array<double,N> b,std::array<double,N>& x) {
    double scale=0;
    for(auto& r:A) for(double v:r) scale=std::max(scale,instr::abs(v));
    if(!(scale>0)) return false;
    for(int c=0;c<N;++c) {
        int p=c;
        for(int r=c+1;r<N;++r) if(instr::abs(A[r][c])>instr::abs(A[p][c])) p=r;
        if(!(instr::abs(A[p][c])>1e-14*scale)) return false;
        std::swap(A[p],A[c]);
        std::swap(b[p],b[c]);
        for(int r=c+1;r<N;++r) {
            double m=A[r][c]/A[c][c];
            for(int k=c;k<N;++k) A[r][k]-=m*A[c][k];
            b[r]-=m*b[c];
        }
    }
    for(int r=N-1;r>=0;--r) {
        double s=b[r];
        for(int k=r+1;k<N;++k) s-=A[r][k]*x[k];
        x[r]=s/A[r][r];
    }
    return true;
}
double det3(V3 a,V3 b,V3 c){return dot(a,cross(b,c));}
// Lagrange interpolation through (e[i], y[i]), evaluated at t (fixed order).
template<class T> T lagrange(const std::vector<double>& e,const std::vector<T>& y,double t) {
    T r=y[0];
    for(auto& v:r) v=0;
    for(size_t i=0;i<e.size();++i) {
        double g=1;
        for(size_t j=0;j<e.size();++j) if(j!=i) g*=(t-e[j])/(e[i]-e[j]);
        for(size_t m=0;m<r.size();++m) r[m]+=g*y[i][m];
    }
    return r;
}
double lagrange0(const std::vector<double>& e,const std::vector<double>& y) {
    std::vector<std::array<double,1>> z;
    for(double v:y) z.push_back({v});
    return lagrange(e,z,0.)[0];
}

// Which sides and corners of a patch a triangle or a point lies at: a bit per side and one per corner.
struct Mask {
    std::uint64_t sides=0,corners=0;
    constexpr Mask& operator|=(const Mask& o) { sides|=o.sides; corners|=o.corners; return *this; }
    constexpr bool meets(const Mask& o) const { return ((sides&o.sides)|(corners&o.corners))!=0; }
};
constexpr int mask_sides=64;
constexpr Mask at_side(int z) { return {std::uint64_t(1)<<z,0}; }
constexpr Mask at_corner(int h) { return {0,std::uint64_t(1)<<h}; }

// The triangle mesh of a patch, for the starting points and the tangent places.
struct Net {
    std::vector<V2> uv;
    std::vector<V3> xyz;
    std::vector<std::array<int,3>> tri;
    std::vector<Mask> near;
    std::vector<std::array<int,2>> grid_cell; // grid (i,j); for a polygon (-1,-1)
    std::vector<V2> middle;
};

struct Patch : Net {
    const Candidate* k=nullptr;
    std::vector<V2> dom;
    bool square=true;
    std::vector<bool> pole;   // side collapses to a point
    std::vector<V3> angle3;
    double magnitude=0;              // cell size in parameters for a polygon
    bool away=false;
    V3 f(V2 p) const {return k->f(p[0],p[1]);}
    void afg(V2 p,V3& x,V3& fu,V3& fv) const {
        if(k->jet) return k->jet(p[0],p[1],x,fu,fv);
        constexpr double h=1e-6;
        x=f(p);
        fu=(.5/h)*(f({p[0]+h,p[1]})-f({p[0]-h,p[1]}));
        fv=(.5/h)*(f({p[0],p[1]+h})-f({p[0],p[1]-h}));
    }
    int n() const {return int(dom.size());}
    V2 side(int z,double s) const {
        V2 a=dom[z],b=dom[(z+1)%n()];
        return plus2(a,mul2(s,min2(b,a)));
    }
    // Signed distance to side z, positive inward.
    double inner(int z,V2 p) const {
        V2 a=dom[z],b=dom[(z+1)%n()];
        V2 d=min2(b,a);
        return kr2(d,min2(p,a))/length2(d);
    }
    bool contains(V2 p,double tol=1e-12) const {
        for(int z=0;z<n();++z) if(inner(z,p)<-tol) return false;
        return true;
    }
};

struct Cut {
    // Tail of a swallowtail: the last piece up to the coincidence point as a function of the separation rho: the
    // middle is even in rho, the transverse component odd. Newton determines the middle along the separation there
    // only to eps/rho^3 (the patch folds there), so a weighted least-squares polynomial in z = rho^2 through points
    // with ample separation, fixed at x0.
    struct Tail {
        static constexpr int P=6;
        bool on=false;
        V2 w{0,0},n{0,0};
        V2 m0{0,0};double e0=0;     // in x0 (z = z0)
        double z0=0,zlo=0;          // fit region [zlo,z0]
        V2 am[P]{};double ae[P]{};  // Chebyshev coefficients
        X4 x0{};
        double r0=0;
        size_t i0=0;
        static void base(double t,double* T) {
            T[0]=1;T[1]=t;
            for(int k=2;k<P;++k) T[k]=2*t*T[k-1]-T[k-2];
        }
        double t(double z) const {return (2*z-(zlo+z0))/(z0-zlo);}
        V2 middle(double z) const {
            double T[P];base(t(z),T);
            V2 r{0,0};
            for(int k=0;k<P;++k) r=plus2(r,mul2(T[k],am[k]));
            return plus2(m0,mul2(z-z0,r));
        }
        double transverse(double z) const {
            double T[P];base(t(z),T);
            double r=0;
            for(int k=0;k<P;++k) r+=T[k]*ae[k];
            return e0+(z-z0)*r;
        }
        double separation(const X4& y) const {return (y[0]-y[2])*w[0]+(y[1]-y[3])*w[1];}
        X4 point(double rho) const {
            V2 c=middle(rho*rho);
            double q=rho*transverse(rho*rho);
            V2 d{rho*w[0]+q*n[0],rho*w[1]+q*n[1]};
            return {c[0]+d[0]/2,c[1]+d[1]/2,c[0]-d[0]/2,c[1]-d[1]/2};
        }
    };
    // The tongue of a swallowtail of patch l that a curve of l with its neighbor m enters: one place lies in l with the tip, the other
    // still in m, on the far side of their common side (z of l, zo of m). With the domain of l extended the curve is the tail; at `to`
    // times the separation where the tail starts the other place comes over the side.
    struct Tongue {
        int l=-1,m=-1,z=-1,zo=-1;
        double to=0;
        Tail tail;
        X4 at(double f) const {return tail.point(f*tail.r0);}
    };
    int a=-1,b=-1;
    std::vector<X4> x;
    std::vector<V3> p;
    std::vector<int> node;   // -1 or number of the vertex
    bool is_closed=false;
    // touch: dense pieces towards a degenerate end; apex: self-intersection gets stuck at the diagonal; polynomial:
    // the end is determined exactly and the touch dense pieces plus the end lie on lines parallel to the side: between
    // them the curve follows from Lagrange interpolation in the distance to the side (Newton is ill-conditioned there
    // and can switch branch). hugs: only the place in the patch of the end is a polynomial, in the other it is the foot point;
    // apart: from that foot point to the end itself, because the patches meet there only to their accuracy.
    // moved: from the end to the vertex, where that does not lie on both patches (end_in); the last piece of the curve goes along.
    // tongue: the last touch pieces are that tail, and the curve goes on from this end as the self-intersection of the patch with the tip.
    struct End {
        int patch=-1,side=-1;double s=0;int touch=0;bool apex=false;bool polynomial=false;bool hugs=false;V2 apart{0,0};X4 moved{0,0,0,0};std::shared_ptr<const Tongue> tongue{};
        bool hidden=false;         // given up at a place that certainly lies inside
        // The last pieces of a curve of n points that do not follow from the equations of its patches point by point.
        size_t dense(size_t n) const {return touch>0 && size_t(touch)+(tongue?1:2)<=n?size_t(touch):0;}
        bool moves() const {return moved!=X4{0,0,0,0};}
    };
    End end[2];
    std::vector<double> arc;  // arc length along the points
    bool seam=false;           // auxiliary edge in a patch: both foot points equal
    // The curve end (2 * curve + end) that is the same point, reached across a side whose neighbor is given; -1: none.
    int same[2]={-1,-1};
    Tail tail;
};

struct Work : std::enable_shared_from_this<Work> {
    Bounding command;
    double S;
    double hcel;
    std::vector<Patch> patch;
    std::vector<Cut> cut;
    std::vector<std::vector<int>> curves_of; // per patch, see add()
    std::vector<V3> knots;
    std::multimap<double,int> node_x;        // the nodes by their first coordinate
    std::map<int,std::vector<V2>> apexes;   // per patch: tips of swallowtails
    std::set<std::pair<int,int>> given_up;  // pairs of patches with a curve that lies inside and could not be followed to its end
    // contacts per pair of patches: masks that together do not count as a starting point
    std::map<std::pair<int,int>,std::vector<std::pair<Mask,Mask>>> contact;
    // shared sides: (patch,side) -> (patch,side)
    std::map<std::pair<int,int>,std::pair<int,int>> neighbor;
    // a patch with an edge of regression takes part (Candidate::turn_edge): almost tangent patches are then common,
    // also towards corners that a sheet shares with a strip and an end position
    bool turn_edges=false;
    bool given=false;          // the neighbors are given (Candidate::across)
    static constexpr double given_gap=1e-7;   // times S: given neighbors count as meeting within this

    explicit Work(const Bounding& o):command(o),S(o.scale),hcel(o.grid_cell>0?o.grid_cell:o.scale/120) {}

    // The first node within the distance of one point, or a new one.
    int node(V3 p) {
        int r=-1;
        const double reach=1.01e-9*S;
        for(auto it=node_x.lower_bound(p[0]-reach);it!=node_x.end() && it->first<=p[0]+reach;++it)
            if((r<0 || it->second<r) && norm(knots[size_t(it->second)]-p)<1e-9*S) r=it->second;
        if(r>=0) return r;
        knots.push_back(p);
        r=int(knots.size())-1;
        if(p[0]==p[0]) node_x.emplace(p[0],r);
        return r;
    }
    // A new curve, and its number.
    int add(Cut c) {
        const int i=int(cut.size());
        curves_of.resize(patch.size());
        curves_of[size_t(c.a)].push_back(i);
        if(c.b!=c.a) curves_of[size_t(c.b)].push_back(i);
        cut.push_back(std::move(c));
        return i;
    }
    // The numbers of the curves on patch l, ascending.
    const std::vector<int>& curves_on(int l) const {
        static const std::vector<int> none;
        return size_t(l)<curves_of.size()?curves_of[size_t(l)]:none;
    }

    // ------------------------------------------------------------ preparation
    void patches() {
        for(auto& k:command.patches) if(k.turn_edge) turn_edges=true;
        for(auto& k:command.patches) if(!k.across.empty()) given=true;
        for(auto& k:command.patches) {
            Patch l;
            l.k=&k;
            l.dom=k.domain;
            if(l.dom.empty()) l.dom={{0,0},{1,0},{1,1},{0,1}};
            else l.square=false;
            if(l.dom.size()<3) refuse("bounding: domain with fewer than three corners");
            if(l.dom.size()>size_t(mask_sides)) refuse("bounding: domain with "+std::to_string(l.dom.size())+" corners, more than "+std::to_string(mask_sides));
            double area=0;
            for(int i=0;i<l.n();++i) area+=kr2(l.dom[i],l.dom[(i+1)%l.n()]);
            if(!(area>0)) refuse("bounding: domain not counter-clockwise");
            if(given && int(k.across.size())!=l.n()) refuse("bounding: neighbors not given for every side");
            for(int z=0;z<l.n();++z) {
                l.angle3.push_back(l.f(l.dom[z]));
                bool p=true;
                for(int i=1;i<8 && p;++i) if(norm(l.f(l.side(z,i/8.))-l.f(l.dom[z]))>1e-9*S) p=false;
                l.pole.push_back(p);
            }
            patch.push_back(std::move(l));
        }
    }

    void preselection() {
        if(trace()) for(size_t i=0;i<patch.size();++i) std::cerr<<"patch "<<i<<" "<<patch[i].k->name<<"\n";
        // A patch that lies inside the result does not take part.
        each(patch.size(),[&](size_t i){patch[i].away=command.inside?command.inside(i):drops_out(patch[i]);});
    }
    // The choice for a place of a patch. hint: from one place to the next near it (Bounding::choose_near), first unknown.
    static constexpr double unknown=std::numeric_limits<double>::quiet_NaN();
    int verdict(const Patch& l,V2 p,double& hint) const {
        return command.choose_near?command.choose_near(l.f(p),l.k->part,hint):command.choose(l.f(p),l.k->part);
    }
    bool drops_out(const Patch& l) const {
        if(command.margin && l.square) {
            constexpr int n=48;
            std::vector<V3> x((n+1)*(n+1));
            for(int j=0;j<=n;++j) for(int i=0;i<=n;++i) x[j*(n+1)+i]=l.f({double(i)/n,double(j)/n});
            double h=0;
            for(int j=0;j<n;++j) for(int i=0;i<n;++i)
                h=std::max(h,norm(x[j*(n+1)+i]-x[(j+1)*(n+1)+i+1]));
            h=std::max(h,0.)*.75+1e-9*S;
            // The measure is 1-Lipschitz: first a coarse grid (every eighth node); a fine point inside a coarse
            // cell for which the bound of one corner already lies above h with margin need not be computed.
            bool away=true;
            std::vector<double> mv(x.size(),-1e300);
            std::vector<char> known(x.size(),0);
            constexpr int g=8;
            for(int j=0;j<=n && away;j+=g) for(int i=0;i<=n && away;i+=g) {
                size_t k=size_t(j*(n+1)+i);
                mv[k]=command.margin(x[k],l.k->part);
                known[k]=1;
                if(!(mv[k]>h)) away=false;
            }
            for(int j=0;j<=n && away;++j) for(int i=0;i<=n && away;++i) {
                size_t k=size_t(j*(n+1)+i);
                if(known[k]) continue;
                double bound=-1e300;
                int i0=i/g*g,j0=j/g*g;
                for(int jj:{j0,std::min(j0+g,n)}) for(int ii:{i0,std::min(i0+g,n)}) {
                    size_t c=size_t(jj*(n+1)+ii);
                    bound=std::max(bound,mv[c]-norm(x[k]-x[c]));
                }
                if(bound>h+1e-6*S) continue;
                if(!(command.margin(x[k],l.k->part)>h)) away=false;
            }
            return away;
        }
        bool everything=true;
        double hint=unknown;
        for(int i=1;i<8 && everything;++i) for(int j=1;j<8 && everything;++j) {
            V2 p;
            if(l.square) p={i/8.,j/8.};
            else {
                V2 c{0,0};
                for(auto q:l.dom) c=plus2(c,q);
                c=mul2(1./l.n(),c);
                int z=(i*7+j)%l.n();
                double a=i/8.,b=j/8.*(1-a);
                p=plus2(c,plus2(mul2(a,min2(l.dom[z],c)),mul2(b,min2(l.dom[(z+1)%l.n()],c))));
            }
            if(verdict(l,p,hint)!=-1) everything=false;
        }
        // along the sides too: a corner of the patch can stick out alone
        for(int z=0;z<l.n() && everything;++z) for(int i=0;i<16 && everything;++i)
            if(verdict(l,l.side(z,i/16.),hint)!=-1) everything=false;
        return everything;
    }

    void meshes() {
        // The sizes first, then the memory from this thread alone: vectors that several threads allocate leave the heap
        // half used.
        std::vector<std::array<int,2>> n(patch.size(),{0,0});
        each(patch.size(),[&](size_t i) {
            try {if(!patch[i].away) n[i]=mesh_size(patch[i]);}
            catch(...) {}   // comes back below, in the order of the patches
        });
        for(size_t i=0;i<patch.size();++i) if(n[i][0]) {
            Patch& l=patch[i];
            const size_t u=size_t(n[i][0]),v=size_t(n[i][1]),z=size_t(l.n());
            const size_t points=l.square?(u+1)*(v+1):z*((u+1)*(u+2)/2),triangles=l.square?2*u*v:z*u*u;
            l.uv.reserve(points);
            l.xyz.reserve(points);
            l.tri.reserve(triangles);
            l.near.reserve(triangles);
            l.grid_cell.reserve(triangles);
            l.middle.reserve(triangles);
        }
        each(patch.size(),[&](size_t i){if(!patch[i].away) mesh(patch[i],n[i][0]?n[i]:mesh_size(patch[i]));});
    }
    static V2 center(const Patch& l) {
        V2 c{0,0};
        for(auto q:l.dom) c=plus2(c,q);
        return mul2(1./l.n(),c);
    }
    // Number of cells along u and v; for a polygon the number of rows from the center to a side.
    std::array<int,2> mesh_size(const Patch& l) const {
        if(l.square) {
            // Cell size follows the largest length of the isolines.
            double lu=0,lv=0;
            constexpr int m=16;
            for(int j=0;j<=m;++j) {
                double a=0,b=0;
                for(int i=0;i<m;++i) {
                    a+=norm(l.f({(i+1.)/m,double(j)/m})-l.f({double(i)/m,double(j)/m}));
                    b+=norm(l.f({double(j)/m,(i+1.)/m})-l.f({double(j)/m,double(i)/m}));
                }
                lu=std::max(lu,a);
                lv=std::max(lv,b);
            }
            return {std::clamp(int(std::ceil(lu/hcel)),8,180),std::clamp(int(std::ceil(lv/hcel)),8,180)};
        }
        const V2 c=center(l);
        double large=0;
        for(int z=0;z<l.n();++z) large=std::max(large,norm(l.angle3[z]-l.f(c)));
        const int m=std::clamp(int(std::ceil(large/hcel)),2,60);
        return {m,m};
    }
    static void mesh(Patch& l,std::array<int,2> size) {
        if(l.square) {
            const auto [t_now,nv]=size;
            for(int j=0;j<=nv;++j) for(int i=0;i<=t_now;++i) {
                V2 p{double(i)/t_now,double(j)/nv};
                l.uv.push_back(p);
                l.xyz.push_back(l.f(p));
            }
            auto id=[w=t_now+1](int i,int j){return j*w+i;};
            constexpr int r=2;
            for(int j=0;j<nv;++j) for(int i=0;i<t_now;++i) {
                Mask m;
                const std::array<bool,4> at{j<r,i>=t_now-r,j>=nv-r,i<r};
                for(int z=0;z<4;++z) {
                    if(at[size_t(z)]) m|=at_side(z);
                    if(at[size_t(z)] && at[size_t((z+3)%4)]) m|=at_corner(z);
                }
                for(int t=0;t<2;++t) {
                    l.tri.push_back(t?std::array<int,3>{id(i,j),id(i+1,j+1),id(i,j+1)}
                                     :std::array<int,3>{id(i,j),id(i+1,j),id(i+1,j+1)});
                    l.near.push_back(m);
                    l.grid_cell.push_back({i,j});
                    l.middle.push_back({(i+.5)/t_now,(j+.5)/nv});
                }
            }
        } else {
            const V2 c=center(l);
            const int m=size[0];
            double uv_size=0;
            for(auto q:l.dom) uv_size=std::max(uv_size,length2(min2(q,c)));
            l.magnitude=uv_size/m;
            for(int z=0;z<l.n();++z) {
                V2 a=l.dom[z],b=l.dom[(z+1)%l.n()];
                auto id=[m,base=int(l.uv.size())](int i,int j){return base+i*(m+1)-i*(i-1)/2+j;};
                for(int i=0;i<=m;++i) for(int j=0;j<=m-i;++j) {
                    V2 p=plus2(c,plus2(mul2(double(i)/m,min2(a,c)),mul2(double(j)/m,min2(b,c))));
                    l.uv.push_back(p);
                    l.xyz.push_back(l.f(p));
                }
                auto append=[&](int p,int q,int s) {
                    V2 mid=mul2(1./3,plus2(l.uv[p],plus2(l.uv[q],l.uv[s])));
                    Mask msk;
                    for(int y=0;y<l.n();++y) {
                        if(instr::abs(l.inner(y,mid))<2.5*l.magnitude) msk|=at_side(y);
                        if(length2(min2(mid,l.dom[y]))<2.5*l.magnitude) msk|=at_corner(y);
                    }
                    l.tri.push_back({p,q,s});
                    l.near.push_back(msk);
                    l.grid_cell.push_back({-1,-1});
                    l.middle.push_back(mid);
                };
                for(int i=0;i<m;++i) for(int j=0;j<m-i;++j) {
                    append(id(i,j),id(i+1,j),id(i,j+1));
                    if(j+1<m-i) append(id(i+1,j),id(i+1,j+1),id(i,j+1));
                }
            }
        }
    }

    // Side z of patch l at the parameters i/48, the first look of project().
    using Row=std::array<V3,49>;
    static Row side_row(const Patch& l,int z) {
        Row r;
        for(size_t i=0;i<r.size();++i) r[i]=l.f(l.side(z,double(i)/48));
        return r;
    }
    // Project x onto side z of patch l: parameter and distance.
    static std::pair<double,double> project(const Patch& l,int z,V3 x) {return project(l,z,x,side_row(l,z));}
    static std::pair<double,double> project(const Patch& l,int z,V3 x,const Row& row) {
        int k=0;
        double best=1e300;
        constexpr int n=48;
        for(int i=0;i<=n;++i) {
            double d=norm(row[size_t(i)]-x);
            if(d<best){best=d;k=i;}
        }
        double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
        for(int i=0;i<70;++i) {
            double p=(2*a+b)/3,q=(a+2*b)/3;
            if(norm(l.f(l.side(z,p))-x)<norm(l.f(l.side(z,q))-x)) b=q; else a=p;
        }
        double s=(a+b)/2;
        return {s,norm(l.f(l.side(z,s))-x)};
    }

    // Like project, but with every local minimum of the sampling: a side that almost returns onto itself in space
    // (across a fold of the surface) has more than one valley in the distance.
    static std::pair<double,double> project_everywhere(const Patch& l,int z,V3 x) {
        constexpr int n=192;
        std::vector<double> d(n+1);
        for(int i=0;i<=n;++i) d[i]=norm(l.f(l.side(z,double(i)/n))-x);
        std::pair<double,double> best{0,1e300};
        for(int k=0;k<=n;++k) {
            if((k>0 && d[k-1]<d[k]) || (k<n && d[k+1]<d[k])) continue;
            double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
            for(int i=0;i<80;++i) {
                double p=(2*a+b)/3,q=(a+2*b)/3;
                if(norm(l.f(l.side(z,p))-x)<norm(l.f(l.side(z,q))-x)) b=q; else a=p;
            }
            double s=(a+b)/2,e=norm(l.f(l.side(z,s))-x);
            if(e<best.second) best={s,e};
        }
        return best;
    }

    // Two sides that share at least three of five test points touch; with all five they are one shared side.
    void contacts() {
        const int n=int(patch.size());
        struct Side {
            V3 lo,hi;                // bounding box, with margin
            Row row;
            double gap=0;            // largest distance between two consecutive points of the row
            std::array<V3,5> five;
        };
        std::vector<std::vector<Side>> side(patch.size());
        each(patch.size(),[&](size_t a) {
            const Patch& A=patch[a];
            for(int z=0;z<A.n();++z) {
                Side s;
                s.row=side_row(A,z);
                s.lo=s.hi=A.angle3[size_t(z)];
                for(size_t i=3;i<s.row.size();i+=3) for(int k=0;k<3;++k) {
                    s.lo[k]=std::min(s.lo[k],s.row[i][k]);
                    s.hi[k]=std::max(s.hi[k],s.row[i][k]);
                }
                for(int k=0;k<3;++k){double m=.05*hcel;s.lo[k]-=m;s.hi[k]+=m;}
                for(size_t i=1;i<s.row.size();++i) s.gap=std::max(s.gap,norm(s.row[i]-s.row[i-1]));
                for(size_t i=1;i<=5;++i) s.five[i-1]=s.row[8*i];
                side[a].push_back(s);
            }
        });
        auto apart=[](const Side& p,const Side& q) {
            for(int k=0;k<3;++k) if(p.hi[k]<q.lo[k] || q.hi[k]<p.lo[k]) return true;
            return false;
        };
        // If a point lies further than twice the gap from all points of the row, it is certainly not within 1e-7 S of
        // the side.
        auto on_side=[&](int b,int zb,V3 x) {
            const Side& s=side[size_t(b)][size_t(zb)];
            double best=1e300;
            for(auto& q:s.row) best=std::min(best,norm(q-x));
            if(best>1e-7*S+2*s.gap) return false;
            return project(patch[b],zb,x,s.row).second<1e-7*S;
        };
        auto points=[](const Patch& l) {
            std::vector<std::pair<V3,Mask>> r;
            for(int z=0;z<l.n();++z) {
                Mask m=at_corner(z);
                int v=(z+l.n()-1)%l.n();
                if(l.pole[z]) {m|=at_side(z);m|=at_corner((z+1)%l.n());}
                if(l.pole[v]) m|=at_side(v);
                r.push_back({l.angle3[z],m});
            }
            return r;
        };
        std::vector<std::vector<std::pair<V3,Mask>>> corners(patch.size());
        each(patch.size(),[&](size_t a) {corners[a]=points(patch[a]);});
        // With given neighbors a pair has something in common only on a given side or in a corner: those patches, by the first coordinate of
        // their corners, instead of all.
        std::vector<std::pair<double,int>> by_x;
        if(given) for(size_t a=0;a<corners.size();++a) for(auto& [x,m]:corners[a]) by_x.push_back({x[0],int(a)});
        std::stable_sort(by_x.begin(),by_x.end());
        auto partners=[&](int a) {
            std::vector<int> r;
            if(!given) for(int b=a;b<n;++b) r.push_back(b);
            else {
                for(auto& side_of:patch[size_t(a)].k->across) if(side_of[0]>=a) r.push_back(side_of[0]);
                for(auto& [x,m]:corners[size_t(a)]) {
                    const double reach=2e-7*S;
                    for(auto it=std::lower_bound(by_x.begin(),by_x.end(),std::pair{x[0]-reach,-1});it!=by_x.end() && it->first<=x[0]+reach;++it)
                        if(it->second>=a) r.push_back(it->second);
                }
                std::stable_sort(r.begin(),r.end());
                r.erase(std::unique(r.begin(),r.end()),r.end());
            }
            return r;
        };
        struct Found {int b;std::vector<std::pair<Mask,Mask>> masks;std::vector<std::array<int,2>> shared;};
        std::vector<std::vector<Found>> found(patch.size());
        each(patch.size(),[&](size_t task) {
            const int a=int(task);
            const Patch& A=patch[a];
            const auto& pa=corners[task];
            for(int b:partners(a)) {
                const Patch& B=patch[b];
                Found c{b,{},{}};
                // shared sides
                if(given) for(int za=0;za<A.n();++za) if(A.k->across[size_t(za)][0]==b) {
                    const int zb=A.k->across[size_t(za)][1];
                    c.masks.push_back({at_side(za),at_side(zb)});
                    if(a!=b || za<zb) c.shared.push_back({za,zb});
                }
                for(int za=0;za<A.n() && !given;++za) if(!A.pole[za]) for(int zb=0;zb<B.n();++zb) if(!B.pole[zb]) {
                    if(a==b && za==zb) continue;
                    if(apart(side[task][size_t(za)],side[size_t(b)][size_t(zb)])) continue;
                    int touch=0;
                    for(int i=0;i<5 && touch+5-i>=3;++i) if(on_side(b,zb,side[task][size_t(za)].five[size_t(i)])) ++touch;
                    if(touch>=3) c.masks.push_back({at_side(za),at_side(zb)});
                    if(touch==5) c.shared.push_back({za,zb});
                }
                // shared corners and poles
                const auto& pb=corners[size_t(b)];
                for(size_t i=0;i<pa.size();++i) for(size_t j=0;j<pb.size();++j) {
                    if(a==b && i==j) continue;
                    if(norm(pa[i].first-pb[j].first)<1e-7*S) c.masks.push_back({pa[i].second,pb[j].second});
                }
                if(!c.masks.empty()) found[task].push_back(std::move(c));
            }
        });
        for(int a=0;a<n;++a) for(auto& c:found[size_t(a)]) {
            for(auto [za,zb]:c.shared) {
                neighbor[{a,za}]={c.b,zb};
                neighbor[{c.b,zb}]={a,za};
            }
            contact[{a,c.b}]=std::move(c.masks);
        }
        if(trace()) for(int a=0;a<n;++a) {
            std::cerr<<"neighbors "<<a<<":";
            for(int z=0;z<patch[a].n();++z) {
                auto it=neighbor.find({a,z});
                if(it==neighbor.end()) std::cerr<<" -"; else std::cerr<<" "<<it->second.first<<"/"<<it->second.second;
            }
            std::cerr<<"\n";
        }
    }

    // ------------------------------------------------------------ starting points
    struct Start {int a,b;V2 ua,ub;};
    std::vector<Start> starts;

    // Do all corners of triangle u lie on one side of the plane of t, so clearly that the side test of tritri() below
    // sees the same? Both compute n.(u_i - t_0) up to a factor, with an error of at most 16 roundings (1.8e-15) of
    // |n| times the largest coordinate.
    static bool beside(const V3 t[3],const V3 u[3],double reach) {
        const V3 n=cross(t[1]-t[0],t[2]-t[0]);
        const double d=dot(n,t[0]),e=1e-14*reach*(instr::abs(n[0])+instr::abs(n[1])+instr::abs(n[2]));
        const double a=dot(n,u[0])-d,b=dot(n,u[1])-d,c=dot(n,u[2])-d;
        return (a>e && b>e && c>e) || (a<-e && b<-e && c<-e);
    }
    // Where two triangles cross: the middle of the common segment in the barycentric coordinates of both.
    static bool tritri(const V3 p[3],const V3 q[3],double bp[2][3],double bq[2][3]) {
        auto face=[](const V3 t[3],V3& n,double& d) {
            n=cross(t[1]-t[0],t[2]-t[0]);
            double l=norm(n);
            if(!(l>0)) return false;
            n=(1/l)*n;
            d=dot(n,t[0]);
            return true;
        };
        V3 np,nq;
        double dp,dq;
        if(!face(p,np,dp) || !face(q,nq,dq)) return false;
        V3 D=cross(np,nq);
        if(norm(D)<1e-9) return false;
        // segment of triangle t on the plane (n,d): two points with barycentric coordinates
        auto slice=[&](const V3 t[3],V3 n,double d,double b[2][3],double s[2]) {
            double h[3];
            for(int i=0;i<3;++i) h[i]=dot(n,t[i])-d;
            if((h[0]>0 && h[1]>0 && h[2]>0) || (h[0]<0 && h[1]<0 && h[2]<0)) return false;
            int k=0;
            for(int i=0;i<3 && k<2;++i) {
                int j=(i+1)%3;
                if((h[i]<=0 && h[j]>0) || (h[i]>0 && h[j]<=0)) {
                    double l=h[i]/(h[i]-h[j]);
                    for(int m=0;m<3;++m) b[k][m]=0;
                    b[k][i]=1-l;
                    b[k][j]=l;
                    V3 x=(1-l)*t[i]+l*t[j];
                    s[k]=dot(D,x);
                    ++k;
                }
            }
            return k==2;
        };
        double sp[2],sq[2],cp[2][3],cq[2][3];
        if(!slice(p,nq,dq,cp,sp) || !slice(q,np,dp,cq,sq)) return false;
        if(sp[0]>sp[1]) {std::swap(sp[0],sp[1]);for(int m=0;m<3;++m) std::swap(cp[0][m],cp[1][m]);}
        if(sq[0]>sq[1]) {std::swap(sq[0],sq[1]);for(int m=0;m<3;++m) std::swap(cq[0][m],cq[1][m]);}
        double lo=std::max(sp[0],sq[0]),hi=std::min(sp[1],sq[1]);
        if(!(lo<hi)) return false;
        // Middle of the overlap in both triangles.
        double m=(lo+hi)/2;
        auto mid=[&](double s[2],double c[2][3],double* o) {
            double l=s[1]>s[0]?(m-s[0])/(s[1]-s[0]):.5;
            for(int i=0;i<3;++i) o[i]=(1-l)*c[0][i]+l*c[1][i];
        };
        mid(sp,cp,bp[0]);
        mid(sq,cq,bq[0]);
        return true;
    }

    void start_points() {
        struct T {                               // triangle t of patch l with its box; l=-1: degenerate, left out
            int l=-1,t=0;
            V3 lo{},hi{};
            void take(const T& e) {for(int k=0;k<3;++k) {lo[k]=std::min(lo[k],e.lo[k]);hi[k]=std::max(hi[k],e.hi[k]);}}
            bool apart(const T& e) const {
                for(int k=0;k<3;++k) if(hi[k]<e.lo[k] || e.hi[k]<lo[k]) return true;
                return false;
            }
        };
        double H=2*hcel;
        auto grid_cell=[&](double v){return (long long)std::floor(v/H);};
        std::vector<size_t> base{0};
        for(auto& L:patch) base.push_back(base.back()+L.tri.size());
        std::vector<T> all(base.back());
        // f(cell) for every grid cell with a part of the box of e. A cell is 20 bits per axis, enough to tell apart the
        // cells of two triangles near each other, and 3 bits: bit m if this is the lowest cell of e along axis m.
        auto cells=[&](const T& e,auto&& f) {
            if(e.l<0) return;
            std::array<long long,3> u,v;
            for(int k=0;k<3;++k) {u[k]=grid_cell(e.lo[k]);v[k]=grid_cell(e.hi[k]);}
            constexpr long long m=(1LL<<20)-1;
            for(long long x=u[0];x<=v[0];++x) for(long long y=u[1];y<=v[1];++y) for(long long z=u[2];z<=v[2];++z)
                f(std::uint64_t((x&m)<<43|(y&m)<<23|(z&m)<<3|(x==u[0])<<2|(y==u[1])<<1|(z==u[2])));
        };
        std::vector<double> far(patch.size(),0);
        std::vector<size_t> many(patch.size(),0);
        each(patch.size(),[&](size_t l) {
            const Patch& L=patch[l];
            for(auto& p:L.xyz) for(double v:p) far[l]=std::max(far[l],instr::abs(v));
            for(size_t t=0;t<L.tri.size();++t) {
                V3 a=L.xyz[L.tri[t][0]],b=L.xyz[L.tri[t][1]],c=L.xyz[L.tri[t][2]];
                if(!(norm(cross(b-a,c-a))>1e-14*S*S)) continue;
                T& e=all[base[l]+t];
                e={int(l),int(t),a,a};
                for(auto p:{b,c}) for(int k=0;k<3;++k) {e.lo[k]=std::min(e.lo[k],p[k]);e.hi[k]=std::max(e.hi[k],p[k]);}
                cells(e,[&](std::uint64_t){++many[l];});
            }
        });
        const double reach=*std::max_element(far.begin(),far.end());
        // Counting sort of the cells into buckets, straight from the triangles: this table is the largest one of the
        // whole trimming, so there is no second copy and an entry takes 12 bytes.
        struct Entry {
            std::uint32_t high,low;
            int i;
            std::uint64_t cell() const {return std::uint64_t(high)<<32|low;}
        };
        const size_t entries=std::accumulate(many.begin(),many.end(),size_t(0));
        int bits=4;
        while((size_t(4)<<bits)<entries) ++bits;
        auto bucket=[&](std::uint64_t cell){return size_t((cell>>3)*0x9E3779B97F4A7C15ULL>>(64-bits));};
        std::vector<size_t> cuts((size_t(1)<<bits)+1,0);   // bucket b: row[cuts[b]] .. row[cuts[b+1]-1]
        for(auto& e:all) cells(e,[&](std::uint64_t c){++cuts[bucket(c)];});
        for(size_t b=1;b<cuts.size();++b) cuts[b]+=cuts[b-1];
        std::vector<Entry> row(entries);
        for(size_t i=all.size();i-->0;) cells(all[i],[&](std::uint64_t c) {
            row[--cuts[bucket(c)]]={std::uint32_t(c>>32),std::uint32_t(c),int(i)};
        });
        // contact per first patch, by the number of the second: for a sweep of many patches a table of all pairs takes gigabytes.
        struct Touching {int b;const std::vector<std::pair<Mask,Mask>>* masks;};
        std::vector<std::vector<Touching>> touching(patch.size());
        for(auto& [ab,c]:contact) touching[size_t(ab.first)].push_back({ab.second,&c});
        const auto masks=[&](int a,int b)->const std::vector<std::pair<Mask,Mask>>* {
            const auto& l=touching[size_t(a)];
            const auto it=std::lower_bound(l.begin(),l.end(),b,[](const Touching& t,int n){return t.b<n;});
            return it!=l.end() && it->b==b?it->masks:nullptr;
        };
        // A starting point where triangles e and f intersect; counts the pairs examined.
        auto examine=[&](const T& e,const T& f,std::vector<Start>& out,long long& checked) {
            if(e.apart(f)) return;
            const T* p=&e;
            const T* q=&f;
            if(p->l>q->l) std::swap(p,q);
            auto& A=patch[p->l];
            auto& B=patch[q->l];
            if(p->l==q->l) {
                auto c1=A.grid_cell[p->t],c2=A.grid_cell[q->t];
                if(c1[0]>=0) {if(instr::abs(c1[0]-c2[0])<=2 && instr::abs(c1[1]-c2[1])<=2) return;}
                else if(length2(min2(A.middle[p->t],A.middle[q->t]))<3*A.magnitude) return;
            }
            if(const auto* c=masks(p->l,q->l)) for(auto [ma,mb]:*c)
                if((A.near[p->t].meets(ma) && B.near[q->t].meets(mb)) ||
                   (p->l==q->l && A.near[q->t].meets(ma) && B.near[p->t].meets(mb))) return;
            ++checked;
            V3 tp[3],tq[3];
            for(int m=0;m<3;++m) {tp[m]=A.xyz[A.tri[p->t][m]];tq[m]=B.xyz[B.tri[q->t][m]];}
            double bp[2][3],bq[2][3];
            if(beside(tp,tq,reach) || beside(tq,tp,reach) || !tritri(tp,tq,bp,bq)) return;
            V2 ua{0,0},ub{0,0};
            for(int m=0;m<3;++m) {
                ua=plus2(ua,mul2(bp[0][m],A.uv[A.tri[p->t][m]]));
                ub=plus2(ub,mul2(bq[0][m],B.uv[B.tri[q->t][m]]));
            }
            out.push_back({p->l,q->l,ua,ub});
        };
        constexpr size_t block=256;   // buckets per task
        std::vector<std::vector<Start>> part((cuts.size()-2)/block+1);
        std::vector<long long> pairs(part.size(),0);
        each(part.size(),[&](size_t task) {
            const size_t last=std::min((task+1)*block,cuts.size()-1);
            // A pair counts only in the cell of the lowest point of the overlap of its boxes: along every axis that is
            // the lowest cell of one of the two.
            // The triangles of a patch stand together in a bucket. Their common box rules out most patches at once: a small patch has as
            // many triangles as a large one, all in the same few cells.
            struct Group {size_t from,to;T box;};
            std::vector<Group> group;
            for(size_t b=task*block;b<last;++b) {
                group.clear();
                for(size_t x=cuts[b];x<cuts[b+1];++x) {
                    const T& e=all[size_t(row[x].i)];
                    if(group.empty() || group.back().box.l!=e.l) group.push_back({x,x,e});
                    group.back().to=x+1;
                    group.back().box.take(e);
                }
                for(size_t g=0;g<group.size();++g) for(size_t h=g;h<group.size();++h) {
                    const Group &G=group[g],&O=group[h];
                    if(G.box.apart(O.box)) continue;
                    for(size_t x=G.from;x<G.to;++x) {
                        const T& e=all[size_t(row[x].i)];
                        if(e.apart(O.box)) continue;
                        const std::uint64_t c=row[x].cell();
                        for(size_t y=std::max(x+1,O.from);y<O.to;++y) {
                            const std::uint64_t d=row[y].cell();
                            if((c^d)<8 && ((c|d)&7)==7) examine(e,all[size_t(row[y].i)],part[task],pairs[task]);
                        }
                    }
                }
            }
        });
        for(auto& p:part) starts.insert(starts.end(),p.begin(),p.end());
        long long checked=0;
        for(long long p:pairs) checked+=p;
        if(trace()) std::cerr<<"bounding: "<<all.size()<<" triangles, "<<checked<<" pairs, "<<starts.size()<<" starting points\n";
        // Canonical order: the curves do not depend on how the grid offered the pairs.
        std::stable_sort(starts.begin(),starts.end(),[](const Start& p,const Start& q) {
            return std::tie(p.a,p.b,p.ua[0],p.ua[1],p.ub[0],p.ub[1])<std::tie(q.a,q.b,q.ua[0],q.ua[1],q.ub[0],q.ub[1]);
        });
        shake();
    }
    // Check of order independence: WKERN_TRIM_SHUFFLE=<seed> shakes the candidate pairs (Fisher-Yates with a fixed linear
    // congruence). The solid may not depend on it.
    void shake() {
        const char* z=std::getenv("WKERN_TRIM_SHUFFLE");
        if(!z) return;
        unsigned long long r=std::strtoull(z,nullptr,10)*2862933555777941757ULL+3037000493ULL;
        for(size_t i=starts.size();i>1;--i) {
            r=r*6364136223846793005ULL+1442695040888963407ULL;
            std::swap(starts[i-1],starts[size_t((r>>33)%i)]);
        }
    }

    // ------------------------------------------------------------ following curves
    void system(const Patch& A,const Patch& B,const X4& x,V3& F,V3 J[4]) const {
        V3 pa,ua,va,pb,ub,vb;
        A.afg({x[0],x[1]},pa,ua,va);
        B.afg({x[2],x[3]},pb,ub,vb);
        F=pa-pb;
        J[0]=ua;J[1]=va;J[2]=-1*ub;J[3]=-1*vb;
    }
    // Distance in space between the two patches at x.
    static double gap(const Patch& A,const Patch& B,const X4& x) {return norm(A.f({x[0],x[1]})-B.f({x[2],x[3]}));}
    // Tangent vector in the parameters, unit speed in space.
    bool touch(const Patch& A,const Patch& B,const X4& x,X4& t) const {
        V3 F,J[4];
        system(A,B,x,F,J);
        for(int i=0;i<4;++i) {
            V3 c[3];
            int k=0;
            for(int j=0;j<4;++j) if(j!=i) c[k++]=J[j];
            t[i]=(i%2?-1:1)*det3(c[0],c[1],c[2]);
        }
        double v=norm(t[0]*J[0]+t[1]*J[1]);
        const double least=A.k->jet && B.k->jet?1e-15:1e-12;   // the noise of the derivatives
        if(!(v>least*norm(J[0])*norm(J[1])*(1+norm(J[2])*norm(J[3])))) return false;
        for(auto& c:t) c/=v;
        return true;
    }
    // Where the patches touch, the first order leaves the direction of the curve open. There it is one of the two in which both surfaces
    // curve away from their common tangent plane equally fast; the one closest to `near`. False if they do not touch at x, or only there.
    bool touching(const Patch& A,const Patch& B,const X4& x,const X4& near,X4& t) const {
        V3 F,J[4];
        system(A,B,x,F,J);
        V3 n=cross(J[0],J[1]);
        const V3 m=cross(J[2],J[3]);
        if(!(norm(n)>0) || !(norm(m)>0) || !(norm(cross(n,m))<1e-5*norm(n)*norm(m))) return false;
        n=(1/norm(n))*n;
        // u and v of B per unit of u and of v of A, in the tangent plane
        const double mm=dot(m,m);
        double to[2][2];
        for(int i=0;i<2;++i) {to[0][i]=-dot(cross(J[i],J[3]),m)/mm;to[1][i]=-dot(cross(J[2],J[i]),m)/mm;}
        // second derivatives along n, from the first ones around x
        auto bend=[&](const Patch& L,V2 p,double q[3]) {
            constexpr double h=1e-4;
            V3 y,u0,v0,u1,v1;
            L.afg({p[0]+h,p[1]},y,u1,v1);L.afg({p[0]-h,p[1]},y,u0,v0);
            q[0]=dot(n,u1-u0)/(2*h);q[1]=dot(n,v1-v0)/(2*h);
            L.afg({p[0],p[1]+h},y,u1,v1);L.afg({p[0],p[1]-h},y,u0,v0);
            q[2]=dot(n,v1-v0)/(2*h);
        };
        double a[3],b[3];
        bend(A,{x[0],x[1]},a);
        bend(B,{x[2],x[3]},b);
        auto mixed=[&](int i,int j){return b[0]*to[0][i]*to[0][j]+b[1]*(to[0][i]*to[1][j]+to[0][j]*to[1][i])+b[2]*to[1][i]*to[1][j];};
        const double p=a[0]-mixed(0,0),q=a[1]-mixed(0,1),r=a[2]-mixed(1,1),d=q*q-p*r;
        if(!(d>0)) return false;
        const double w=q>0?q+instr::sqrt(d):q-instr::sqrt(d);   // p u^2 + 2 q u v + r v^2 = 0
        double best=-1;
        for(V2 e:{V2{-w,p},V2{r,-w}}) {
            X4 c{e[0],e[1],to[0][0]*e[0]+to[0][1]*e[1],to[1][0]*e[0]+to[1][1]*e[1]};
            double cc=0,cn=0,nn=0;
            for(int i=0;i<4;++i) {cc+=c[i]*c[i];cn+=c[i]*near[i];nn+=near[i]*near[i];}
            if(!(cc>0) || !(instr::abs(cn)/instr::sqrt(cc*nn)>best)) continue;
            best=instr::abs(cn)/instr::sqrt(cc*nn);
            for(int i=0;i<4;++i) t[i]=c[i]*((cn<0?-1:1)/instr::sqrt(cc));
        }
        return best>.95;
    }
    // Newton with three equations and a linear side condition c.x = c0. Levenberg-Marquardt for the same system: where
    // two patches almost touch or a patch degenerates the Jacobian is ill-conditioned; the error in space still stays
    // small.
    bool newton_lm(const Patch& A,const Patch& B,X4& x,const X4& c,double c0) const {
        auto rest=[&](const X4& y,std::array<double,4>& r,std::array<std::array<double,4>,4>* M) {
            V3 F,J[4];
            if(M) system(A,B,y,F,J);
            else F=A.f({y[0],y[1]})-B.f({y[2],y[3]});
            double g=-c0;
            for(int j=0;j<4;++j) g+=c[j]*y[j];
            for(int i=0;i<3;++i) r[i]=F[i];
            r[3]=g*S;
            if(M) {
                for(int i=0;i<3;++i) for(int j=0;j<4;++j) (*M)[i][j]=J[j][i];
                for(int j=0;j<4;++j) (*M)[3][j]=c[j]*S;
            }
            return F;
        };
        std::array<double,4> r;
        std::array<std::array<double,4>,4> M;
        rest(x,r,&M);
        auto sum=[](const std::array<double,4>& r){double q=0;for(double v:r) q+=v*v;return q;};
        double e=sum(r),lambda=-1;
        for(int it=0;it<200;++it) {
            std::array<std::array<double,4>,4> N{};
            std::array<double,4> g{},d;
            for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
                for(int k=0;k<4;++k) N[i][j]+=M[k][i]*M[k][j];
            }
            for(int i=0;i<4;++i) for(int k=0;k<4;++k) g[i]-=M[k][i]*r[k];
            if(lambda<0) {lambda=0;for(int i=0;i<4;++i) lambda=std::max(lambda,N[i][i]);lambda*=1e-8;}
            for(int i=0;i<4;++i) N[i][i]+=lambda;
            if(!loose<4>(N,g,d)) {lambda*=10;continue;}
            X4 y=x;
            for(int j=0;j<4;++j) y[j]+=d[j];
            std::array<double,4> ry;
            rest(y,ry,nullptr);
            double ey=sum(ry);
            if(ey<e) {
                x=y;e=ey;lambda*=.2;
                rest(x,r,&M);
                if(instr::sqrt(e)<1e-12*S) break;
            } else {
                lambda*=10;
                if(lambda>1e30) break;
            }
        }
        std::array<double,4> rr;
        V3 F=rest(x,rr,nullptr);
        return norm(F)<1e-11*S && instr::abs(rr[3])<1e-9*S;
    }
    bool newton(const Patch& A,const Patch& B,X4& x,const X4& c,double c0,int max=30) const {
        for(int it=0;it<max;++it) {
            V3 F,J[4];
            system(A,B,x,F,J);
            std::array<std::array<double,4>,4> M;
            std::array<double,4> r,d;
            for(int i=0;i<3;++i) {
                for(int j=0;j<4;++j) M[i][j]=J[j][i];
                r[i]=-F[i];
            }
            double g=-c0;
            for(int j=0;j<4;++j) {M[3][j]=c[j];g+=c[j]*x[j];}
            r[3]=-g;
            if(!loose<4>(M,r,d)) return false;
            double large=0;
            for(double v:d) large=std::max(large,instr::abs(v));
            double s=large>.05?.05/large:1;
            for(int j=0;j<4;++j) x[j]+=s*d[j];
            if(s==1 && large<1e-14) break;
        }
        return gap(A,B,x)<1e-11*S;
    }
    // The point of both patches near x, by damped steps of least length (Levenberg-Marquardt). Where a direction leaves the gap unchanged to
    // rounding (the middle of the pair near a flat swallowtail), x keeps its place in that direction.
    bool nearest(const Patch& A,const Patch& B,X4& x) const {
        double g=gap(A,B,x),lambda=-1;
        for(int it=0;it<100 && g>1e-13*S && !(lambda>1e30);++it) {
            V3 F,J[4];
            system(A,B,x,F,J);
            std::array<std::array<double,3>,3> M{};
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<4;++k) M[i][j]+=J[k][i]*J[k][j];
            if(lambda<0) lambda=1e-8*std::max({M[0][0],M[1][1],M[2][2]});
            for(int i=0;i<3;++i) M[i][i]+=lambda;
            std::array<double,3> r{-F[0],-F[1],-F[2]},y;
            X4 next=x;
            if(loose<3>(M,r,y)) for(int k=0;k<4;++k) next[k]+=J[k][0]*y[0]+J[k][1]*y[1]+J[k][2]*y[2];
            const double now=gap(A,B,next);
            if(now<g) {x=next;g=now;lambda*=.1;}
            else lambda*=10;
        }
        return g<1e-11*S;
    }
    // Shortest Newton step to the intersection curve.
    bool to(const Patch& A,const Patch& B,X4& x) const {
        for(int it=0;it<40;++it) {
            V3 F,J[4];
            system(A,B,x,F,J);
            if(norm(F)<1e-13*S) return true;
            std::array<std::array<double,3>,3> M;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                M[i][j]=0;
                for(int k=0;k<4;++k) M[i][j]+=J[k][i]*J[k][j];
            }
            std::array<double,3> r{-F[0],-F[1],-F[2]},y;
            if(!loose<3>(M,r,y)) return false;
            X4 d;
            double large=0;
            for(int k=0;k<4;++k) {d[k]=J[k][0]*y[0]+J[k][1]*y[1]+J[k][2]*y[2];large=std::max(large,instr::abs(d[k]));}
            double s=large>.05?.05/large:1;
            for(int k=0;k<4;++k) x[k]+=s*d[k];
            if(s==1 && large<1e-15) break;
        }
        return gap(A,B,x)<1e-11*S;
    }
    V3 point(const Patch& A,const X4& x) const {return A.f({x[0],x[1]});}
    // Gauss-Newton: the point of patch L closest to p.
    V2 project_patch(const Patch& L,V3 p,V2 u) const {
        for(int it=0;it<30;++it) {
            V3 x,fu,fv;
            L.afg(u,x,fu,fv);
            V3 r=p-x;
            double a=dot(fu,fu),b=dot(fu,fv),c=dot(fv,fv),d=a*c-b*b;
            if(!(d>0)) break;
            double e=dot(fu,r),f=dot(fv,r);
            V2 du{(c*e-b*f)/d,(a*f-b*e)/d};
            u=plus2(u,du);
            if(length2(du)<1e-15) break;
        }
        return u;
    }
    // Whether the chord between two places of A and B lies on both patches, as closely as a curve of theirs has to.
    bool on_both(const Patch& A,const Patch& B,const X4& from,const X4& to) const {
        for(int k=1;k<8;++k) {
            X4 y;
            for(int m=0;m<4;++m) y[size_t(m)]=from[size_t(m)]+(to[size_t(m)]-from[size_t(m)])*k/8;
            if(!(gap(A,B,y)<1e-11*S)) return false;
        }
        return true;
    }
    // Two given patches that touch in a corner they share: where the way from z to that corner lies on both, z is that corner.
    bool shared_corner(int a,int b,X4& z) const {
        if(a==b) return false;
        const Patch &A=patch[size_t(a)],&B=patch[size_t(b)];
        for(int h=0;h<A.n();++h) for(int g=0;g<B.n();++g) {
            const X4 c{A.dom[size_t(h)][0],A.dom[size_t(h)][1],B.dom[size_t(g)][0],B.dom[size_t(g)][1]};
            if(length2(min2(at2(z,0),at2(c,0)))>.05 || length2(min2(at2(z,1),at2(c,1)))>.05) continue;
            if(!(norm(A.angle3[size_t(h)]-B.angle3[size_t(g)])<1e-10*S) || !on_both(A,B,z,c)) continue;
            z=c;
            return true;
        }
        return false;
    }
    // An end point close to a corner of a domain lies in that corner.
    void vertex(int a,int b,X4& z) const {
        if(given && shared_corner(a,b,z)) return;
        for(int part=0;part<2;++part) {
            const Patch& L=patch[part?b:a];
            const Patch& O=patch[part?a:b];
            V2 u{z[2*part],z[2*part+1]};
            for(int h=0;h<L.n();++h) {
                // A corner shared by both patches is certainly a point of the curve. If the curve runs into it
                // tangentially, the end is determined only to the root of the rounding error and depends on where
                // following began: the capture radius is ample there (far below the cell of the mesh, which does not
                // separate two branches).
                const double du=length2(min2(u,L.dom[h]));
                if(du>1e-6) {
                    // Between given neighbors shared_corner has looked whether the curve runs on into the corner. If not, it passes by.
                    if(given || du>1e-3) continue;
                    bool shared=false;
                    V2 w{z[2*(1-part)],z[2*(1-part)+1]};
                    for(int g=0;g<O.n();++g) if(length2(min2(w,O.dom[g]))<1e-3 && norm(O.angle3[g]-L.angle3[h])<1e-10*S &&
                                                !(a==b && g==h)) shared=true;
                    if(!shared || !(norm(L.f(u)-L.angle3[h])<1e-5*S)) continue;
                }
                V3 p=L.angle3[h];
                V2 o{z[2*(1-part)],z[2*(1-part)+1]};
                V2 q=o;
                bool fixed=false;
                for(int g=0;g<O.n();++g) if(length2(min2(o,O.dom[g]))<(du>1e-6?1e-3:1e-6) && norm(O.angle3[g]-p)<1e-10*S) {q=O.dom[g];fixed=true;}
                if(!fixed) q=project_patch(O,p,o);
                if(!(norm(O.f(q)-p)<1e-10*S)) continue;
                z[2*part]=L.dom[h][0];z[2*part+1]=L.dom[h][1];
                z[2*(1-part)]=q[0];z[2*(1-part)+1]=q[1];
                return;
            }
        }
    }
    bool inner(int a,int b,const X4& x) const {
        return patch[a].contains({x[0],x[1]}) && patch[b].contains({x[2],x[3]});
    }

    // The curve runs to side z of a patch that has collapsed to a point: it ends at that point. The place along that
    // side follows from two points on parallel lines just before it (Richardson); x lies inside, z is the estimate.
    bool pole_tip(int a,int b,const X4& x,const X4& z,int part,int zz,std::vector<X4>& out,Cut::End& end) const {
        const Patch& A=patch[a];
        const Patch& B=patch[b];
        const Patch& L=part?B:A;
        const Patch& O=part?A:B;
        V3 P=L.angle3[zz];
        V2 s0=L.dom[zz],s1=L.dom[(zz+1)%L.n()],d=min2(s1,s0);
        X4 c{0,0,0,0};
        c[2*part]=-d[1];c[2*part+1]=d[0];
        double c00=-d[1]*s0[0]+d[0]*s0[1];
        // Points on lines that approach the pole by halving: near the pole the place along the side is
        // ill-conditioned, the dense row keeps the guide accurate enough for Newton.
        double sp[2];
        int n=0;
        X4 q=x;
        std::vector<X4> row;
        const double bx=L.inner(zz,{x[2*part],x[2*part+1]});
        double e0=std::min(1e-3,.5*bx);
        // If x is far from the pole, first halving steps from x with a predictor: that keeps the row on the same
        // branch (near the pole two branches meet; a jump from x to e0 can land on the other one).
        std::vector<X4> before;
        std::vector<std::pair<double,X4>> hist{{bx,x}};
        // Predictor: the tangent at x, then linear through the last two points.
        X4 tx;
        double vx=0;
        if(touch(A,B,x,tx)) vx=kr2(d,{tx[2*part],tx[2*part+1]})/length2(d);
        auto predict=[&](double eps) {
            X4 p=hist.back().second;
            if(hist.size()>=2) {
                const auto& [ea,xa]=hist[hist.size()-2];
                const auto& [eb,xb]=hist.back();
                for(int m=0;m<4;++m) p[m]=xb[m]+(xb[m]-xa[m])*(eps-eb)/(eb-ea);
            } else if(instr::abs(vx)>1e-12) for(int m=0;m<4;++m) p[m]+=tx[m]*(eps-bx)/vx;
            return p;
        };
        // A step counts only if Newton stays close to the prediction (within a quarter of the step); otherwise a
        // shorter step, up to three times.
        auto step=[&](double eps,X4& p) {
            for(int trial=0;trial<4;++trial) {
                p=predict(eps);
                const X4 p0=p,&q=hist.back().second;
                bool ok=newton(A,B,p,c,c00+eps*length2(d));
                if(!ok) {p=p0;ok=newton_lm(A,B,p,c,c00+eps*length2(d));}
                double off=0,st=0;
                for(int m=0;m<4;++m) {off+=(p[m]-p0[m])*(p[m]-p0[m]);st+=(p0[m]-q[m])*(p0[m]-q[m]);}
                if(ok && off<=.0625*st && O.contains({p[2*(1-part)],p[2*(1-part)+1]},1e-7)) return eps;
                eps=.5*(eps+hist.back().first);
            }
            return -1.;
        };
        for(double target=.5*bx;target>1.5*e0;) {
            X4 p;
            double eps=step(target,p);
            // If a step fails the row stops here: the points so far lie on the branch.
            if(!(eps>0)) break;
            before.push_back(p);
            hist.push_back({eps,p});
            if(eps==target) target*=.5;
        }
        q=hist.back().second;
        for(int i=0;i<16 && e0>0 && before.size()+row.size()<3;++i) {
            double eps=e0*std::ldexp(1.,-i);
            X4 p;
            if(!before.empty() || !row.empty() || instr::abs(vx)>1e-12) {
                // with predictor and check on the branch, like the row above
                double e=step(eps,p);
                if(!(e>0)) break;
                eps=e;
            } else {
                p=predict(eps);
                if(!newton(A,B,p,c,c00+eps*length2(d))) break;
            }
            if(!row.empty()) {
                // If both patches are degenerate at the pole (a corner of one on the pole of the other), the system is
                // ill-conditioned there: stop at a jump.
                double dd=0;
                for(int m=0;m<4;++m) dd+=(p[m]-q[m])*(p[m]-q[m]);
                if(!(instr::sqrt(dd)<8*eps*std::max(1.,length2(d)))) break;
            }
            q=p;
            row.push_back(q);
            hist.push_back({eps,q});
            V2 u{q[2*part],q[2*part+1]};
            sp[0]=sp[1];
            sp[1]=in2(min2(u,s0),d)/in2(d,d);
            ++n;
        }
        bool good=n>=2;
        double sl;
        // With three points: the place along the side is smooth in the distance to the pole. Keep only the three
        // furthest points of the row (closer to the pole Newton determines it badly: the patches almost touch there)
        // and extrapolate quadratically; between them and the pole the curve follows from Lagrange in the distance
        // (end.polynomial), because branches meet at the pole and Newton from a guide can jump to another one there.
        const bool polynomial=before.size()+row.size()>=3;
        if(polynomial) {
            std::vector<double> e3;
            std::vector<double> s3;
            row.insert(row.begin(),before.begin(),before.end());
            row.resize(3);
            for(int i=0;i<3;++i) {
                e3.push_back(hist[size_t(i)+1].first);
                V2 u{row[size_t(i)][2*part],row[size_t(i)][2*part+1]};
                s3.push_back(in2(min2(u,s0),d)/in2(d,d));
            }
            sl=lagrange0(e3,s3);
        }
        else if(good) sl=2*sp[1]-sp[0];
        else sl=in2(min2({z[2*part],z[2*part+1]},s0),d)/in2(d,d);
        sl=std::clamp(sl,0.,1.);
        V2 uo=project_patch(O,P,{z[2*(1-part)],z[2*(1-part)+1]});
        if(!(norm(O.f(uo)-P)<1e-9*S) || !O.contains(uo,1e-7)) return false;
        V2 ul=L.side(zz,sl);
        X4 zf;
        zf[2*part]=ul[0];zf[2*part+1]=ul[1];
        zf[2*(1-part)]=uo[0];zf[2*(1-part)+1]=uo[1];
        vertex(a,b,zf);
        out.insert(out.end(),row.begin(),row.end());
        out.push_back(zf);
        end={part?b:a,zz,sl};
        if(polynomial) {end.touch=3;end.polynomial=true;}
        return true;
    }

    // Normal du x dv with a fixed sense: the outward normal of the patch if there is one, otherwise the normal at a
    // fixed point.
    double sense(const Patch& L,V2 p,V3 ref) const {
        V3 y,fu,fv;
        L.afg(p,y,fu,fv);
        return dot(cross(fu,fv),L.k->outer?L.k->outer(p[0],p[1]):ref);
    }
    // As sense, with fourth-order derivatives (step 1e-4): J becomes zero in a fold and must be determined there far
    // below the noise of afg (1e-8).
    double sense4(const Patch& L,V2 p,V3 ref) const {
        if(L.k->jet) return sense(L,p,ref);
        constexpr double h=1e-4;
        auto d=[&](V2 e) {
            const V3 a=L.f(plus2(p,e)),b=L.f(min2(p,e)),c=L.f(plus2(p,mul2(2,e))),f=L.f(min2(p,mul2(2,e)));
            return (1/(12*h))*(8*(a-b)-(c-f));
        };
        const V3 fu=d({h,0}),fv=d({0,h});
        return dot(cross(fu,fv),L.k->outer?L.k->outer(p[0],p[1]):ref);
    }
    // A curve runs to side z of patch L1 (part of the pair a, b), which L1 shares with side z2 of patch l2 and along
    // which both patches touch, and ends there at the end of an edge of regression of one of them: the fold (J = (du x
    // dv).n = 0) meets the side. The system is then ill-conditioned already at an ample distance from the side (the
    // patches touch, and the mirrored branch on the other side of the fold is close). Therefore:
    // - a row of points on lines parallel to the side, halving from x, with a predictor, and only as long as Newton
    //   stays close to the prediction and the normal of both patches keeps its sense (same branch);
    // - the end exactly from F = 0 and J = 0 together on the side: in (s1, s2), the places along both sides, J(s) = 0
    //   for the patch that folds and the component of L1(s1) - L2(s2) along the side (the sides coincide in space).
    //   Newton, then the Krawczyk test (exact/krawczyk.h) for existence and uniqueness in a box around the root.
    // Returns the three furthest points of the row (furthest first) and s1, s2.
    bool fold_end(int a,int b,const X4& x,int part,int z,int l2,int z2,std::vector<X4>& row3,double& s1,double& s2) {
        const Patch& A=patch[a];
        const Patch& B=patch[b];
        const Patch& L1=part?B:A;
        const Patch& L2=patch[l2];
        V2 a0=L1.dom[z],dz=min2(L1.dom[(z+1)%L1.n()],a0);
        const double ld=length2(dz);
        X4 c{0,0,0,0};
        c[2*part]=-dz[1];c[2*part+1]=dz[0];
        const double c00=-dz[1]*a0[0]+dz[0]*a0[1];
        const double b0=L1.inner(z,{x[2*part],x[2*part+1]});
        if(!(b0>0)) return false;
        // sense of the normal of both patches at x
        V3 ref[2];
        double sense0[2];
        for(int d=0;d<2;++d) {
            const Patch& M=d?B:A;
            V3 y,fu,fv;
            M.afg({x[2*d],x[2*d+1]},y,fu,fv);
            ref[d]=cross(fu,fv);
            sense0[d]=sense(M,{x[2*d],x[2*d+1]},ref[d]);
            if(!(sense0[d]!=0)) return false;
        }
        X4 tx;
        double vx=0;
        if(touch(A,B,x,tx)) vx=kr2(dz,{tx[2*part],tx[2*part+1]})/ld;
        std::vector<std::pair<double,X4>> hist{{b0,x}};
        auto predict=[&](double eps) {
            X4 p=hist.back().second;
            if(hist.size()>=2) {
                const auto& [ea,xa]=hist[hist.size()-2];
                const auto& [eb,xb]=hist.back();
                for(int m=0;m<4;++m) p[m]=xb[m]+(xb[m]-xa[m])*(eps-eb)/(eb-ea);
            } else if(instr::abs(vx)>1e-12) for(int m=0;m<4;++m) p[m]+=tx[m]*(eps-b0)/vx;
            return p;
        };
        auto step=[&](double eps,X4& p) {
            for(int trial=0;trial<4;++trial) {
                p=predict(eps);
                const X4 p0=p,&q=hist.back().second;
                bool ok=newton(A,B,p,c,c00+eps*ld);
                if(!ok) {p=p0;ok=newton_lm(A,B,p,c,c00+eps*ld);}
                double off=0,st=0;
                for(int m=0;m<4;++m) {off+=(p[m]-p0[m])*(p[m]-p0[m]);st+=(p0[m]-q[m])*(p0[m]-q[m]);}
                bool branch=ok && off<=.0625*st && A.contains({p[0],p[1]},1e-9) && B.contains({p[2],p[3]},1e-9);
                for(int d=0;d<2 && branch;++d) if(!(sense(d?B:A,{p[2*d],p[2*d+1]},ref[d])*sense0[d]>0)) branch=false;
                if(branch) return eps;
                eps=.5*(eps+hist.back().first);
            }
            return -1.;
        };
        for(double target=.5*b0;hist.size()<4;target*=.5) {
            X4 p;
            const double eps=step(target,p);
            if(!(eps>0)) return false;
            hist.push_back({eps,p});
            target=eps;
        }
        // three furthest points of the row (without x), place along both sides
        std::vector<double> e3,p1,p2;
        V2 a2=L2.dom[z2],d2=min2(L2.dom[(z2+1)%L2.n()],a2);
        const int o=1-part;
        for(size_t i=1;i<=3;++i) {
            const X4& p=hist[i].second;
            e3.push_back(hist[i].first);
            p1.push_back(in2(min2({p[2*part],p[2*part+1]},a0),dz)/in2(dz,dz));
            p2.push_back(in2(min2({p[2*o],p[2*o+1]},a2),d2)/in2(d2,d2));
        }
        const double sv=std::clamp(lagrange0(e3,p1),0.,1.),tv=std::clamp(lagrange0(e3,p2),0.,1.);
        // which patch folds: sign change of J along the side in a window around the estimate
        const double w1=std::min(.25,2*e3[0]/ld);
        double w2=instr::abs(p2[0]-tv);
        for(double q:p2) w2=std::max(w2,2*instr::abs(q-tv));
        w2=std::min(.25,std::max(w2,w1));
        auto Jz=[&](const Patch& L,int zz,double s,V3 r){return sense4(L,L.side(zz,s),r);};
        auto swap_ends=[&](const Patch& L,int zz,double m,double w,double& r,V3& n0) {
            double lo=std::max(0.,m-w),hi=std::min(1.,m+w);
            V3 y,fu,fv;
            L.afg(L.side(zz,lo),y,fu,fv);
            n0=cross(fu,fv);
            if(!(Jz(L,zz,lo,n0)*Jz(L,zz,hi,n0)<0)) return false;
            for(int i=0;i<60;++i) {
                const double mm=.5*(lo+hi);
                if(Jz(L,zz,mm,n0)*Jz(L,zz,lo,n0)>0) lo=mm; else hi=mm;
            }
            r=.5*(lo+hi);
            return true;
        };
        double r1=0,r2=0;
        V3 n1,n2;
        const bool v1=swap_ends(L1,z,sv,w1,r1,n1),v2=swap_ends(L2,z2,tv,w2,r2,n2);
        if(v1==v2) return false;
        // F = 0 and J = 0 on the side
        const Patch& LV=v1?L1:L2;
        const int zv=v1?z:z2;
        const V3 nv=v1?n1:n2;
        double j_scale;
        {
            V3 y,fu,fv;
            LV.afg(LV.side(zv,v1?r1:r2),y,fu,fv);
            j_scale=norm(fu)*norm(fv);
            if(!(j_scale>0)) return false;
        }
        auto g=[&](const certain::Vec<2>& y) {
            // y[0] along the side of L1, y[1] along that of L2
            const V3 q1=L1.f(L1.side(z,y[0])),q2=L2.f(L2.side(z2,y[1]));
            const double hz=1e-6;
            const V3 t2=L2.f(L2.side(z2,y[1]+hz))-L2.f(L2.side(z2,y[1]-hz));
            const double jv=Jz(LV,zv,v1?y[0]:y[1],nv)/j_scale;
            return certain::Vec<2>{jv,dot(q1-q2,t2)/norm(t2)};
        };
        certain::Vec<2> y{v1?r1:project(L1,z,L2.f(L2.side(z2,r2))).first,v1?project(L2,z2,L1.f(L1.side(z,r1))).first:r2};
        if(!certain::newton<2>(g,y,1e-5,.01,1e-10)) return false;
        if(!(y[0]>=0 && y[0]<=1 && y[1]>=0 && y[1]<=1)) return false;
        if(!(norm(L1.f(L1.side(z,y[0]))-L2.f(L2.side(z2,y[1])))<1e-9*S)) return false;
        if(!certain::krawczyk<2>(g,y,1e-6,1e-5,1e-8)) return false;
        s1=y[0];s2=y[1];
        row3.clear();
        for(size_t i=1;i<=3;++i) row3.push_back(hist[i].second);
        return true;
    }

    // How far a point of the curve of A and B shifts in the parameters, at a fixed distance to side z of patch `part`, if the patches lie a
    // little apart: `shared` times S, what given neighbors may differ along their common side.
    static constexpr double shared=1e-10;
    double slack(const Patch& A,const Patch& B,const X4& x,int part,int z) const {
        V3 F,J[4];
        system(A,B,x,F,J);
        const Patch& L=part?B:A;
        const V2 d=min2(L.dom[size_t((z+1)%L.n())],L.dom[size_t(z)]);
        const V3 n=cross(J[0],J[1]);
        const double l=norm(n);
        if(!(l>0)) return 1e300;
        std::array<std::array<double,4>,4> M{};
        std::array<double,4> r{},e;
        for(int i=0;i<3;++i) {
            for(int j=0;j<4;++j) M[i][j]=J[j][i];
            r[i]=shared*S*n[i]/l;
        }
        M[3][2*part]=-d[1];M[3][2*part+1]=d[0];
        if(!loose<4>(M,r,e)) return 1e300;
        double most=0;
        for(double q:e) most=std::max(most,instr::abs(q));
        return most;
    }
    // The side of a that is given to be a side of b, or -1.
    int common_side(int a,int b) const {
        int z=-1;
        for(int k=0;k<patch[size_t(a)].n();++k) if(patch[size_t(a)].k->across[size_t(k)][0]==b) z=k;
        return z;
    }
    // Where the misfit of two neighbors moves their curve by more than the distance to their common side (z of a), in both, a point of it says
    // nothing any more: there the misfit alone makes curves, and they run along that side.
    bool says_nothing(int a,int b,int z,const X4& y) const {
        const Patch &A=patch[size_t(a)],&B=patch[size_t(b)];
        const int other=neighbor.at({a,z}).second;
        return slack(A,B,y,0,z)>A.inner(z,at2(y,0)) && slack(A,B,y,1,other)>B.inner(other,at2(y,1));
    }
    // Two given neighbors along a smooth seam meet in a curve that ends on that seam: where the fold of one of them (J = 0) reaches it. Near the
    // end the patches lie closer together, by the third power of the distance, than given neighbors meet, and then the system says
    // nothing about the curve (slack). So the end comes from J = 0 along the seam, and between it and the last points that are certain
    // the curve is a polynomial in the distance to the seam in the patch that folds: there it leaves the seam at an angle, in the other
    // patch it hugs the seam, and there its place is the foot point. x: the last certain point; first: where following began. farther: look from
    // ever farther away, where the misfit of the patches along the seam moves the curve less, until the points head for the fold. only: they
    // need not if it is the only fold on that side and the piece up to it lies on both patches as closely as given neighbors meet: then the
    // misfit accounts for all of the miss. False otherwise.
    static V2 at2(const X4& y,int part) {return {y[2*part],y[2*part+1]};}
    // y with its place in the other patch than `part` moved to the foot point, plus `apart`.
    X4 on_other(int part,X4 y,const Patch& A,const Patch& B,V2 apart={0,0}) const {
        const int o=1-part;
        const V2 u=project_patch(part?A:B,(part?B:A).f({y[2*part],y[2*part+1]}),{y[2*o],y[2*o+1]});
        y[2*o]=u[0]+apart[0];y[2*o+1]=u[1]+apart[1];
        return y;
    }
    bool seam_end(int a,int b,const X4& first,const X4& x,std::vector<X4>& out,Cut::End& end,bool farther=false,bool only=false) const {
        const Patch& A=patch[a];
        const Patch& B=patch[b];
        for(int part=0;part<2;++part) {
            const int l=part?b:a,o=1-part;
            const Patch& L=patch[l];
            for(int z=0;z<L.n();++z) {
                const auto it=neighbor.find({l,z});
                if(it==neighbor.end() || it->second.first!=(part?a:b)) continue;
                auto distance=[&](const X4& y){return L.inner(z,{y[2*part],y[2*part+1]});};
                for(double low=distance(x);low>0 && 1.5*low<.9*distance(first);low=farther?2*low:0) {
                const double high=std::min(3*low,.9*distance(first));
                // points at distances from low to high
                constexpr int m=6;
                const V2 a0=L.dom[size_t(z)],dz=min2(L.dom[size_t((z+1)%L.n())],a0);
                const double ld=length2(dz),c00=-dz[1]*a0[0]+dz[0]*a0[1];
                X4 c{0,0,0,0};
                c[2*part]=-dz[1];c[2*part+1]=dz[0];
                std::vector<double> e;
                std::vector<X4> row;
                bool good=true;
                for(int k=0;k<m && good;++k) {
                    const double eps=low+(high-low)*k/(m-1);
                    X4 y=x;
                    if(k>1) for(int q=0;q<4;++q) y[q]=row[size_t(k-1)][q]+(row[size_t(k-1)][q]-row[size_t(k-2)][q]);
                    else if(k) y=row[0];
                    good=newton(A,B,y,c,c00+eps*ld) && inner(a,b,y);
                    e.push_back(eps);
                    row.push_back(y);
                }
                if(!good) continue;
                const X4 aim=lagrange(e,row,0.);
                // the zero of J on the side nearest to where the row heads for
                V3 ref,fu,fv;
                L.afg({x[2*part],x[2*part+1]},ref,fu,fv);
                ref=cross(fu,fv);
                auto J=[&](double s){return sense(L,L.side(z,s),ref);};
                const double at=in2(min2({aim[2*part],aim[2*part+1]},a0),dz)/(ld*ld);
                double root=-1;
                int folds=0;
                constexpr int n=128;
                double before=J(0);
                for(int k=1;k<=n;++k) {
                    const double now=J(double(k)/n);
                    if((now<0)!=(before<0)) {
                        ++folds;
                        double lo=double(k-1)/n,hi=double(k)/n;
                        for(int i=0;i<60;++i) {const double mid=.5*(lo+hi);((J(mid)<0)==(before<0)?lo:hi)=mid;}
                        if(root<0 || instr::abs(.5*(lo+hi)-at)<instr::abs(root-at)) root=.5*(lo+hi);
                    }
                    before=now;
                }
                if(trace()) std::cerr<<"seam end "<<a<<" x "<<b<<": side "<<z<<" of "<<l<<", row from "<<low<<" to "<<high<<" heads for "<<at<<", fold at "<<root<<"\n";
                const bool aims=instr::abs(root-at)*ld<.25*low;
                if(root<0 || !(aims || (only && folds==1))) continue;
                const V2 u=L.side(z,root),v=patch[it->second.first].side(it->second.second,1-root);
                X4 tip;
                for(int q=0;q<2;++q) {tip[2*part+q]=u[q];tip[2*o+q]=v[q];}
                e.insert(e.begin(),0.);
                row.insert(row.begin(),tip);
                V2 apart=min2(v,at2(on_other(part,tip,A,B),o));
                auto between=[&](double eps){return on_other(part,lagrange(e,row,eps),A,B,mul2(1-eps/high,apart));};
                for(int k=1;k<=16 && good;++k) {
                    const X4 q=between(high*k/17);
                    good=gap(A,B,q)<(aims?1e-9:shared)*S && (aims || inner(a,b,q));
                }
                if(!good) continue;
                while(!out.empty() && distance(out.back())<1.02*high) out.pop_back();
                out.insert(out.end(),row.rbegin(),row.rend());
                end={l,z,root,m};
                end.polynomial=end.hugs=true;
                end.apart=apart;
                return true;
                }
            }
        }
        return false;
    }

    bool seam_end_far(int a,int b,const X4& first,const X4& x,std::vector<X4>& out,Cut::End& end) const {
        return seam_end(a,b,first,x,out,end,true) || seam_end(a,b,first,x,out,end,true,true);
    }

    // Whether two patches touch in a corner, from their normals there. These carry the misfit of the patches, magnified by the square of the
    // degree over a short side. This chooses the route to the end of a curve, not whether it holds: corner_end checks its row against both.
    static bool touch_in_corner(V3 na,V3 nb) {return !(norm(cross(na,nb))>1e-3*norm(na)*norm(nb));}
    // Two given patches that share a corner and touch there: their curve ends in it, for both pass through it. But the direction in which
    // they do is only as good as their accuracy over the angle between them, which vanishes there, so the solved curve passes beside the
    // corner, perhaps outside its patch. The last piece is therefore a polynomial through certain points and the corner, in the distance to
    // the side of the corner that the curve leaves most steeply; in the other patch it is the foot point. x: the last certain point;
    // first: where following began; za, zb: the corner. False if the patches cross there, or the certain points do not head for it.
    bool corner_end(int a,int b,const X4& first,const X4& x,int za,int zb,std::vector<X4>& out,Cut::End& end) const {
        const Patch &A=patch[size_t(a)],&B=patch[size_t(b)];
        const V2 ca=A.dom[size_t(za)],cb=B.dom[size_t(zb)];
        const X4 tip{ca[0],ca[1],cb[0],cb[1]};
        const V3 na=outward(A,ca),nb=outward(B,cb);
        if(!touch_in_corner(na,nb)) return false;
        struct Way {double steep;int part,z;double s;};
        std::vector<Way> ways;
        for(int part=0;part<2;++part) for(int before=0;before<2;++before) {
            const Patch& L=part?B:A;
            const int corner=part?zb:za,z=before?(corner+L.n()-1)%L.n():corner;
            ways.push_back({L.inner(z,at2(x,part))/std::max(length2(min2(at2(x,part),L.dom[size_t(corner)])),1e-300),part,z,double(before)});
        }
        std::stable_sort(ways.begin(),ways.end(),[](const Way& p,const Way& q) {return p.steep>q.steep;});
        const auto [steep,part,z,s]=ways.front();
        const Patch& L=part?B:A;
        auto distance=[&](const X4& y) {return L.inner(z,at2(y,part));};
        const V2 a0=L.dom[size_t(z)],d=min2(L.dom[size_t((z+1)%L.n())],a0);
        X4 c{0,0,0,0};
        c[size_t(2*part)]=-d[1];c[size_t(2*part+1)]=d[0];
        constexpr int m=6;
        // The closest points that still are certain: they miss the corner by less than a tenth of their distance.
        for(double low=distance(x)/16;low>0 && 1.5*low<.9*distance(first);low*=2) {
            const double high=std::min(3*low,.9*distance(first));
            std::vector<double> e{0.};
            std::vector<X4> row{tip};
            X4 y;
            for(size_t q=0;q<4;++q) y[q]=tip[q]+(x[q]-tip[q])*low/distance(x);
            for(int k=0;k<m;++k) {
                const double eps=low+(high-low)*k/(m-1);
                if(k>1) for(size_t q=0;q<4;++q) y[q]=2*row[size_t(k)][q]-row[size_t(k-1)][q];
                if(!newton(A,B,y,c,-d[1]*a0[0]+d[0]*a0[1]+eps*length2(d)) || !inner(a,b,y)) break;
                e.push_back(eps);
                row.push_back(y);
            }
            if(row.size()!=m+1) continue;
            const X4 aim=lagrange(std::vector<double>(e.begin()+1,e.end()),std::vector<X4>(row.begin()+1,row.end()),0.);
            double miss=0;
            for(size_t q=0;q<4;++q) miss=std::max(miss,instr::abs(aim[q]-tip[q]));
            if(trace()) std::cerr<<"corner end "<<a<<" x "<<b<<": row from "<<low<<" to "<<high<<" misses the corner by "<<miss<<"\n";
            if(!(miss<.1*low)) continue;
            bool good=true;
            for(int k=1;k<=16 && good;++k) {
                const X4 q=on_other(part,lagrange(e,row,high*k/17),A,B);
                good=gap(A,B,q)<1e-12*S && inner(a,b,q);
            }
            if(!good) continue;
            while(!out.empty() && distance(out.back())<1.02*high) out.pop_back();
            out.insert(out.end(),row.rbegin(),row.rend());
            end={part?b:a,z,s,m};
            end.polynomial=end.hugs=true;
            return true;
        }
        return false;
    }

    // A curve that cannot be followed any farther from x, a place that certainly lies inside, may end there: all of its visible part borders the
    // result, where the depth is zero. It could come to light again only at a triple point; there two other edges would miss their third, and
    // the shell would not close.
    bool hidden_end(const Patch& A,const X4& x,Cut::End& end) const {
        double hint=unknown;
        if(!given || !command.choose || verdict(A,at2(x,0),hint)!=-1) return false;
        end=Cut::End{};
        return end.hidden=true;
    }
    // Such a curve that nowhere comes to light borders nothing.
    bool all_hidden(const Cut& s) const {
        double hint=unknown;
        return (s.end[0].hidden || s.end[1].hidden) &&
               std::all_of(s.x.begin(),s.x.end(),[&](const X4& y) {return verdict(patch[size_t(s.a)],at2(y,0),hint)==-1;});
    }
    static bool pinched(const Patch& L,V2 at) {
        V3 p,fu,fv;
        L.afg(at,p,fu,fv);
        return norm(cross(fu,fv))<1e-4*norm(fu)*norm(fv);
    }
    // Where an edge moves along itself its strip is pinched to a point (Whitney 1944): the double curve of the strips on either side of it ends
    // there, in a corner that both share. In the parameters of both it is a smooth curve through that corner, but in space the strips part by
    // the square of the distance only, so close by the equations say nothing any more. The curve then runs straight for the corner, however
    // far that is in the parameters of a narrow strip. x: the last certain point, t: the direction there.
    bool pinch_end(int a,int b,const X4& x,const X4& t,std::vector<X4>& out,Cut::End& end) const {
        const Patch &A=patch[size_t(a)],&B=patch[size_t(b)];
        if(!given || a==b) return false;
        for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb) {
            const V2 ca=A.dom[size_t(za)],cb=B.dom[size_t(zb)];
            if(norm(A.angle3[size_t(za)]-B.angle3[size_t(zb)])>1e-9*S || norm(point(A,x)-A.angle3[size_t(za)])>1e-7*S) continue;
            if(!pinched(A,ca) || !pinched(B,cb)) continue;
            const X4 way{ca[0]-x[0],ca[1]-x[1],cb[0]-x[2],cb[1]-x[3]};
            double along=0,whole=0,speed=0;
            for(size_t k=0;k<4;++k) {along+=way[k]*t[k];whole+=way[k]*way[k];speed+=t[k]*t[k];}
            if(!(along>.999*instr::sqrt(whole*speed))) continue;
            out.push_back({ca[0],ca[1],cb[0],cb[1]});
            end={a,za,0.};
            return true;
        }
        return false;
    }

    // Whether side z of a (part 0) or b (part 1) is the common side of these two given neighbors.
    bool common(int a,int b,int part,int z) const {
        const auto it=given?neighbor.find({part?b:a,z}):neighbor.end();
        return it!=neighbor.end() && it->second.first==(part?a:b);
    }
    // How far patch l and its neighbor really lie apart along their common side z, around u: twice the most of nine places. Two parts of
    // one region are the same surface to the last bits, and then even a curve near its fold is certain.
    double misfit(int l,int z,V2 u) const {
        const auto [m,zm]=neighbor.at({l,z});
        const Patch &L=patch[size_t(l)],&M=patch[size_t(m)];
        const V2 a=L.dom[size_t(z)],d=min2(L.dom[size_t((z+1)%L.n())],a);
        const double at=in2(min2(u,a),d)/in2(d,d);
        double most=1e-14*S;
        for(int i=-4;i<=4;++i) {
            const double s=std::clamp(at+.01*i,0.,1.);
            most=std::max(most,2*norm(L.f(L.side(z,s))-M.f(M.side(zm,1-s))));
        }
        return most;
    }
    // The places s and r of side z of l where that common side crosses patch o, at u and w there, found on either of the two patches it
    // belongs to: one crossing or two? A place is exact on its own patch only, so those of one crossing lie apart by the misfit of the
    // side over the slope at which it goes through o, however far that is when it goes through at a small angle, and in between the
    // slope keeps its sign. Two crossings that follow each other go through in opposite directions.
    bool one_crossing(int l,int z,double s,double r,int o,V2 u,V2 w) const {
        const Patch &L=patch[size_t(l)],&O=patch[size_t(o)];
        const V2 d=min2(L.dom[size_t((z+1)%L.n())],L.dom[size_t(z)]);
        auto slope=[&](double at,V2 place) {
            const V3 n=outward(O,place);
            return dot(in_space(L,L.side(z,at),d),n)/norm(n);
        };
        const double mid=.5*(s+r),a=slope(s,u),b=slope(r,w),c=slope(mid,mul2(.5,plus2(u,w)));
        if(!(a*b>0 && a*c>0)) return false;
        return instr::abs(s-r)*std::min({instr::abs(a),instr::abs(b),instr::abs(c)})<=4*misfit(l,z,L.side(z,mid));
    }
    // Whether a curve of two given neighbors that reaches their common side z in one of them, at x, may really be running along that side:
    // every point of the side solves the equations of the curve, and near the end of a curve that hugs it (seam_end) the patches lie
    // closer together than they fit. Certain is only a crossing that their misfit there moves by less than a tenth of the distance to the
    // side in the other patch.
    bool on_seam(int a,int b,const X4& x,int part,int z) const {
        if(!common(a,b,part,z)) return false;
        const Patch &A=patch[a],&B=patch[b],&O=part?A:B;
        const int zo=neighbor.find({part?b:a,z})->second.second;
        const double away=O.inner(zo,at2(x,1-part));
        X4 t;
        if(!(away>1e-6) || !touch(A,B,x,t)) return true;
        auto across=[&](const Patch& L,int side,int which) {
            const V2 d=min2(L.dom[size_t((side+1)%L.n())],L.dom[size_t(side)]);
            return instr::abs(d[0]*t[2*which+1]-d[1]*t[2*which])/length2(d);
        };
        const double moves=slack(A,B,x,1-part,zo)*misfit(part?b:a,z,at2(x,part))/(shared*S);
        return moves*across(O,zo,1-part)>.1*away*across(part?B:A,z,part);
    }
    // Where along side z of P the place p lies.
    static double along(const Patch& P,int z,V2 p) {
        const V2 c=P.dom[size_t(z)],d=min2(P.dom[size_t((z+1)%P.n())],c);
        return in2(min2(p,c),d)/in2(d,d);
    }
    // The place in the parameters of L, continued over its side z, of the place q of its neighbor O: to first order the same way from the
    // side in space, and from there the foot. Two places of L lie on that point near a tongue; the first step picks the one that continues q.
    std::optional<V2> continued(const Patch& L,int z,const Patch& O,int zo,V2 q) const {
        const double s=along(O,zo,q);
        const V2 on=O.side(zo,s),from=L.side(z,1-s),way=min2(q,on);
        V3 p,fu,fv,gu,gv;
        O.afg(on,p,fu,fv);
        L.afg(from,p,gu,gv);
        const V3 d=way[0]*fu+way[1]*fv;
        const double E=dot(gu,gu),F=dot(gu,gv),G=dot(gv,gv),det=E*G-F*F,e=dot(gu,d),f=dot(gv,d);
        if(!(det>0)) return {};
        p=O.f(q);
        const V2 u=project_patch(L,p,plus2(from,{(G*e-F*f)/det,(E*f-F*e)/det}));
        if(!(norm(L.f(u)-p)<1e-11*S)) return {};
        return u;
    }
    // The tail of a self-intersection of L that runs from the places u and q, u along t, into the tip of a swallowtail near by.
    std::optional<Cut::Tail> tail_ahead(const Patch& L,V2 u,V2 q,V2 t) const {
        const V2 apart=min2(u,q);
        if(!(length2(apart)<.2)) return {};
        const auto tip=swallowtail_tip(L,mul2(.5,plus2(u,q)),apart);
        if(!tip || !L.contains(tip->at,0) || !(in2(t,min2(tip->at,u))>0)) return {};
        Cut c;
        c.x={X4{u[0],u[1],q[0],q[1]}};
        if(!fit_tail(c,L,0,tip)) return {};
        return c.tail;
    }
    // The point of the curve of patches a and b at f times the separation where the tail of the tongue starts; near: about its place in m.
    X4 on_tongue(const Cut::Tongue& g,int a,double f,V2 near) const {
        const X4 y=g.at(f);
        const V2 v=project_patch(patch[size_t(g.m)],patch[size_t(g.l)].f(at2(y,1)),near);
        return a==g.l?X4{y[0],y[1],v[0],v[1]}:X4{v[0],v[1],y[0],y[1]};
    }
    // The rest of a double curve that runs from x, along t, into the tip of a swallowtail near by, on given patches. Close to the tip the
    // equations of the curve say ever less about where along the collapsing direction the two places lie; the tail from the tip does.
    bool into_tip(int a,int b,const X4& x,const X4& t,std::vector<X4>& out,Cut::End& end) const {
        if(!given) return false;
        if(a!=b) return into_tongue(a,b,0,x,t,out,end) || into_tongue(a,b,1,x,t,out,end);
        const auto tail=tail_ahead(patch[size_t(a)],at2(x,0),at2(x,1),at2(t,0));
        if(!tail) return false;
        std::vector<X4> row;
        for(double f:{.75,.5,.3}) row.push_back(tail->point(f*tail->r0));
        for(const X4& y:row) if(!inner(a,a,y)) return false;
        out.insert(out.end(),row.begin(),row.end());
        end=Cut::End{};
        end.apex=true;
        return true;
    }
    // The same between neighbors, with the tip in a (part 0) or b (part 1): up to where the place in the other one comes over the common side.
    bool into_tongue(int a,int b,int part,const X4& x,const X4& t,std::vector<X4>& out,Cut::End& end) const {
        Cut::Tongue g;
        g.l=part?b:a;g.m=part?a:b;
        const Patch &L=patch[size_t(g.l)],&O=patch[size_t(g.m)];
        for(int k=0;k<L.n();++k) if(common(a,b,part,k)) {g.z=k;g.zo=neighbor.at({g.l,k}).second;}
        if(g.z<0) return false;
        V2 v=at2(x,1-part);
        const auto q=continued(L,g.z,O,g.zo,v);
        if(!q) return false;
        const auto tail=tail_ahead(L,at2(x,part),*q,at2(t,part));
        if(!tail) return false;
        g.tail=*tail;
        double lo=0,hi=1;                                 // over the side at lo, not yet at hi
        auto over=[&](double f){return L.inner(g.z,at2(g.at(f),1))>0;};
        if(!over(lo) || over(hi)) return false;
        for(int k=0;k<60;++k) {const double f=.5*(lo+hi);(over(f)?lo:hi)=f;}
        g.to=lo;
        constexpr int parts=6;
        std::vector<X4> row;
        for(int k=1;k<=parts;++k) {
            X4 y=on_tongue(g,a,1+(g.to-1)*k/parts,v);
            if(k==parts) {
                v=O.side(g.zo,std::clamp(1-along(L,g.z,at2(g.at(g.to),1)),0.,1.));
                y[size_t(2*(1-part))]=v[0];y[size_t(2*(1-part)+1)]=v[1];
            }
            v=at2(y,1-part);
            if(!inner(a,b,y) || !(gap(patch[size_t(a)],patch[size_t(b)],y)<1e-11*S)) return false;
            row.push_back(y);
        }
        out.insert(out.end(),row.begin(),row.end());
        end={g.m,g.zo,along(O,g.zo,v)};
        end.touch=parts;
        end.polynomial=true;
        if(trace()) std::cerr<<"tongue of "<<a<<" x "<<b<<": separation "<<g.tail.r0<<" in "<<g.l<<", over side "<<g.zo<<" of "<<g.m<<" at "<<end.s<<", "<<g.to<<" of the way\n";
        end.tongue=std::make_shared<const Cut::Tongue>(g);
        return true;
    }
    // Follow from x in direction r to an edge or to the starting point. Returns points (without x) and an end.
    bool follow(int a,int b,X4 x,double direction,std::vector<X4>& out,Cut::End& end,V3 begin,bool& is_closed) {
        const Patch& A=patch[a];
        const Patch& B=patch[b];
        // Steps in the arc length of the parameters (four coordinates): at a pinch point of a swept edge the speed in
        // space is zero, the parameters run through it regularly.
        auto unit=[](X4& t) {
            double n=instr::sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]+t[3]*t[3]);
            for(auto& c:t) c/=n;
            return n;
        };
        X4 t;
        if(!touch(A,B,x,t)) refuse("bounding: tangent contact between two patches");
        for(auto& c:t) c*=direction;
        double stretch=unit(t);   // parameters per length in space
        // On a patch that cuts itself the curve runs through the tip of its tongue to the mirrored place. A step as long as the two places lie
        // apart could jump the tongue.
        const double longest=given && a==b?std::min(.05,.25*length2(min2(at2(x,0),at2(x,1)))):.05;
        double h=std::min(longest,.5*hcel*stretch),length=0;
        V3 prev3;
        {V3 pa=point(A,x);prev3=pa;}
        // Given neighbors: a side of A along B, and whether the point before was certain.
        const X4 first=x;
        int seam=-1;
        if(given && a!=b) seam=common_side(a,b);
        auto uncertain=[&](const X4& y){return slack(A,B,y,0,seam)>1e-3*A.inner(seam,{y[0],y[1]});};
        bool clear=seam>=0 && !uncertain(x);
        std::optional<X4> lost;      // the last place that said something, if the curve has run on beyond it
        bool moved=true;
        for(int step=0;step<200000;++step) {
            // Towards the tip of a swallowtail the tail takes over as soon as it fits, while the steps are still certain.
            if(moved && (a==b || seam>=0) && into_tip(a,b,x,t,out,end)) return true;
            moved=false;
            X4 p;
            for(int k=0;k<4;++k) p[k]=x[k]+h*t[k];
            double c0=0;
            for(int k=0;k<4;++k) c0+=t[k]*p[k];
            X4 y=p;
            bool ok=newton(A,B,y,t,c0,12);
            X4 ty;
            double stretch_y=0;
            if(ok) ok=touch(A,B,y,ty);
            V3 py;
            double d=0;
            if(ok) {
                stretch_y=unit(ty);
                double tt=0,dp=0;
                for(int k=0;k<4;++k) {tt+=ty[k]*t[k];dp+=(y[k]-x[k])*(y[k]-x[k]);}
                if(tt<0) {for(auto& c:ty) c=-c;tt=-tt;}
                dp=instr::sqrt(dp);
                py=point(A,y);
                d=norm(py-prev3);
                if(!(tt>.995) || !(dp<2*h) || !(dp>.2*h) || !(d<hcel)) ok=false;
            }
            if(ok && a!=b && inner(a,b,y)) {
                // The exact middle must lie near the chord and inside both domains: otherwise the step misses a short
                // excursion across an edge. (Not for a self-intersection: there the diagonal attracts Newton.)
                X4 m,r;
                double cm=0,dp=0;
                for(int k=0;k<4;++k) {m[k]=(x[k]+y[k])/2;r[k]=y[k]-x[k];cm+=r[k]*m[k];dp+=r[k]*r[k];}
                X4 me=m;
                bool okm=newton(A,B,me,r,cm,12);
                double dev=0;
                for(int k=0;k<4;++k) dev+=(me[k]-m[k])*(me[k]-m[k]);
                if(!okm || dev>.01*dp || !inner(a,b,me)) ok=false;
            }
            if(!ok) {
                h*=.5;
                if(h<1e-11) {
                    if(seam>=0 && seam_end_far(a,b,first,x,out,end)) return true;
                    // A self-intersection whose two foot points meet: the system degenerates at the diagonal (the tip
                    // of a swallowtail). Past the tip the curve is its mirror image.
                    if(a==b && length2(V2{x[0]-x[2],x[1]-x[3]})<.05) {
                        end=Cut::End{};
                        end.apex=true;
                        return true;
                    }
                    // A curve that runs to a shared corner of both patches, where they touch or degenerate, ends in
                    // that corner.
                    for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb) {
                        if(norm(A.angle3[za]-B.angle3[zb])>1e-9*S) continue;
                        if(a==b && za==zb) continue;
                        if(length2(min2(A.dom[za],{x[0],x[1]}))>.05 || length2(min2(B.dom[zb],{x[2],x[3]}))>.05) continue;
                        out.push_back({A.dom[za][0],A.dom[za][1],B.dom[zb][0],B.dom[zb][1]});
                        end={a,za,0.};
                        return true;
                    }
                    // Or to a side of a patch that has collapsed to a point.
                    for(int part=0;part<2;++part) {
                        const Patch& L=part?B:A;
                        V2 u{x[2*part],x[2*part+1]};
                        for(int z=0;z<L.n();++z) {
                            if(!L.pole[z] || L.inner(z,u)>.05) continue;
                            if(norm(point(A,x)-L.angle3[z])>2*hcel) continue;
                            if(pole_tip(a,b,x,x,part,z,out,end)) return true;
                        }
                    }
                    if(pinch_end(a,b,x,t,out,end)) return true;
                    if(hidden_end(A,x,end)) return true;
                    if(trace()) std::cerr<<"follow patches "<<a<<" "<<A.k->name<<", "<<b<<" "<<B.k->name
                                         <<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<" t="<<t[0]<<","<<t[1]<<","<<t[2]<<","<<t[3]<<"\n";
                    refuse("bounding: intersection curve cannot be followed");
                }
                continue;
            }
            if(seam>=0 && uncertain(y)) {
                if(clear && seam_end(a,b,first,x,out,end)) return true;
                if(!says_nothing(a,b,seam,y)) lost.reset();
                else if(!lost) lost=x;
                clear=false;
            }
            else {clear=true;lost.reset();}
            if(inner(a,b,y) && a!=b) {
                // A curve that passes the pole of a patch in the middle of its course: in that patch it touches the
                // collapsed side and returns, with a jump along the side. It ends here at the pole; the branch after
                // it follows from a starting point of its own and ends at the same pole.
                bool pole_end=false;
                for(int part=0;part<2 && !pole_end;++part) {
                    const Patch& L=part?B:A;
                    V2 u{y[2*part],y[2*part+1]};
                    for(int z=0;z<L.n();++z) {
                        if(!L.pole[z] || !(L.inner(z,u)<1e-3)) continue;
                        if(norm(py-L.angle3[z])>hcel) continue;
                        if(pole_tip(a,b,x,y,part,z,out,end)) {pole_end=true;break;}
                    }
                }
                if(pole_end) return true;
            }
            if(!inner(a,b,y)) {
                // Try the sides in the order in which the piece x->y crosses them.
                struct Cand {double l;int part,z;};
                std::vector<Cand> cand;
                for(int part=0;part<2;++part) {
                    const Patch& L=part?B:A;
                    V2 u0{x[2*part],x[2*part+1]},u1{y[2*part],y[2*part+1]};
                    for(int z=0;z<L.n();++z) {
                        double d0=L.inner(z,u0),d1=L.inner(z,u1);
                        if(d1<0 && d0>=d1) cand.push_back({d0<=0?0:d0/(d0-d1),part,z});
                    }
                }
                std::stable_sort(cand.begin(),cand.end(),[](auto& p,auto& q){return p.l<q.l;});
                // A curve that runs to a side shared by both patches along which they touch (an envelope and its end
                // position): the curve ends on that side, the system is degenerate there. With only_fold the exit
                // holds only if the end is a fold on the side; then it takes precedence over an ordinary exit through
                // that side (Newton on the side itself lies on the curve everywhere there and chooses arbitrarily).
                auto touch_route=[&](bool only_fold)->bool {
                    for(auto& kd:cand) {
                        int l1=kd.part?b:a,l2=kd.part?a:b;
                        auto it=neighbor.find({l1,kd.z});
                        if(it==neighbor.end() || it->second.first!=l2) continue;
                        const Patch& L1=patch[l1];
                        const Patch& L2=patch[l2];
                        int z2=it->second.second;
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        V3 p=point(A,z);
                        auto [s1,d1]=project(L1,kd.z,p);
                        V3 q=L1.f(L1.side(kd.z,s1));
                        auto [s2,d2]=project(L2,z2,q);
                        if(!(d1<hcel) || !(d2<1e-8*S)) continue;
                        int touch_pieces=0;
                        bool polynomial=false;
                        // If a patch with an edge of regression folds on the side, the system is ill-conditioned
                        // already far from the side (the patches touch there and the normal of the folding patch
                        // vanishes): first the row from x (fold_end), so that the polynomial covers the whole
                        // ill-conditioned piece.
                        if(L1.k->turn_edge || L2.k->turn_edge) {
                            std::vector<X4> r3;
                            double t1=0,t2=0;
                            if(fold_end(a,b,x,kd.part,kd.z,l2,z2,r3,t1,t2)) {
                                s1=t1;s2=t2;
                                out.insert(out.end(),r3.begin(),r3.end());
                                touch_pieces=3;
                                polynomial=true;
                            }
                        }
                        // Accurate: points on parallel lines ever closer to the side; the place along the side is
                        // smooth in the distance (Richardson).
                        {
                            const Patch& L=L1;
                            V2 a0=L.dom[kd.z],dz=min2(L.dom[(kd.z+1)%L.n()],a0);
                            X4 c{0,0,0,0};
                            c[2*kd.part]=-dz[1];c[2*kd.part+1]=dz[0];
                            double c00=-dz[1]*a0[0]+dz[0]*a0[1];
                            double e0=std::min(1e-3,.5*L.inner(kd.z,{x[2*kd.part],x[2*kd.part+1]}));
                            std::vector<X4> row;
                            std::vector<double> sp,ep;
                            X4 q=x;
                            // Not too close: with a fold on the side the system is ill-conditioned there; extrapolate
                            // with a cubic polynomial.
                            for(int i=0;i<6 && e0>0 && !polynomial;++i) {
                                double eps=e0*std::ldexp(1.,-i);
                                X4 pq=q;
                                if(!newton(A,B,pq,c,c00+eps*length2(dz))) break;
                                if(!row.empty()) {
                                    double dd=0;
                                    for(int m=0;m<4;++m) dd+=(pq[m]-q[m])*(pq[m]-q[m]);
                                    if(!(instr::sqrt(dd)<8*eps)) break;
                                }
                                q=pq;
                                row.push_back(q);
                                sp.push_back(in2(min2({q[2*kd.part],q[2*kd.part+1]},a0),dz)/in2(dz,dz));
                                ep.push_back(eps);
                            }
                            // A fold on the side: the branch ends there (the normal of one patch reverses, the other
                            // patch stays regular). Determine the end exactly as root of that normal along the side;
                            // keep only the three furthest points of the row (closer to the side the system is
                            // ill-conditioned and Newton jumps to the side itself).
                            if(row.size()>=3) {
                                std::vector<double> e3(ep.begin(),ep.begin()+3),s3(sp.begin(),sp.begin()+3);
                                double sv=std::clamp(lagrange0(e3,s3),0.,1.);
                                double w=std::min(.25,2*e0/length2(dz));
                                double sa=std::max(0.,sv-w),sb=std::min(1.,sv+w);
                                auto normal=[](const Patch& L,int z,double t){V3 y,fu,fv;L.afg(L.side(z,t),y,fu,fv);return cross(fu,fv);};
                                auto fold=[&](const Patch& L,int z,double a,double b,double& r) {
                                    V3 n0=normal(L,z,a);
                                    if(!(dot(n0,normal(L,z,b))<0)) return false;
                                    for(int i=0;i<60;++i) {
                                        double m=.5*(a+b);
                                        if(dot(n0,normal(L,z,m))>0) a=m; else b=m;
                                    }
                                    r=.5*(a+b);
                                    return true;
                                };
                                double r1=0,r2=0;
                                double ta=project(L2,z2,L1.f(L1.side(kd.z,sa))).first,tb=project(L2,z2,L1.f(L1.side(kd.z,sb))).first;
                                bool v1=fold(L1,kd.z,sa,sb,r1),v2=fold(L2,z2,std::min(ta,tb),std::max(ta,tb),r2);
                                if(v1!=v2) {
                                    if(v1) {s1=r1;s2=project(L2,z2,L1.f(L1.side(kd.z,s1))).first;}
                                    else {s2=r2;s1=project(L1,kd.z,L2.f(L2.side(z2,s2))).first;}
                                    out.insert(out.end(),row.begin(),row.begin()+3);
                                    touch_pieces=3;
                                    polynomial=true;
                                    row.clear();
                                }
                            }
                            // If the row does not reach three points (the system is ill-conditioned already before
                            // 1e-3 from the side), then a row from x and the end exactly from F = 0 and J = 0 on the
                            // side.
                            if(!polynomial && row.size()<3) {
                                std::vector<X4> r3;
                                double t1=0,t2=0;
                                if(fold_end(a,b,x,kd.part,kd.z,l2,z2,r3,t1,t2)) {
                                    s1=t1;s2=t2;
                                    out.insert(out.end(),r3.begin(),r3.end());
                                    touch_pieces=3;
                                    polynomial=true;
                                    row.clear();
                                }
                            }
                            if(only_fold && !polynomial) continue;
                            if(row.size()>=4) {
                                const size_t n=row.size();
                                double se=0;
                                for(size_t k=n-4;k<n;++k) {
                                    double g=1;
                                    for(size_t j=n-4;j<n;++j) if(j!=k) g*=(0-ep[j])/(ep[k]-ep[j]);
                                    se+=g*sp[k];
                                }
                                se=std::clamp(se,0.,1.);
                                V3 qe=L1.f(L1.side(kd.z,se));
                                auto [t2,e2]=project(L2,z2,qe);
                                if(e2<1e-9*S) {s1=se;s2=t2;out.insert(out.end(),row.begin(),row.end());touch_pieces=int(row.size());}
                            }
                        }
                        V2 u1=L1.side(kd.z,s1),u2=L2.side(z2,s2);
                        if(kd.part) out.push_back({u2[0],u2[1],u1[0],u1[1]});
                        else out.push_back({u1[0],u1[1],u2[0],u2[1]});
                        end={l1,kd.z,s1,touch_pieces};
                        end.polynomial=polynomial;
                        return true;
                    }
                    return false;
                };
                // Two given neighbors end on their common side only where a fold reaches it (seam_end).
                if(!given && touch_route(true)) return true;
                bool seam_only=false;
                for(auto& kd:cand) {
                    const Patch& L=kd.part?B:A;
                    if(L.pole[kd.z]) {
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        if(pole_tip(a,b,x,z,kd.part,kd.z,out,end)) return true;
                        if(trace()) std::cerr<<"pole: patches "<<a<<" "<<A.k->name<<", "<<b<<" "<<B.k->name<<" side "<<kd.z<<" of "<<(kd.part?b:a)
                                             <<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<"\n";
                        refuse("bounding: intersection curve through a pole");
                    }
                    X4 z;
                    for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                    V2 s0=L.dom[kd.z],s1=L.dom[(kd.z+1)%L.n()];
                    V2 d=min2(s1,s0);
                    X4 c{0,0,0,0};
                    c[2*kd.part]=-d[1];c[2*kd.part+1]=d[0];
                    double cc=-d[1]*s0[0]+d[0]*s0[1];
                    if(!newton(A,B,z,c,cc)) {
                        if(!common(a,b,kd.part,kd.z)) continue;
                        seam_only=true;
                        break;
                    }
                    V2 u{z[2*kd.part],z[2*kd.part+1]};
                    double s=in2(min2(u,s0),d)/in2(d,d);
                    const Patch& O=kd.part?A:B;
                    // Also an exit through a corner that both patches share.
                    if(s<-1e-7 || s>1+1e-7 || !L.contains(u,1e-7) || !O.contains(at2(z,1-kd.part),1e-7)) {
                        // Every point of a common side solves the equations, so where they led says nothing; a fold on it may.
                        if(common(a,b,kd.part,kd.z) && seam_end(a,b,first,x,out,end)) return true;
                        continue;
                    }
                    if(on_seam(a,b,z,kd.part,kd.z)) {seam_only=true;break;}
                    // Another side reached by places that say nothing is not the end.
                    if(lost && !common(a,b,kd.part,kd.z) && seam_end_far(a,b,first,*lost,out,end)) return true;
                    vertex(a,b,z);
                    if(given) for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb)
                        if(at2(z,0)==A.dom[size_t(za)] && at2(z,1)==B.dom[size_t(zb)] && corner_end(a,b,first,x,za,zb,out,end)) return true;
                    u={z[2*kd.part],z[2*kd.part+1]};
                    s=in2(min2(u,s0),d)/in2(d,d);
                    out.push_back(z);
                    end={kd.part?b:a,kd.z,std::clamp(s,0.,1.)};
                    return true;
                }
                if(seam_only) {                         // the end follows from the fold, or else a little closer to the seam
                    if(seam_end(a,b,first,x,out,end)) return true;
                    if((h*=.5)<1e-11) {
                        if(seam_end_far(a,b,first,x,out,end) || hidden_end(A,x,end)) return true;
                        refuse("bounding: a curve between neighbors does not end at a fold on their common side");
                    }
                    continue;
                }
                if(!given && touch_route(false)) return true;
                // An exit through a corner that both patches share.
                for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb) {
                    if(norm(A.angle3[za]-B.angle3[zb])>1e-9*S) continue;
                    if(a==b && za==zb) continue;
                    if(length2(min2(A.dom[za],{y[0],y[1]}))>.05 || length2(min2(B.dom[zb],{y[2],y[3]}))>.05) continue;
                    if(norm(point(A,x)-A.angle3[za])>2*hcel) continue;
                    // A corner behind the curve is not its end. (The step itself may have gone over a fold beyond the corner, and back.)
                    if(given && !(dot(A.angle3[za]-point(A,x),in_space(A,at2(x,0),at2(t,0)))>0)) continue;
                    if(given && corner_end(a,b,first,x,za,zb,out,end)) return true;
                    out.push_back({A.dom[za][0],A.dom[za][1],B.dom[zb][0],B.dom[zb][1]});
                    end={a,za,0.};
                    return true;
                }
                if(pinch_end(a,b,x,t,out,end) || hidden_end(A,x,end)) return true;
                if(trace()) {
                    std::cerr<<"exit patches "<<a<<" "<<A.k->name<<", "<<b<<" "<<B.k->name<<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]
                             <<" y="<<y[0]<<","<<y[1]<<","<<y[2]<<","<<y[3]<<"\n";
                    for(auto& kd:cand) {
                        const Patch& L=kd.part?B:A;
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        V2 s0=L.dom[kd.z],s1=L.dom[(kd.z+1)%L.n()];
                        V2 d=min2(s1,s0);
                        X4 c{0,0,0,0};
                        c[2*kd.part]=-d[1];c[2*kd.part+1]=d[0];
                        double cc=-d[1]*s0[0]+d[0]*s0[1];
                        bool ok=newton(A,B,z,c,cc);
                        std::cerr<<"  cand l="<<kd.l<<" part="<<kd.part<<" z="<<kd.z<<" ok="<<ok<<" z="<<z[0]<<","<<z[1]<<","<<z[2]<<","<<z[3]<<"\n";
                    }
                }
                refuse("bounding: exit from the domain cannot be solved");
            }
            length+=d;
            moved=true;
            out.push_back(y);
            if(length>6*hcel && norm(py-begin)<std::max(1.5*d,1e-9*S)) {
                is_closed=true;
                return true;
            }
            prev3=py;
            x=y;
            t=ty;
            stretch=stretch_y;
            h=std::min({1.5*h,longest,.5*hcel*stretch});
        }
        refuse("bounding: intersection curve too long");
    }

    // Swap the roles of both patches in a curve.
    static void swap_ends(Cut& s) {
        std::swap(s.a,s.b);
        for(auto& x:s.x) {std::swap(x[0],x[2]);std::swap(x[1],x[3]);}
    }
    bool known(int a,int b,V3 p) const {
        for(int i:curves_on(a)) {
            const Cut& c=cut[size_t(i)];
            if(!((c.a==a && c.b==b) || (c.a==b && c.b==a))) continue;
            if(norm(c.p.front()-p)<1e-9*S || norm(c.p.back()-p)<1e-9*S) return true;
        }
        return false;
    }
    // Does the exact point x of the pair (a, b) lie on a curve that is known already?
    bool on_known(int a,int b,X4 x) const {
        const V3 q=point(patch[a],x);
        for(int i:curves_on(a)) {
            const Cut& c=cut[size_t(i)];
            if(c.a==std::min(a,b) && c.b==std::max(a,b)) for(auto& z:c.p) if(norm(z-q)<1e-7*S) return true;
        }
        return curve_through(a,b,x)>=0;
    }
    // The curve that the exact point x of the pair (a, b) lies on, or -1. From the piece of its polygon nearest to x, Newton finds the
    // point of that curve in the plane through x across the piece.
    int curve_through(int a,int b,X4 x) const {
        if(a>b) {std::swap(a,b);x={x[2],x[3],x[0],x[1]};}
        for(int number:curves_on(a)) {
            const Cut& c=cut[size_t(number)];
            if(c.a!=a || c.b!=b) continue;
            double least=1e300,place=0;
            size_t at=0;
            for(size_t k=0;k+1<c.x.size();++k) {
                double dd=0,dx=0,far=0;
                for(int m=0;m<4;++m) {const double d=c.x[k+1][m]-c.x[k][m];dd+=d*d;dx+=d*(x[m]-c.x[k][m]);}
                const double l=std::clamp(dx/std::max(dd,1e-300),0.,1.);
                for(int m=0;m<4;++m) {const double d=c.x[k][m]+l*(c.x[k+1][m]-c.x[k][m])-x[m];far+=d*d;}
                if(far<least) {least=far;at=k;place=l;}
            }
            X4 y,d;
            double c0=0,size=0,off=0;
            for(int m=0;m<4;++m) {d[m]=c.x[at+1][m]-c.x[at][m];y[m]=c.x[at][m]+place*d[m];c0+=d[m]*x[m];size+=d[m]*d[m];}
            if(!(least<size) || !newton(patch[a],patch[b],y,d,c0)) continue;
            for(int m=0;m<4;++m) off=std::max(off,instr::abs(y[m]-x[m]));
            if(off<1e-6) return number;
        }
        return -1;
    }
    // of: the starting points per pair of patches
    void consumption(const Cut& s,const std::map<std::pair<int,int>,std::vector<size_t>>& of,std::vector<bool>& used) {
        const auto it=of.find(std::minmax(s.a,s.b));
        if(it!=of.end()) for(size_t j:it->second) {
            if(used[j]) continue;
            V3 q=patch[starts[j].a].f(starts[j].ua);
            for(size_t k=0;k+1<s.p.size();++k) {
                V3 a=s.p[k],d=s.p[k+1]-a;
                double l=std::clamp(dot(q-a,d)/std::max(dot(d,d),1e-300),0.,1.);
                if(norm(a+l*d-q)<1.5*hcel) {used[j]=true;break;}
            }
        }
    }
    // The last step up to a side is as short as it happens to be. A node that lies next to nothing before an end says nothing about the
    // curve, and where the patches touch in that end the piece in between is all noise; without it the piece before runs to the end.
    static void without_stubs(Cut& s) {
        for(int e=0;e<2;++e) {
            const auto& end=s.end[e];
            if(s.is_closed || end.polynomial || end.touch>0 || end.apex) continue;
            auto step=[&](size_t k) {
                const X4 &p=s.x[e?s.x.size()-1-k:k],&q=s.x[e?s.x.size()-2-k:k+1];
                double d=0;
                for(int m=0;m<4;++m) d+=(p[m]-q[m])*(p[m]-q[m]);
                return d;
            };
            while(s.x.size()>3 && step(0)<1e-4*step(1)) s.x.erase(e?s.x.end()-2:s.x.begin()+1);
        }
    }
    // Two given neighbors also meet in all of their common side: following can run into it and along. That is an edge already and no curve.
    bool along_side(const Cut& s) const {
        if(s.a==s.b) return false;
        const Patch &A=patch[size_t(s.a)],&B=patch[size_t(s.b)];
        for(int z=0;z<A.n();++z) if(common(s.a,s.b,0,z)) {
            const int zo=neighbor.at({s.a,z}).second;
            if(std::all_of(s.x.begin(),s.x.end(),[&](const X4& y) {return A.inner(z,at2(y,0))<1e-9 && B.inner(zo,at2(y,1))<1e-9;})) return true;
        }
        return false;
    }
    void save(Cut s,std::vector<Cut::End>& open,std::vector<int>& from) {
        if(s.x.size()<2) return;
        if(given && along_side(s)) return;
        // From a point beside a corner both ways can lead into it: that is the corner and no curve.
        const X4 &begin=s.x.front(),&finish=s.x.back();
        if(given && s.a!=s.b && !s.is_closed && std::max(length2(min2(at2(begin,0),at2(finish,0))),length2(min2(at2(begin,1),at2(finish,1))))<1e-9) return;
        if(given && all_hidden(s)) {given_up.insert(std::minmax(s.a,s.b)); return;}
        if(given) without_stubs(s);
        for(auto& y:s.x) s.p.push_back(point(patch[s.a],y));
        double l=0;
        for(size_t k=1;k<s.p.size();++k) l+=norm(s.p[k]-s.p[k-1]);
        if(!(l>1e-9*S)) return;
        if(s.a>s.b) swap_ends(s);
        // A curve that leaves a patch across a shared side continues in the neighboring patch.
        const int c=add(std::move(s));
        for(int e=0;e<2;++e) if(!cut[c].is_closed && cut[c].end[e].patch>=0) {open.push_back(cut[c].end[e]);from.push_back(2*c+e);}
    }
    void continuation(const Cut::End& e,int source,std::vector<Cut::End>& open,std::vector<int>& from) {
        auto it=neighbor.find({e.patch,e.side});
        if(it==neighbor.end()) return;
        const Cut& c=cut[source/2];
        int k=source%2?int(c.x.size())-1:0;
        V3 p=c.p[k];
        int other=c.a==e.patch?c.b:c.a;
        if(c.a==c.b) return;
        V2 uo=c.a==e.patch?V2{c.x[k][2],c.x[k][3]}:V2{c.x[k][0],c.x[k][1]};
        auto [nl,nz]=it->second;
        // If the neighboring patch is the other patch itself, the curve continues as a self-intersection of that patch
        // (a sheet that folds over itself).
        if(nl==other && length2(min2(uo,patch[nl].side(nz,project(patch[nl],nz,p).first)))<1e-6) return;
        if(e.tongue) {
            Cut n;
            n.a=n.b=nl;
            n.end[0]=n.end[1]={nl,nz,1-e.s};
            for(double f:{1.,.75,.5,.3}) n.x.push_back(e.tongue->at(f*e.tongue->to));
            for(size_t j=n.x.size();j-->0;) n.x.push_back({n.x[j][2],n.x[j][3],n.x[j][0],n.x[j][1]});
            n.same[0]=source;
            save(std::move(n),open,from);
            return;
        }
        // If the point also lies on the boundary of the other patch, there is no unique continuation.
        for(int z=0;z<patch[other].n();++z) if(instr::abs(patch[other].inner(z,uo))<1e-6) return;
        if(given) {
            // This end began as the continuation of a curve of that pair: the crossing has been decided.
            if(const int j=c.same[source%2];j>=0) {
                const Cut& q=cut[size_t(j/2)];
                if(std::min(q.a,q.b)==std::min(other,nl) && std::max(q.a,q.b)==std::max(other,nl)) return;
            }
            // The end of a curve of that pair in the same crossing, if there is one: the same point.
            int near=-1;
            double least=1e300;
            for(int i:curves_on(nl)) for(int j=0;j<2;++j) {
                const Cut& q=cut[size_t(i)];
                if(q.is_closed || q.end[j].patch!=nl || q.end[j].side!=nz || std::min(q.a,q.b)!=std::min(other,nl) || std::max(q.a,q.b)!=std::max(other,nl)) continue;
                const double d=norm((j?q.p.back():q.p.front())-p);
                if(d<least && one_crossing(nl,nz,1-e.s,q.end[j].s,other,uo,at2(j?q.x.back():q.x.front(),q.a==other?0:1))) {least=d;near=2*i+j;}
            }
            if(near>=0) {if(near!=source && cut[size_t(near/2)].same[near%2]<0) cut[size_t(near/2)].same[near%2]=source; return;}
        }
        else if(known(other,nl,p)) return;
        const Patch& N=patch[nl];
        double s=given?1-e.s:project(N,nz,p).first;
        V2 un=N.side(nz,s);
        X4 x{uo[0],uo[1],un[0],un[1]};
        V2 s0=N.dom[nz],s1=N.dom[(nz+1)%N.n()],d=min2(s1,s0);
        X4 cc{0,0,-d[1],d[0]};
        if(!newton(patch[other],N,x,cc,-d[1]*s0[0]+d[0]*s0[1])) return;
        X4 t;
        if(!touch(patch[other],N,x,t)) return;
        double in=-d[1]*t[2]+d[0]*t[3];
        if(instr::abs(in)<1e-9*length2(d)) return;
        if(trace()) std::cerr<<"continuation "<<other<<" x "<<nl<<" from curve "<<source/2<<" ("<<c.a<<","<<c.b<<") uo="<<uo[0]<<","<<uo[1]<<" un="<<un[0]<<","<<un[1]<<"\n";
        Cut n;
        n.a=other;n.b=nl;
        n.end[0]={nl,nz,std::clamp(in2(min2(un,s0),d)/in2(d,d),0.,1.)};
        std::vector<X4> before;
        Cut::End ev;
        bool is_closed=false;
        follow(n.a,n.b,x,in>0?1:-1,before,ev,{1e300,1e300,1e300},is_closed);
        n.x.push_back(x);
        n.x.insert(n.x.end(),before.begin(),before.end());
        if(ev.apex) {
            const size_t m=n.x.size();
            for(size_t k=m;k-->0;) n.x.push_back({n.x[k][2],n.x[k][3],n.x[k][0],n.x[k][1]});
            ev=n.end[0];
        }
        n.end[1]=ev;
        if(given) n.same[0]=source;
        save(std::move(n),open,from);
    }

    // The point on the intersection curve near a starting point, if that is usable.
    std::optional<X4> on_curve(const Start& st) const {
        X4 x{st.ua[0],st.ua[1],st.ub[0],st.ub[1]};
        if(!to(patch[st.a],patch[st.b],x) || !inner(st.a,st.b,x)) return {};
        // Almost tangent patches (also two pieces of the same face that touch at a point) give no usable starting
        // point.
        V3 p,u,v,q,w,z;
        patch[st.a].afg({x[0],x[1]},p,u,v);
        patch[st.b].afg({x[2],x[3]},q,w,z);
        V3 after=cross(u,v),nb=cross(w,z);
        if(!(norm(cross(after,nb))>.02*norm(after)*norm(nb))) return {};
        if(st.a==st.b && length2(min2({x[0],x[1]},{x[2],x[3]}))<1e-6) return {};
        return x;
    }
    void curves() {
        std::vector<bool> used(starts.size(),false);
        std::map<std::pair<int,int>,std::vector<size_t>> of;
        for(size_t i=0;i<starts.size();++i) of[std::minmax(starts[i].a,starts[i].b)].push_back(i);
        // With several threads the next unused starting points are solved together, ahead of the curves that may still
        // consume them: on_curve() depends on the patches alone, and what a consumed point gave is dropped.
        struct Solved {size_t i;std::optional<X4> x;std::exception_ptr error;};
        std::vector<Solved> next;
        const size_t ahead=threads::count()>1?64:1;
        for(size_t i=0;i<starts.size();) {
            next.clear();
            for(;i<starts.size() && next.size()<ahead;++i) if(!used[i]) next.push_back({i,{},{}});
            each(next.size(),[&](size_t k) {
                try {next[k].x=on_curve(starts[next[k].i]);}
                catch(...) {next[k].error=std::current_exception();}
            });
            for(auto& s:next) {
                if(used[s.i]) continue;
                used[s.i]=true;
                if(s.error) std::rethrow_exception(s.error);
                if(!s.x) continue;
                // Where two patches meet at a small angle the point of the meshes lies too far beside its curve for consumption.
                if(given && on_known(starts[s.i].a,starts[s.i].b,*s.x)) continue;
                size_t formerly=cut.size();
                seed(starts[s.i].a,starts[s.i].b,*s.x);
                for(size_t c=formerly;c<cut.size();++c) consumption(cut[c],of,used);
            }
        }
        if(trace()) {
            std::cerr<<"bounding: "<<cut.size()<<" intersection curves\n";
            for(auto& c:cut) {
                std::cerr<<"  "<<c.a<<" ("<<patch[c.a].k->name<<") x "<<c.b<<" ("<<patch[c.b].k->name<<") n="<<c.x.size()<<(c.is_closed?" closed":"");
                for(int e=0;e<2;++e) if(c.end[e].patch>=0) std::cerr<<" end "<<c.end[e].patch<<"/"<<c.end[e].side<<"/"<<c.end[e].s<<(c.end[e].touch?"/touch":"")<<(patch[c.end[e].patch].pole[c.end[e].side]?"/pole":"");
                std::cerr<<" from "<<c.p.front()[0]<<","<<c.p.front()[1]<<","<<c.p.front()[2]<<" to "<<c.p.back()[0]<<","<<c.p.back()[1]<<","<<c.p.back()[2];
                std::cerr<<"\n";
            }
        }
    }
    // Follow an intersection curve through x in both directions and then its continuations across shared sides.
    void seed(int a,int b,X4 x) {
        std::vector<Cut::End> open;
        std::vector<int> from;
        {
            Cut s;
            s.a=a;s.b=b;
            if(trace()) std::cerr<<"start "<<s.a<<" x "<<s.b<<" at "<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<"\n";
            V3 begin=point(patch[s.a],x);
            std::vector<X4> before,behind;
            Cut::End ev,ea;
            bool is_closed=false,d2=false;
            follow(s.a,s.b,x,1,before,ev,begin,is_closed);
            if(is_closed) {
                s.x.push_back(x);
                s.x.insert(s.x.end(),before.begin(),before.end());
                s.x.push_back(x);
                s.is_closed=true;
            } else {
                follow(s.a,s.b,x,-1,behind,ea,begin,d2);
                if(d2) refuse("bounding: curve closes in one direction only");
                std::reverse(behind.begin(),behind.end());
                s.x=behind;
                s.x.push_back(x);
                s.x.insert(s.x.end(),before.begin(),before.end());
                if(ea.apex && ev.apex) {
                    // A closed lens. If all of it lies inside it borders nothing.
                    double hint=unknown;
                    if(given && std::all_of(s.x.begin(),s.x.end(),[&](const X4& y) {return verdict(patch[size_t(s.a)],at2(y,0),hint)==-1;})) return;
                    refuse("bounding: self-intersection between two swallowtails");
                }
                if(ea.apex) {
                    std::reverse(s.x.begin(),s.x.end());
                    std::swap(ea,ev);
                }
                if(ev.apex) {
                    // mirror: the rest of the curve after the tip
                    const size_t n=s.x.size();
                    for(size_t k=n;k-->0;) s.x.push_back({s.x[k][2],s.x[k][3],s.x[k][0],s.x[k][1]});
                    ev=ea;
                }
                s.end[0]=ea;
                s.end[1]=ev;
            }
            // A point that says nothing can lead to a curve that is known already, though it does not lie on it: the places farther on tell.
            if(const int z=given && a!=b?common_side(a,b):-1;z>=0 && says_nothing(a,b,z,x) &&
               std::any_of(s.x.begin(),s.x.end(),[&](const X4& y) {return !says_nothing(a,b,z,y) && on_known(a,b,y);})) return;
            save(std::move(s),open,from);
        }
        while(!open.empty()) {
            auto e=open.back();
            int source=from.back();
            open.pop_back();
            from.pop_back();
            continuation(e,source,open,from);
        }
    }

    // ------------------------------------------------------------ almost tangent intersection curves
    // At an edge of regression neighboring patches cut a sheet at a small angle (~1e-2 rad): the triangles of the
    // meshes do not see those curves (the sagitta of a triangle exceeds the distance between the patches), and
    // curves() does not admit such a starting point either. On a patch with an edge of regression
    // (Candidate::turn_edge) the choice function is therefore sampled on rows and columns. A jump from +1 to -1 that
    // no known curve of that patch explains lies on another patch: the patch with the foot point closest to the jump
    // point. The intersection of the row with that patch follows from Newton in (place along the row, parameters of
    // the other patch), with the Krawczyk test (exact/krawczyk.h) for existence and uniqueness in a box around it;
    // then the curve is seeded from that point as in curves().
    void tangential() {
        if(!command.choose) return;
        const size_t n0=cut.size();
        constexpr int NL=8,NM=96;
        // A row of patch l: v fixed (r = 0), or a column: u fixed (r = 1).
        struct Row {
            int l,r;
            double from,to,fixed;
            std::array<signed char,NM+1> choice{};
            V2 at(double s) const {V2 p;p[size_t(r)]=from+(to-from)*s;p[size_t(1-r)]=fixed;return p;}
        };
        std::vector<Row> rows;
        for(int l=0;l<int(patch.size());++l) {
            if(patch[l].away || !patch[l].k->turn_edge) continue;
            V2 lo=patch[l].dom[0],hi=lo;
            for(auto q:patch[l].dom) {lo={std::min(lo[0],q[0]),std::min(lo[1],q[1])};hi={std::max(hi[0],q[0]),std::max(hi[1],q[1])};}
            for(int r=0;r<2;++r) for(int j=0;j<NL;++j) rows.push_back({l,r,lo[r],hi[r],lo[1-r]+(hi[1-r]-lo[1-r])*(j+.5)/NL,{}});
        }
        each(rows.size(),[&](size_t k) {
            Row& row=rows[k];
            const Patch& L=patch[row.l];
            double hint=unknown;
            for(int i=0;i<=NM;++i) {
                const V2 p=row.at(double(i)/NM);
                if(L.contains(p,0)) row.choice[size_t(i)]=(signed char)verdict(L,p,hint);
            }
        });
        for(const Row& row:rows) {
            const int l=row.l;
            auto pt=[&](double s){return row.at(s);};
            int prior=0;
            double s_prev=0;
            for(int i=0;i<=NM;++i) {
                const double s=double(i)/NM;
                const V2 p=pt(s);
                if(!patch[l].contains(p,0)) {prior=0;continue;}
                const int k=row.choice[size_t(i)];
                if(k==0) continue;
                if(prior!=0 && k!=prior && !declared(l,pt(s_prev),p)) find_tangent(l,row.r,row.fixed,s_prev,s,prior,k,pt);
                prior=k;
                s_prev=s;
            }
        }
        inward();
        beside_folds();
        list_tangent(n0);
    }
    // A side whose neighbor was left out (Candidate::across) lies inside the result: that neighbor does. If the middle of the patch
    // stays, a curve crosses the patch between that side and the middle, however near the side: next to a face that is swept in reverse
    // it runs at a fraction of a percent of the width of that face, where no mesh shows it. The way from the side to the middle is
    // sampled at doubling distances; one crossing for every curve is enough, for a curve is followed across the shared sides.
    void inward() {
        if(!given) return;
        static constexpr int samples=4,steps=16;
        struct Way {int l;V2 from,to;std::array<int,steps+1> verdict{};};
        const auto reach=[](int i) {return i?std::ldexp(1.,i-steps):0.;};
        const auto at=[](const Way& w,double s){return plus2(w.from,mul2(s,min2(w.to,w.from)));};
        std::vector<Way> way;
        for(int l=0;l<int(patch.size());++l) {
            const Patch& L=patch[l];
            if(L.away) continue;
            for(int z=0;z<L.n();++z) if(L.k->across[size_t(z)][0]<0 && !L.pole[size_t(z)])
                for(int j=0;j<samples;++j) way.push_back({l,L.side(z,(j+.5)/samples),center(L),{}});
        }
        each(way.size(),[&](size_t i) {
            Way& w=way[i];
            const Patch& L=patch[w.l];
            double hint=unknown;
            for(int k=0;k<=steps;++k) {
                w.verdict[size_t(k)]=verdict(L,at(w,reach(k)),hint);
                if(k==0 && w.verdict[0]!=-1) break;
            }
        });
        for(const Way& w:way) {
            if(w.verdict[0]!=-1) continue;
            int last=0;
            for(int k=1;k<=steps;++k) {
                if(w.verdict[size_t(k)]==0) continue;
                if(w.verdict[size_t(k)]!=w.verdict[size_t(last)] && !declared(w.l,at(w,reach(last)),at(w,reach(k))))
                    find_tangent(w.l,2,reach(k),reach(last),reach(k),w.verdict[size_t(last)],w.verdict[size_t(k)],[&](double s){return at(w,s);});
                last=k;
            }
        }
    }
    // Along a side where a sheet touches its neighbor the distance between the two goes with the square of the way from the side, and its
    // factor changes sign where the fold of the sheet crosses that side: a double curve of the two starts there. It can be far smaller than
    // a cell of the mesh, if the fold only cuts a corner. A line parallel to the side, at a fraction of the way to that corner, meets it.
    void beside_folds() {
        if(!given) return;
        struct Point {int l,z;double s;};
        std::vector<std::vector<Point>> found(patch.size());
        each(patch.size(),[&](size_t l) {
            const Patch& L=patch[l];
            if(L.away || !L.k->outer || !L.k->jet) return;
            constexpr int n=64;
            for(int z=0;z<L.n();++z) {
                const auto it=neighbor.find({int(l),z});
                if(L.pole[size_t(z)] || it==neighbor.end() || patch[size_t(it->second.first)].away) continue;
                if(L.k->region>=0 && L.k->region==patch[size_t(it->second.first)].k->region) continue;
                auto J=[&](double t){return sense(L,L.side(z,t),{0,0,0});};
                double before=J(0);
                for(int k=1;k<=n;++k) {
                    const double now=J(double(k)/n);
                    if((now<0)!=(before<0)) {
                        double lo=double(k-1)/n,hi=double(k)/n;
                        for(int i=0;i<50;++i) {const double m=.5*(lo+hi);((J(m)<0)==(before<0)?lo:hi)=m;}
                        found[l].push_back({int(l),z,.5*(lo+hi)});
                    }
                    before=now;
                }
            }
        });
        for(auto& list:found) for(const Point& p:list) seed_beside(p.l,p.z,p.s);
    }
    void seed_beside(int l,int z,double at) {
        const Patch& L=patch[size_t(l)];
        const auto [m,zm]=neighbor.at({l,z});
        const Patch& M=patch[size_t(m)];
        // Inside the result no curve bounds anything.
        if(command.choose(L.f(L.side(z,at)),L.k->part)==-1) return;
        const V2 a=L.dom[size_t(z)],d=min2(L.dom[size_t((z+1)%L.n())],a);
        const double size=length2(d),room=std::min(at,1-at);
        const V2 in{-d[1]/size,d[0]/size};
        for(double part:{.3,.1,.03}) {
            const double deep=std::min(part*room*size,.05);
            auto place=[&](double t){return plus2(L.side(z,t),mul2(deep,in));};
            auto apart=[&](double t,V2& v) {
                const V3 q=L.f(place(t));
                v=project_patch(M,q,M.side(zm,1-t));
                V3 y,fu,fv;
                M.afg(v,y,fu,fv);
                return dot(q-y,cross(fu,fv));
            };
            constexpr int n=16;
            V2 v;
            double from=at-.9*room,before=apart(from,v);
            for(int k=1;k<=n;++k) {
                const double to=at-.9*room+1.8*room*k/n,now=apart(to,v);
                if((now<0)!=(before<0)) {
                    double lo=from,hi=to;
                    for(int i=0;i<50;++i) {const double t=.5*(lo+hi);((apart(t,v)<0)==(before<0)?lo:hi)=t;}
                    const double t=.5*(lo+hi);
                    apart(t,v);
                    const V2 u=place(t);
                    const X4 x{u[0],u[1],v[0],v[1]};
                    // On the common side itself the two always meet.
                    if(inner(l,m,x) && M.inner(zm,v)>1e-3*deep && gap(L,M,x)<1e-11*S) {
                        if(!on_known(l,m,x)) seed(l,m,x);
                        return;
                    }
                }
                from=to;before=now;
            }
        }
        if(trace()) std::cerr<<"fold over side "<<z<<" of "<<l<<" at "<<at<<": no double curve with "<<m<<" beside it\n";
    }
    void list_tangent(size_t n0) {
        if(!trace()) return;
        for(size_t i=n0;i<cut.size();++i) {
            auto& c=cut[i];
            std::cerr<<"  tangent "<<i<<": "<<c.a<<" ("<<patch[c.a].k->name<<") x "<<c.b<<" ("<<patch[c.b].k->name<<") n="<<c.x.size()<<(c.is_closed?" closed":"");
            for(int e=0;e<2;++e) if(c.end[e].patch>=0) std::cerr<<" end "<<c.end[e].patch<<"/"<<c.end[e].side<<"/"<<c.end[e].s<<(c.end[e].touch?"/touch":"");
            std::cerr<<" from "<<c.x.front()[0]<<","<<c.x.front()[1]<<","<<c.x.front()[2]<<","<<c.x.front()[3]<<" to "<<c.x.back()[0]<<","<<c.x.back()[1]<<","<<c.x.back()[2]<<","<<c.x.back()[3]<<"\n";
        }
    }
    // Does a known curve of patch l cross the piece p-q (parameters of l)?
    bool declared(int l,V2 p,V2 q) const {
        for(int i:curves_on(l)) for(int d=0;d<2;++d) {
            const Cut& c=cut[size_t(i)];
            if((d?c.b:c.a)!=l) continue;
            for(size_t k=0;k+1<c.x.size();++k) {
                const V2 a{c.x[k][2*d],c.x[k][2*d+1]},b{c.x[k+1][2*d],c.x[k+1][2*d+1]};
                const double d1=kr2(min2(q,p),min2(a,p)),d2=kr2(min2(q,p),min2(b,p));
                const double d3=kr2(min2(b,a),min2(p,a)),d4=kr2(min2(b,a),min2(q,a));
                if((d1<=0)!=(d2<=0) && (d3<=0)!=(d4<=0)) return true;
            }
        }
        return false;
    }
    template<class P> void find_tangent(int l,int r,double fixed,double s0,double s1,int k0,int k1,const P& pt) {
        const Patch& L=patch[l];
        // jump point: bisect on the choice (doubt = 0 stops the bisection)
        for(int it=0;it<48;++it) {
            const double m=.5*(s0+s1);
            const int k=command.choose(L.f(pt(m)),L.k->part);
            if(k==k0) s0=m; else if(k==k1) s1=m; else {s0=s1=m;break;}
        }
        const double sm=.5*(s0+s1);
        const V3 x=L.f(pt(sm));
        // the covering patch: smallest distance to a foot point
        struct Foot {double d=1e300;V2 u{0,0};};
        std::vector<Foot> foot(patch.size());
        each(patch.size(),[&](size_t m) {
            if(int(m)==l || patch[m].away || patch[m].xyz.empty()) return;
            const Patch& M=patch[m];
            size_t kn=0;
            double dn=1e300;
            for(size_t i=0;i<M.xyz.size();++i) {const double d=norm(M.xyz[i]-x);if(d<dn){dn=d;kn=i;}}
            if(!(dn<2*hcel)) return;
            const V2 u=project_patch(M,x,M.uv[kn]);
            if(M.contains(u,1e-9)) foot[m]={norm(M.f(u)-x),u};
        });
        int best_val=-1;
        V2 bu{0,0};
        double bd=1e300;
        for(size_t m=0;m<foot.size();++m) if(foot[m].d<bd) {bd=foot[m].d;best_val=int(m);bu=foot[m].u;}
        if(trace()) std::cerr<<"tangent: patch "<<l<<" "<<(r==0?"row":r==1?"column":"inward")<<" "<<fixed<<" jump at "<<sm<<" ("<<k0<<" -> "<<k1<<"), patch "<<best_val<<" at "<<bd<<"\n";
        if(best_val<0 || !(bd<1e-4*S)) return;
        const Patch& M=patch[best_val];
        // intersection of the row with patch M: L(pt(s)) = M(a, b), three equations in (s, a, b)
        auto g=[&](const certain::Vec<3>& y) {
            const V3 d=L.f(pt(y[0]))-M.f({y[1],y[2]});
            return certain::Vec<3>{d[0]/S,d[1]/S,d[2]/S};
        };
        certain::Vec<3> y{sm,bu[0],bu[1]};
        if(!certain::newton<3>(g,y,1e-7,.01,1e-13)) return;
        if(!certain::krawczyk<3>(g,y,1e-6,1e-7,1e-14)) {
            if(trace()) std::cerr<<"tangent: Krawczyk test fails at "<<y[0]<<"\n";
            return;
        }
        const V2 u=pt(y[0]);
        X4 p{u[0],u[1],y[1],y[2]};
        if(!inner(l,best_val,p)) return;
        if(on_known(l,best_val,p)) return;
        if(trace()) std::cerr<<"tangent: starting point "<<l<<" x "<<best_val<<" at "<<p[0]<<","<<p[1]<<","<<p[2]<<","<<p[3]<<"\n";
        seed(l,best_val,p);
    }

    // ------------------------------------------------------------ triple points
    struct Entry {int patch;V2 uv;};
    bool three(Entry e[3]) const {
        std::array<double,6> y{e[0].uv[0],e[0].uv[1],e[1].uv[0],e[1].uv[1],e[2].uv[0],e[2].uv[1]};
        for(int it=0;it<40;++it) {
            V3 p[3],u[3],v[3];
            for(int i=0;i<3;++i) patch[e[i].patch].afg({y[2*i],y[2*i+1]},p[i],u[i],v[i]);
            V3 F1=p[0]-p[1],F2=p[0]-p[2];
            if(norm(F1)+norm(F2)<1e-13*S) break;
            std::array<std::array<double,6>,6> M{};
            std::array<double,6> r,d;
            for(int k=0;k<3;++k) {
                M[k][0]=u[0][k];M[k][1]=v[0][k];M[k][2]=-u[1][k];M[k][3]=-v[1][k];
                M[3+k][0]=u[0][k];M[3+k][1]=v[0][k];M[3+k][4]=-u[2][k];M[3+k][5]=-v[2][k];
                r[k]=-F1[k];r[3+k]=-F2[k];
            }
            if(!loose<6>(M,r,d)) return false;
            double large=0;
            for(double q:d) large=std::max(large,instr::abs(q));
            double s=large>.05?.05/large:1;
            for(int k=0;k<6;++k) y[k]+=s*d[k];
            // Stay inside the domains: outside a patch lies the continuation of its formula, with (invalid) solutions
            // of its own.
            for(int i=0;i<3;++i) if(patch[e[i].patch].square)
                for(int k=0;k<2;++k) y[2*i+k]=std::clamp(y[2*i+k],0.,1.);
        }
        V3 p[3];
        for(int i=0;i<3;++i) {e[i].uv={y[2*i],y[2*i+1]};p[i]=patch[e[i].patch].f(e[i].uv);}
        for(int i=0;i<3;++i) if(!patch[e[i].patch].contains(e[i].uv,1e-7)) return false;
        return norm(p[0]-p[1])+norm(p[0]-p[2])<1e-11*S;
    }

    // Whether patch e[0] meets the other patch, twice the same, in a point where that one cuts itself: a triple point like any other. Its two
    // places there are solved to 1e-11 S in space, which even at a fold is much less than `apart` in the parameters.
    static constexpr double apart=1e-4;
    bool twice(const Entry e[3]) const {
        Entry f[3]={e[0],e[1],e[2]};
        return three(f) && length2(min2(f[1].uv,f[2].uv))>apart;
    }

    // Touch point of two patches: two intersection curves of the same pair cross only where the patches touch (the
    // intersection is singular there, an X). Unknowns (a, b) in R^4; the square system: the difference A(a) - B(b) has
    // no component in the tangent plane of A, and the tangent vectors of B are perpendicular to the normal of A.
    // Newton, then the Krawczyk test (exact/krawczyk.h) on a box of radius 1e-6 around the solution: existence and
    // uniqueness. 1: touch point (the normal distance is zero), 0: the patches do not touch there (the polygons cross
    // where the curves only approach each other), -1: cannot be solved.
    int touch_point(int la,int lb,std::array<double,4>& y) const {
        const Patch& A=patch[la];
        const Patch& B=patch[lb];
        const double S_=S;
        auto g=[&](const std::array<double,4>& z) {
            V3 pa,au,av,pb,bu,bv;
            A.afg({z[0],z[1]},pa,au,av);
            B.afg({z[2],z[3]},pb,bu,bv);
            V3 n=unit(cross(au,av)),t1=unit(au),t2=cross(n,t1),d=pa-pb;
            return std::array<double,4>{dot(d,t1)/S_,dot(d,t2)/S_,dot(n,bu)/norm(bu),dot(n,bv)/norm(bv)};
        };
        constexpr double h=1e-5;
        // g carries the noise of the first derivatives (~1e-10): step to 1e-8, the Krawczyk test decides
        const bool conv=certain::newton<4>(g,y,h,.02,1e-8);
        if(trace()) std::cerr<<"touch point newton "<<la<<" x "<<lb<<" ("<<A.k->name<<" / "<<B.k->name<<") "<<conv<<" "<<y[0]<<","<<y[1]<<" / "<<y[2]<<","<<y[3]<<"\n";
        if(!conv) return -1;
        if(!A.contains({y[0],y[1]},1e-9) || !B.contains({y[2],y[3]},1e-9)) return -1;
        V3 pa,au,av;
        A.afg({y[0],y[1]},pa,au,av);
        const double gap=instr::abs(dot(pa-B.f({y[2],y[3]}),unit(cross(au,av))));
        if(trace()) std::cerr<<"touch point "<<la<<" x "<<lb<<" @"<<y[0]<<","<<y[1]<<" / "<<y[2]<<","<<y[3]<<" distance "<<gap<<"\n";
        if(!(gap<1e-9*S)) return 0;
        const bool zk=certain::krawczyk<4>(g,y,1e-6,h,1e-9);
        if(trace()) std::cerr<<"  krawczyk "<<zk<<"\n";
        if(!zk) return -1;
        // The same place in both patches: b as foot point of A(a) on B (Gauss-Newton; B is regular there). Along the
        // tangent plane a is determined only up to the Newton step.
        const V3 target=A.f({y[0],y[1]});
        for(int it=0;it<20;++it) {
            V3 pb,bu,bv;
            B.afg({y[2],y[3]},pb,bu,bv);
            V3 d=target-pb;
            double e=dot(bu,bu),f=dot(bu,bv),gg=dot(bv,bv),r1=dot(bu,d),r2=dot(bv,d),det=e*gg-f*f;
            if(!(det>0)) return -1;
            double du=(gg*r1-f*r2)/det,dv=(e*r2-f*r1)/det;
            y[2]+=du;y[3]+=dv;
            if(instr::abs(du)+instr::abs(dv)<1e-15) break;
        }
        if(!(norm(target-B.f({y[2],y[3]}))<1e-12*S)) return -1;
        return 1;
    }

    // Around a touch point the four sectors between the two curves alternate. For a union or intersection every sector
    // keeps exactly one of the two patches; if both patches keep the same sector (a difference of two solids that
    // touch on the same side), a wedge lies there between the patches that thins out towards the touch point, and two
    // such wedges touch each other only at the touch point: the result is not a manifold there (only reported; the
    // node is split per fan after the bounding).
    void pinch(int la,V2 a,int lb,V2 b) const {
        const Patch& A=patch[la];
        const Patch& B=patch[lb];
        constexpr int N=16;
        constexpr double eps=2e-2;
        int both=0;
        for(int i=0;i<N;++i) {
            const double h=2*PI*(i+.5)/N;
            V2 q=plus2(a,V2{eps*dmath::cos(h),eps*dmath::sin(h)});
            if(!A.contains(q,0)) continue;
            const V3 p=A.f(q);
            V2 r=b;
            for(int it=0;it<30;++it) {
                V3 pb,bu,bv;
                B.afg(r,pb,bu,bv);
                V3 d=p-pb;
                double e=dot(bu,bu),f=dot(bu,bv),g=dot(bv,bv),r1=dot(bu,d),r2=dot(bv,d),det=e*g-f*f;
                if(!(det>0)) break;
                r=plus2(r,V2{(g*r1-f*r2)/det,(e*r2-f*r1)/det});
            }
            if(!B.contains(r,0)) continue;
            if(command.choose(p,A.k->part)==1 && command.choose(B.f(r),B.k->part)==1) ++both;
        }
        if(trace()) std::cerr<<"touch point "<<la<<" x "<<lb<<": "<<both<<" of "<<N<<" directions keep both patches\n";
        // If both patches keep a sector, two wedges touch at the point: the node is split per fan after the bounding
        // (sweep/nonmanifold_nodes.cpp), the pieces become solids.
        (void)both;
    }

    // exact: an existing point within the bound becomes the inserted point (a crossing at a touch point: the curve
    // must pass exactly through the shared point there).
    void insert(Cut& c,V3 q,const Entry e[3],bool exact=false) {
        // Choose the order of the entries that fits the patches of the curve.
        double best=1e300;
        X4 bx{};
        size_t bk=0;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            if(i==j || e[i].patch!=c.a || e[j].patch!=c.b) continue;
            X4 x{e[i].uv[0],e[i].uv[1],e[j].uv[0],e[j].uv[1]};
            for(size_t k=0;k+1<c.x.size();++k) {
                double d=0;
                for(int m=0;m<4;++m) {
                    double a=c.x[k][m],b=c.x[k+1][m];
                    double lo=std::min(a,b),hi=std::max(a,b);
                    double dm=x[m]<lo?lo-x[m]:x[m]>hi?x[m]-hi:0;
                    d+=dm*dm;
                }
                if(d<best){best=d;bx=x;bk=k;}
            }
        }
        if(best>1e-4) {
            if(trace()) {
                std::cerr<<"triple point not on curve "<<c.a<<"x"<<c.b<<" best="<<best<<" q="<<q[0]<<","<<q[1]<<","<<q[2]<<" entries";
                for(int i=0;i<3;++i) std::cerr<<" "<<e[i].patch<<"@"<<e[i].uv[0]<<","<<e[i].uv[1];
                std::cerr<<"\n";
            }
            refuse("bounding: triple point does not lie on the curve");
        }
        for(size_t k=0;k<c.p.size();++k) if(norm(c.p[k]-q)<1e-9*S) {
            if(exact) {c.x[k]=bx;c.p[k]=q;}
            if(c.node[k]<0) c.node[k]=node(q);
            return;
        }
        c.x.insert(c.x.begin()+bk+1,bx);
        c.p.insert(c.p.begin()+bk+1,q);
        c.node.insert(c.node.begin()+bk+1,node(q));
    }

    // ------------------------------------------------------------ swallowtails
    // A self-intersection of a patch whose two foot points coincide in the middle ends there on an edge of regression.
    // The curve runs mirror-symmetrically through the diagonal in the four parameters: keep the half up to the
    // coincidence point S. The middle m = (u0+u1)/2 is even in the separation rho, so S follows from points with small
    // rho (Richardson in rho^2). An auxiliary edge from S to the boundary of the patch, on the side that stays, splits
    // the face that would otherwise use the edge of regression on both sides.
    // The shell keeps this object alive, the meshes have done their work.
    void drop_nets() {for(Net& n:patch) n=Net{};}

    // The tip of a swallowtail from its own equations: J = (du x dv) . n vanishes, and so does the derivative of J along the direction k
    // that the patch maps to zero there (the fold runs along k). For a patch with exact derivatives. A flat swallowtail needs it: its two
    // foot points then coincide in space to the last digit long before they meet, and the middle between them says nothing any more.
    struct Tip {V2 at,k;};
    std::optional<Tip> swallowtail_tip(const Patch& L,V2 near,V2 along) const {
        if(!L.k->jet || !L.k->outer) return {};
        auto J=[&](V2 p){return sense(L,p,{});};
        auto collapsing=[&](V2 p) {
            V3 x,fu,fv;
            L.afg(p,x,fu,fv);
            // eigenvector with the smallest eigenvalue of the first fundamental form
            const double E=dot(fu,fu),F=dot(fu,fv),G=dot(fv,fv),l=.5*(E+G)-instr::sqrt(.25*(E-G)*(E-G)+F*F);
            V2 k=instr::abs(l-G)>instr::abs(l-E)?V2{l-G,F}:V2{F,l-E};
            const double n=length2(k);
            if(!(n>0)) return along;
            return mul2((in2(k,along)<0?-1:1)/n,k);
        };
        V3 x,fu,fv;
        L.afg(near,x,fu,fv);
        const double size=dot(fu,fu)+dot(fv,fv);
        auto g=[&](const certain::Vec<2>& y) {
            constexpr double h=1e-3;
            const V2 p{y[0],y[1]},k=collapsing(p);
            const double a=J(plus2(p,mul2(h,k)))-J(min2(p,mul2(h,k))),b=J(plus2(p,mul2(2*h,k)))-J(min2(p,mul2(2*h,k)));
            return certain::Vec<2>{J(p)/size,(8*a-b)/(12*h)/size};
        };
        certain::Vec<2> y{near[0],near[1]};
        if(!certain::newton<2>(g,y,1e-5,.05,1e-10)) return {};
        return Tip{{y[0],y[1]},collapsing({y[0],y[1]})};
    }
    // The two foot points y of a self-intersection of L close to each other, moved along wn until they coincide in space, or as nearly as they can.
    bool across(const Patch& L,V2 wn,X4& y) const {
        for(int it=0;it<20;++it) {
            V3 x0,u0,v0,x1,u1,v1;
            L.afg({y[0],y[1]},x0,u0,v0);
            L.afg({y[2],y[3]},x1,u1,v1);
            const V3 n0=wn[0]*u0+wn[1]*v0,n1=wn[0]*u1+wn[1]*v1,ca=n0-n1,cb=.5*(n0+n1),r=x1-x0;
            const double aa=dot(ca,ca),ab=dot(ca,cb),bb=dot(cb,cb),det=aa*bb-ab*ab;
            if(!(det>0)) return false;
            const double shift=(bb*dot(ca,r)-ab*dot(cb,r))/det,turn=(aa*dot(cb,r)-ab*dot(ca,r))/det;
            for(int m=0;m<2;++m) {y[m]+=(shift+.5*turn)*wn[m];y[2+m]+=(shift-.5*turn)*wn[m];}
            if(instr::abs(shift)+instr::abs(turn)<1e-14) break;
        }
        return true;
    }
    // The tail of the self-intersection c of patch L from node i on: the middle and the transverse part of the separation as polynomials
    // in rho^2, by least squares through points from the separation there to a third of it. False if they do not follow such a tail.
    // With a known tip the tail runs from there, and counts by its deviation in space.
    bool fit_tail(Cut& c,const Patch& L,size_t i,const std::optional<Tip>& tip={}) const {
        auto delta=[](const X4& y){return V2{y[0]-y[2],y[1]-y[3]};};
        V2 wd=delta(c.x[i]);
        double r0=length2(wd);
        if(!(r0>0)) return false;
        wd=mul2(1/r0,wd);
        V2 wn{-wd[1],wd[0]};
        X4 cv{wd[0],wd[1],-wd[0],-wd[1]};
        const double rq=in2(delta(c.x[i]),wd);
        // points from rq to rq/3
        constexpr int NP=40;
        std::vector<X4> row;
        std::vector<double> rho;
        {
            X4 q=c.x[i],prior=c.x[i];
            double rv=rq;
            for(int k=1;k<=NP && !tip;++k) {
                double rk=rq*(1-(2./3)*k/NP);
                X4 y=q;
                if(k>1) for(int m=0;m<4;++m) y[m]=q[m]+(q[m]-prior[m])*(rv-rk)/(rho.size()>1?rho[rho.size()-2]-rv:rq-rv);
                if(!newton(L,L,y,cv,rk,60)) return false;
                prior=q;q=y;rv=rk;
                row.push_back(y);rho.push_back(rk);
            }
        }
        auto& st=c.tail;
        st.on=true;st.w=wd;st.n=wn;
        st.x0=c.x[i];st.r0=rq;
        st.z0=rq*rq;st.zlo=tip?0:rho.back()*rho.back();
        st.m0={(c.x[i][0]+c.x[i][2])/2,(c.x[i][1]+c.x[i][3])/2};
        st.e0=in2(delta(c.x[i]),wn)/rq;
        {
            // weighted least squares (weight rho^3: the noise goes as 1/rho^3)
            static constexpr int P=Cut::Tail::P;
            struct Sample {double z,g,m0,m1,e;};
            auto least=[&](const std::vector<Sample>& data) {
                double A[P][P]{},bm0[P]{},bm1[P]{},be[P]{};
                for(const Sample& q:data) {
                    double T[P];
                    Cut::Tail::base(st.t(q.z),T);
                    for(auto& v:T) v*=q.z-st.z0;
                    for(int a=0;a<P;++a) {
                        for(int b=0;b<P;++b) A[a][b]+=q.g*T[a]*T[b];
                        bm0[a]+=q.g*T[a]*q.m0;bm1[a]+=q.g*T[a]*q.m1;be[a]+=q.g*T[a]*q.e;
                    }
                }
                std::array<std::array<double,P>,P> M;
                std::array<double,P> r,x;
                double u0[P],u1[P];
                double* right[3]={bm0,bm1,be};
                double* uitk[3]={u0,u1,st.ae};
                for(int o=0;o<3;++o) {
                    for(int a=0;a<P;++a) {for(int c2=0;c2<P;++c2) M[a][c2]=A[a][c2];r[a]=right[o][a];}
                    if(!loose<P>(M,r,x)) return false;
                    for(int a=0;a<P;++a) uitk[o][a]=x[a];
                }
                for(int a=0;a<P;++a) st.am[a]={u0[a],u1[a]};
                return true;
            };
            auto sample=[&](const X4& y,double rh,double g) {
                return Sample{rh*rh,g,(y[0]+y[2])/2-st.m0[0],(y[1]+y[3])/2-st.m0[1],in2(delta(y),wn)/rh-st.e0};
            };
            std::vector<Sample> data;
            if(tip) {
                // Along the direction that collapses, the place of the middle is nothing in space, and the points say nothing about it: it runs
                // evenly in rho^2 from the tip to node i. Across it the middle and the direction of the separation are well determined: solve
                // those two at a row of separations.
                const Sample end{0,1e6,tip->at[0]-st.m0[0],tip->at[1]-st.m0[1],in2(tip->k,wn)/in2(tip->k,wd)-st.e0};
                for(int a=0;a<P;++a) {st.am[a]={0,0};st.ae[a]=0;}
                st.am[0]={-end.m0/st.z0,-end.m1/st.z0};
                st.ae[0]=-end.e/st.z0;
                constexpr int n=24,checks=61;
                data.push_back(end);
                for(int k=1;k<=n;++k) {
                    X4 y=st.point(rq*k/n);
                    if(!across(L,wn,y)) return false;
                    data.push_back(sample(y,rq*k/n,1));
                }
                if(!least(data)) return false;
                double off=0;
                for(int k=1;k<=checks;++k) off=std::max(off,gap(L,L,st.point(rq*k/checks)));
                if(trace()) std::cerr<<"  tail from the tip "<<tip->at[0]<<","<<tip->at[1]<<" to separation "<<rq<<": off by "<<off/S<<" S\n";
                return off<1e-11*S;
            }
            for(size_t k=0;k<row.size();++k) data.push_back(sample(row[k],rho[k],dmath::pow(rho[k]/rq,6)));
            if(!least(data)) return false;
            double error=0;
            for(size_t k=0;k<row.size();++k) {
                X4 y=st.point(rho[k]);
                double d=0;
                for(int m=0;m<4;++m) d=std::max(d,instr::abs(y[m]-row[k][m]));
                error=std::max(error,d*dmath::pow(rho[k]/rq,3));
            }
            if(trace()) std::cerr<<"  tail fit error "<<error<<" from separation "<<rq<<"\n";
            // The points carry noise (condition 1/rho^3, weighted ~1e-8 with arbitrary sign); the polynomial
            // averages it out. The bound checks only the model, with margin above that noise.
            return error<1e-7;
        }
    }
    // The tail from the tip itself, on given patches, up to node i, before node last: the first one from which it fits.
    bool long_tail(Cut& c,const Patch& L,const size_t last,size_t& i) const {
        if(!given) return false;
        auto apart=[&](size_t k){return min2(at2(c.x[k],0),at2(c.x[k],1));};
        std::optional<Tip> tip;
        for(size_t k=1;k<=last;++k) {
            if(!(length2(apart(k))<.2)) continue;
            if(!tip) tip=swallowtail_tip(L,mul2(.5,plus2(at2(c.x[k],0),at2(c.x[k],1))),apart(k));
            if(tip && fit_tail(c,L,k,tip)) {i=k;return true;}
        }
        return false;
    }
    void swallows() {
        const size_t n0=cut.size();
        for(size_t ci=0;ci<n0;++ci) {
            if(cut[ci].a!=cut[ci].b || cut[ci].is_closed) continue;
            {
                const X4 &u=cut[ci].x.front(),&v=cut[ci].x.back();
                if(!(instr::abs(u[0]-v[2])+instr::abs(u[1]-v[3])+instr::abs(u[2]-v[0])+instr::abs(u[3]-v[1])<1e-6)) continue;
            }
            Cut& c=cut[ci];
            const int l=c.a;
            const Patch& L=patch[l];
            auto delta=[](const X4& y){return V2{y[0]-y[2],y[1]-y[3]};};
            V2 w0=delta(c.x.front());
            size_t i=0;
            while(i+1<c.x.size() && in2(delta(c.x[i+1]),w0)>0) ++i;
            if(i+1>=c.x.size() || i==0) refuse("bounding: swallowtail without a coincidence point");
            // Start at a node with ample separation: for small rho the middle is ill-conditioned along the separation
            // (condition 1/rho^3).
            const bool certain=long_tail(c,L,i,i);
            while(!certain && i>1 && length2(delta(c.x[i]))<2e-2) --i;
            // A flat swallowtail needs more: back along the curve until the points determine the tail.
            if(!certain && !fit_tail(c,L,i)) {
                size_t far=i;
                while(far>1 && length2(delta(c.x[far]))<.1) --far;
                const X4& y=c.x[far];
                const auto tip=swallowtail_tip(L,{.5*(y[0]+y[2]),.5*(y[1]+y[3])},delta(y));
                if(!tip) refuse("bounding: tail of a swallowtail cannot be fitted");
                while(!fit_tail(c,L,i,tip)) if(i--<=1) refuse("bounding: tail of a swallowtail cannot be fitted");
            }
            const auto& st=c.tail;
            const V2 wn=st.n;
            const double rq=st.r0;
            V2 S0=st.middle(0);
            if(!L.contains(S0,1e-9)) refuse("bounding: coincidence point of a swallowtail outside the patch");
            apexes[l].push_back(S0);
            if(trace()) {V3 s3=L.f(S0);std::cerr<<"swallowtail patch "<<l<<" S="<<S0[0]<<","<<S0[1]<<" rho "<<rq<<" space "<<s3[0]<<","<<s3[1]<<","<<s3[2]<<"\n";}
            std::vector<X4> x(c.x.begin(),c.x.begin()+i+1);
            for(double f:{.8,.6,.4,.25,.12,.05}) x.push_back(st.point(f*rq));
            x.push_back({S0[0],S0[1],S0[0],S0[1]});
            c.x=x;
            c.p.clear();
            for(auto& y:c.x) c.p.push_back(point(L,y));
            c.end[1]=Cut::End{};
            // A tip that certainly lies inside the result bounds nothing: the region around it is left out as a whole, with the end of the
            // curve in it.
            if(given && command.choose && command.choose(L.f(S0),L.k->part)==-1) {
                if(trace()) std::cerr<<"  inside the result\n";
                continue;
            }
            // the side that stays: there du x dv has the same sense as in the middle of the patch (an even number of
            // reversals along the way there)
            V2 nrm=wn;
            V2 mid{0,0};
            for(auto qd:L.dom) mid=plus2(mid,qd);
            mid=mul2(1./L.n(),mid);
            auto folds=[&](V2 target) {
                int tally=0;
                V3 previous{};
                constexpr int N=600;
                for(int k=0;k<=N;++k) {
                    V2 uu=plus2(mid,mul2(double(k)/N,min2(target,mid)));
                    V3 x3,fu,fv;
                    L.afg(uu,x3,fu,fv);
                    V3 nn=cross(fu,fv);
                    if(k>0 && dot(nn,previous)<0) ++tally;
                    previous=nn;
                }
                return tally;
            };
            double eps=1e-4;
            int flank=0;
            if(L.k->outer) {
                // The side that stays does not lie behind the fold: there du x dv points along with the outward
                // normal.
                auto sense=[&](V2 uu) {
                    V3 x3,fu,fv;
                    L.afg(uu,x3,fu,fv);
                    return dot(cross(fu,fv),L.k->outer(uu[0],uu[1]));
                };
                for(double e2:{1e-4,1e-3,1e-5}) {
                    double a1=sense(plus2(S0,mul2(e2,nrm))),a2=sense(plus2(S0,mul2(-e2,nrm)));
                    if(a1>0 && a2<0) {flank=1;break;}
                    if(a1<0 && a2>0) {flank=-1;break;}
                }
                if(!flank) refuse("bounding: side of a swallowtail cannot be determined");
            }
            if(!flank) {
                // without a normal field: an even number of reversals from the middle
                int op=folds(plus2(S0,mul2(eps,nrm))),down=folds(plus2(S0,mul2(-eps,nrm)));
                if(op%2==0 && down%2==1) flank=1;
                else if(op%2==1 && down%2==0) flank=-1;
                else refuse("bounding: side of a swallowtail cannot be determined");
            }
            {
                // Check with the choice function itself: on the side that stays the sheet lies on the boundary, on the
                // other side inside the result. (For an ordinary swallowtail that is the side without the fold; at the
                // end of a double curve at a blown-up pole not always.)
                int choice=0;
                for(double e2:{2e-3,5e-3,1e-2,2e-2,5e-2}) {
                    V2 p1=plus2(S0,mul2(e2,nrm)),p2=plus2(S0,mul2(-e2,nrm));
                    if(!L.contains(p1,0) || !L.contains(p2,0)) break;
                    int k1=command.choose(L.f(p1),L.k->part),k2=command.choose(L.f(p2),L.k->part);
                    if(k1==1 && k2==-1) {choice=1;break;}
                    if(k1==-1 && k2==1) {choice=-1;break;}
                }
                if(choice && choice!=flank) {
                    if(trace()) std::cerr<<"  side by the normal "<<flank<<", by the choice "<<choice<<"\n";
                    flank=choice;
                }
            }
            if(trace()) std::cerr<<"  side "<<flank<<"\n";
            // ray to the boundary that crosses no curve
            auto crosses=[&](V2 a0,V2 a1) {
                for(size_t cj=0;cj<cut.size();++cj) for(int d=0;d<2;++d) {
                    const Cut& k=cut[cj];
                    if((d?k.b:k.a)!=l || k.seam) continue;
                    for(size_t m=0;m+1<k.x.size();++m) {
                        V2 p0{k.x[m][2*d],k.x[m][2*d+1]},p1{k.x[m+1][2*d],k.x[m+1][2*d+1]};
                        V2 r=min2(a1,a0),t=min2(p1,p0);
                        double den=kr2(r,t);
                        if(den==0) continue;
                        double ta=kr2(min2(p0,a0),t)/den,tb=kr2(min2(p0,a0),r)/den;
                        if(ta>1e-9 && ta<=1 && tb>=0 && tb<=1) {
                            if(trace()) std::cerr<<"  auxiliary edge "<<a0[0]<<","<<a0[1]<<" -> "<<a1[0]<<","<<a1[1]<<" crosses curve "<<cj<<" part "<<d<<" piece "<<m<<" ta "<<ta<<" tb "<<tb<<"\n";
                            return true;
                        }
                    }
                }
                return false;
            };
            // On the side where the double curve itself ends the auxiliary edge would cut off a face of three edges, and those get no surface
            // of their own: first the other sides.
            const int own_side=given && c.end[0].patch==l?c.end[0].side:-1;
            bool done=false;
            for(int turn=own_side<0?1:0;turn<2;++turn) for(int hk=0;hk<12 && !done;++hk) for(int sg:{1,-1}) {
                if(done || (hk==0 && sg<0)) continue;
                double h=sg*hk*7.5*PI/180;
                V2 d=mul2(flank,nrm);
                d={dmath::cos(h)*d[0]-dmath::sin(h)*d[1],dmath::sin(h)*d[0]+dmath::cos(h)*d[1]};
                double tmin=1e300;
                int zmin=-1;
                for(int zz=0;zz<L.n();++zz) {
                    V2 a0=L.dom[zz],a1=L.dom[(zz+1)%L.n()],e=min2(a1,a0);
                    double den=kr2(d,e);
                    if(instr::abs(den)<1e-14) continue;
                    double t=kr2(min2(a0,S0),e)/den,u=kr2(min2(a0,S0),d)/den;
                    if(t>1e-9 && u>=-1e-12 && u<=1+1e-12 && t<tmin) {tmin=t;zmin=zz;}
                }
                if(zmin<0 || (turn==0 && zmin==own_side)) continue;
                V2 Q=plus2(S0,mul2(tmin,d));
                if(crosses(S0,Q)) continue;
                Cut h2;
                h2.a=h2.b=l;
                h2.seam=true;
                constexpr int M=8;
                for(int k=0;k<=M;++k) {
                    V2 uu=plus2(S0,mul2(double(k)/M,min2(Q,S0)));
                    h2.x.push_back({uu[0],uu[1],uu[0],uu[1]});
                    h2.p.push_back(L.f(uu));
                }
                V2 a0=L.dom[zmin],e=min2(L.dom[(zmin+1)%L.n()],a0);
                h2.end[1]={l,zmin,std::clamp(in2(min2(Q,a0),e)/in2(e,e),0.,1.)};
                add(std::move(h2));
                done=true;
            }
            if(!done) refuse("bounding: no free auxiliary edge from a swallowtail");
        }
    }

    // Divide piece k of a curve into n pieces with exact intermediate points.
    bool refine(Cut& c,size_t k,int n) {
        const Patch& A=patch[c.a];
        const Patch& B=patch[c.b];
        X4 x0=c.x[k],x1=c.x[k+1],d;
        double l2=0;
        for(int m=0;m<4;++m) {d[m]=x1[m]-x0[m];l2+=d[m]*d[m];}
        if(!(l2>1e-16)) return false;
        std::vector<X4> created;
        for(int i=1;i<n;++i) {
            X4 y;
            double c0=0;
            for(int m=0;m<4;++m) {y[m]=x0[m]+d[m]*i/n;c0+=d[m]*y[m];}
            if(!newton(A,B,y,d,c0)) return false;
            created.push_back(y);
        }
        std::vector<V3> p;
        for(auto& y:created) p.push_back(point(A,y));
        c.x.insert(c.x.begin()+k+1,created.begin(),created.end());
        c.p.insert(c.p.begin()+k+1,p.begin(),p.end());
        return true;
    }

    void triple_points(int rounded=0) {
        // A self-intersection of a patch whose two foot points coincide in the middle ends on an edge of regression (a
        // swallowtail). The subdivision knows no curve that ends in the interior of a patch.
        for(auto& c:cut) {
            if(c.a!=c.b || c.is_closed) continue;
            const X4 &u=c.x.front(),&v=c.x.back();
            if(instr::abs(u[0]-v[2])+instr::abs(u[1]-v[3])+instr::abs(u[2]-v[0])+instr::abs(u[3]-v[1])<1e-6)
                refuse("bounding: swallowtail (self-intersection that ends on an edge of regression)");
        }
        // A curve that touches a collapsed side in the middle of its course passes the point where the patch
        // degenerates: its foot point jumps along the side there and the parameter curve is not smooth. (The dense row
        // of points towards a pole end does not count: there the curve no longer runs away from the side.)
        if(rounded==0) for(auto& c:cut) for(int d=0;d<2;++d) {
            const Patch& L=patch[d?c.b:c.a];
            for(int z=0;z<L.n();++z) {
                if(!L.pole[z]) continue;
                const size_t n=c.x.size();
                std::vector<double> b(n);
                for(size_t k=0;k<n;++k) b[k]=L.inner(z,{c.x[k][2*d],c.x[k][2*d+1]});
                std::vector<double> before(n),after(n);
                for(size_t k=0;k<n;++k) before[k]=std::max(k?before[k-1]:0.,b[k]);
                for(size_t k=n;k-->0;) after[k]=std::max(k+1<n?after[k+1]:0.,b[k]);
                for(size_t k=1;k+1<n;++k) if(b[k]<1e-3 && before[k-1]>1e-2 && after[k+1]>1e-2) {
                    if(trace()) std::cerr<<"pole in the middle of curve "<<c.a<<" ("<<patch[c.a].k->name<<") x "<<c.b<<" ("<<patch[c.b].k->name<<") part "<<d<<" side "<<z<<" k "<<k<<"/"<<n<<"\n";
                    refuse("bounding: intersection curve through the degenerate point of a patch (tangent through a corner)");
                }
            }
        }
        for(auto& c:cut) c.node.assign(c.x.size(),-1);
        struct Branch {int c,part;};
        std::vector<std::pair<V3,std::array<Entry,3>>> points;
        std::vector<std::array<int,3>> curves_;
        std::set<std::pair<int,size_t>> refining;
        struct Crossing {V3 x;std::array<Entry,3> e;int c1,c2;};
        std::vector<Crossing> crossings;
        // What two curves of a patch give where their polygons cross: pieces to refine, a triple point, or a place where two patches touch
        // (decided 1, not 0, or impossible to tell -1, see touch_point). Per patch side by side; then they count in order.
        struct Meeting {
            enum {fine,point,touch} kind;
            int c1,c2;
            size_t k,m;                          // the pieces
            V3 x;                                // the point; touch: about
            std::array<Entry,3> e;
            int decided;
        };
        std::vector<std::vector<Meeting>> meetings(patch.size());
        each(patch.size(),[&](size_t number) {
            const int l=int(number);
            auto& found=meetings[number];
            std::vector<Branch> branch;
            for(int i:curves_on(l)) {
                if(cut[i].a==l) branch.push_back({i,0});
                if(cut[i].b==l && !cut[i].seam) branch.push_back({i,1});
            }
            for(size_t i=0;i<branch.size();++i) for(size_t j=i+1;j<branch.size();++j) {
                const Cut& c1=cut[branch[i].c];
                const Cut& c2=cut[branch[j].c];
                int d1=branch[i].part,d2=branch[j].part;
                auto uv=[](const Cut& c,int d,size_t k){return V2{c.x[k][2*d],c.x[k][2*d+1]};};
                for(size_t k=0;k+1<c1.x.size();++k) for(size_t m=0;m+1<c2.x.size();++m) {
                    V2 a=uv(c1,d1,k),b=uv(c1,d1,k+1),p=uv(c2,d2,m),q=uv(c2,d2,m+1);
                    if(std::max(a[0],b[0])<std::min(p[0],q[0]) || std::max(p[0],q[0])<std::min(a[0],b[0]) ||
                       std::max(a[1],b[1])<std::min(p[1],q[1]) || std::max(p[1],q[1])<std::min(a[1],b[1])) continue;
                    V2 r=min2(b,a),s=min2(q,p);
                    double den=kr2(r,s);
                    if(den==0) continue;
                    double t=kr2(min2(p,a),s)/den,u=kr2(min2(p,a),r)/den;
                    if(t<0 || t>=1 || u<0 || u>=1) continue;
                    // End points on the same side are no crossing.
                    bool edge1=(k==0 && t<1e-9) || (k+2==c1.x.size() && t>1-1e-9);
                    bool edge2=(m==0 && u<1e-9) || (m+2==c2.x.size() && u>1-1e-9);
                    if(edge1 && edge2) continue;
                    {
                        // Two curves that end at the same place (a curve that continues across a shared side) can just
                        // overlap there.
                        V2 x=plus2(a,mul2(t,r));
                        auto end_dist=[&](const Cut& c,int d) {
                            return std::min(length2(min2(x,uv(c,d,0))),length2(min2(x,uv(c,d,c.x.size()-1))));
                        };
                        if(end_dist(c1,d1)<1e-6 && end_dist(c2,d2)<1e-6) continue;
                        // The same for a curve and its continuation across a shared side along which the two
                        // neighboring patches touch: at the common end both patches coincide to second order, the
                        // polygons can overlap there at a distance below the cell of the mesh.
                        bool follow_up=false;
                        if(!c1.is_closed && !c2.is_closed && branch[i].c!=branch[j].c) for(int e1=0;e1<2 && !follow_up;++e1) for(int e2=0;e2<2;++e2) {
                            const auto& E1=c1.end[e1];
                            const auto& E2=c2.end[e2];
                            if(E1.patch<0 || E2.patch<0) continue;
                            V3 q1=e1?c1.p.back():c1.p.front(),q2=e2?c2.p.back():c2.p.front();
                            if(!(norm(q1-q2)<1e-9*S) || !(norm(patch[l].f(x)-q1)<hcel)) continue;
                            auto it=neighbor.find({E1.patch,E1.side});
                            if(it!=neighbor.end() && it->second==std::make_pair(E2.patch,E2.side)) {follow_up=true;break;}
                        }
                        if(follow_up) continue;
                    }
                    if(branch[i].c==branch[j].c && std::max(k,m)-std::min(k,m)<=1) continue;
                    auto other=[&](const Cut& c,int d,size_t k,double t) {
                        int od=1-d;
                        V2 x{c.x[k][2*od],c.x[k][2*od+1]},y{c.x[k+1][2*od],c.x[k+1][2*od+1]};
                        return Entry{od?c.b:c.a,plus2(x,mul2(t,min2(y,x)))};
                    };
                    Entry e[3]={{l,plus2(a,mul2(t,r))},other(c1,d1,k,t),other(c2,d2,m,u)};
                    if(e[1].patch==e[2].patch && branch[i].c!=branch[j].c && e[1].patch!=l && !(given && twice(e))) {
                        // Two intersection curves of the same pair of patches: a crossing where the patches touch
                        // (isolated with certainty), or polygons that only approach each other (refine).
                        const int lb=e[1].patch;
                        const V3 about=patch[l].f(e[0].uv);
                        std::array<double,4> y{e[0].uv[0],e[0].uv[1],.5*(e[1].uv[0]+e[2].uv[0]),.5*(e[1].uv[1]+e[2].uv[1])};
                        int rp=touch_point(l,lb,y);
                        if(rp<0) {
                            // from the other patch (the normal of that patch as reference)
                            std::array<double,4> z{.5*(e[1].uv[0]+e[2].uv[0]),.5*(e[1].uv[1]+e[2].uv[1]),e[0].uv[0],e[0].uv[1]};
                            rp=touch_point(lb,l,z);
                            y={z[2],z[3],z[0],z[1]};
                        }
                        found.push_back({Meeting::touch,branch[i].c,branch[j].c,k,m,about,{Entry{l,{y[0],y[1]}},Entry{lb,{y[2],y[3]}},Entry{lb,{y[2],y[3]}}},rp});
                        continue;
                    }
                    Entry e0[3]={e[0],e[1],e[2]};
                    if(!three(e)) {
                        if(trace()) {
                            std::cerr<<"triple point curves "<<branch[i].c<<" ("<<c1.a<<"x"<<c1.b<<") "<<branch[j].c<<" ("<<c2.a<<"x"<<c2.b<<") k="<<k<<"/"<<c1.x.size()<<" m="<<m<<"/"<<c2.x.size()<<" t="<<t<<" u="<<u<<"\n  begin";
                            for(int q=0;q<3;++q) std::cerr<<" "<<e0[q].patch<<"@"<<e0[q].uv[0]<<","<<e0[q].uv[1];
                            std::cerr<<"\n  end ";
                            for(int q=0;q<3;++q) std::cerr<<" "<<e[q].patch<<"@"<<e[q].uv[0]<<","<<e[q].uv[1];
                            std::cerr<<"\n";
                        }
                        // No solution inside the three domains: the polygons cross where the curves only approach each
                        // other. Refine both pieces with exact points and subdivide again.
                        found.push_back({Meeting::fine,branch[i].c,branch[j].c,k,m,{},{},0});
                        continue;
                    }
                    V3 x=patch[l].f(e[0].uv);
                    {
                        // On a side shared by two of the three patches a curve continues in the neighboring patch: no
                        // triple point.
                        bool side=false;
                        for(int p1=0;p1<3 && !side;++p1) for(int z=0;z<patch[e[p1].patch].n() && !side;++z) {
                            auto it=neighbor.find({e[p1].patch,z});
                            if(it==neighbor.end()) continue;
                            int other=it->second.first;
                            bool part=false;
                            for(int p2=0;p2<3;++p2) if(p2!=p1 && e[p2].patch==other) part=true;
                            if(part && project(patch[e[p1].patch],z,x).second<1e-8*S) side=true;
                        }
                        if(side) continue;
                    }
                    found.push_back({Meeting::point,branch[i].c,branch[j].c,k,m,x,{e[0],e[1],e[2]},0});
                }
            }
        });
        for(auto& list:meetings) for(const Meeting& w:list) {
            if(w.kind==Meeting::touch) {
                // already found from the other patch
                if(std::any_of(crossings.begin(),crossings.end(),[&](const Crossing& kr) {
                    return norm(kr.x-w.x)<2*hcel && ((kr.c1==w.c1 && kr.c2==w.c2) || (kr.c1==w.c2 && kr.c2==w.c1));
                })) continue;
                if(w.decided<0) refuse("bounding: two intersection curves of the same patches cross (touch point cannot be isolated with certainty)");
                if(w.decided>0) {
                    const V3 x=patch[size_t(w.e[0].patch)].f(w.e[0].uv);
                    if(std::none_of(crossings.begin(),crossings.end(),[&](const Crossing& kr) {return norm(kr.x-x)<1e-7*S;})) crossings.push_back({x,w.e,w.c1,w.c2});
                    continue;
                }
            }
            if(w.kind!=Meeting::point) {
                refining.insert({w.c1,w.k});
                refining.insert({w.c2,w.m});
            } else if(std::none_of(points.begin(),points.end(),[&](const auto& p) {return norm(p.first-w.x)<1e-9*S;})) {
                points.push_back({w.x,w.e});
                curves_.push_back({w.c1,w.c2,-1});
            }
        }
        if(!refining.empty()) {
            if(rounded>=12) refuse("bounding: triple point cannot be solved");
            for(auto it=refining.rbegin();it!=refining.rend();++it)
                if(!refine(cut[it->first],it->second,8)) refuse("bounding: triple point cannot be solved");
            triple_points(rounded+1);
            return;
        }
        std::vector<int> third(points.size(),-1);
        bool missing=false;
        for(size_t i=0;i<points.size();++i) {
            auto& [x,e]=points[i];
            int c3=-1;
            double best=2*hcel;
            if(given) {
                const X4 y{e[1].uv[0],e[1].uv[1],e[2].uv[0],e[2].uv[1]};
                c3=curve_through(e[1].patch,e[2].patch,y);
                if(c3<0 && e[1].patch==e[2].patch) c3=curve_through(e[1].patch,e[2].patch,{y[2],y[3],y[0],y[1]});
            } else for(int c=0;c<int(cut.size());++c) {
                auto& s=cut[c];
                if(c==curves_[i][0] || c==curves_[i][1]) continue;
                bool past=(s.a==e[1].patch && s.b==e[2].patch) || (s.a==e[2].patch && s.b==e[1].patch);
                if(!past) continue;
                for(size_t k=0;k+1<s.p.size();++k) {
                    V3 a=s.p[k],d=s.p[k+1]-a;
                    double l=std::clamp(dot(x-a,d)/std::max(dot(d,d),1e-300),0.,1.);
                    double dist=norm(a+l*d-x);
                    if(dist<best){best=dist;c3=c;}
                }
            }
            if(c3<0) {
                if(trace()) std::cerr<<"triple point "<<x[0]<<","<<x[1]<<","<<x[2]<<" patches "<<e[0].patch<<" "<<e[1].patch<<" "<<e[2].patch
                                     <<" curves "<<curves_[i][0]<<" "<<curves_[i][1]<<" without a third curve\n";
                double hint=unknown;
                if(given && given_up.count(std::minmax(e[1].patch,e[2].patch)) && verdict(patch[size_t(e[0].patch)],e[0].uv,hint)==-1) continue;
                if(rounded>=(given?12:3)) refuse("bounding: triple point without a third intersection curve");
                // The third curve was missing among the starting points: follow it from the triple point and then
                // subdivide again.
                missing=true;
                seed(e[1].patch,e[2].patch,{e[1].uv[0],e[1].uv[1],e[2].uv[0],e[2].uv[1]});
            }
            third[i]=c3;
        }
        if(missing) {
            triple_points(rounded+1);
            return;
        }
        for(size_t i=0;i<points.size();++i) {
            auto& [x,e]=points[i];
            for(int c:{curves_[i][0],curves_[i][1],third[i]}) if(c>=0) insert(cut[c],x,e.data());
        }
        for(auto& kr:crossings) {
            pinch(kr.e[0].patch,kr.e[0].uv,kr.e[1].patch,kr.e[1].uv);
            for(int c:{kr.c1,kr.c2}) insert(cut[c],kr.x,kr.e.data(),true);
        }
        if(trace() && !crossings.empty()) std::cerr<<"bounding: "<<crossings.size()<<" crossings at a touch point\n";
        // Ends that are the same point get one node, that of the first of them.
        std::vector<int> first(2*cut.size());
        std::iota(first.begin(),first.end(),0);
        auto lead=[&](int i){while(first[size_t(i)]!=i) i=first[size_t(i)];return i;};
        for(int i=0;i<int(first.size());++i) if(const int j=cut[size_t(i/2)].same[i%2];j>=0) {
            const int x=lead(i),y=lead(j);
            first[size_t(std::max(x,y))]=std::min(x,y);
        }
        if(given) for(int i=0;i<int(first.size());++i) {
            const Cut& c=cut[size_t(lead(i)/2)];
            end_in(cut[size_t(i/2)],i%2,lead(i)%2?c.p.back():c.p.front());
        }
        auto end_node=[&](int i){const Cut& c=cut[size_t(lead(i)/2)];return node(lead(i)%2?c.p.back():c.p.front());};
        for(auto& c:cut) {
            const int number=int(&c-cut.data());
            c.node.front()=end_node(2*number);
            c.node.back()=end_node(2*number+1);
            int n=0;
            for(int k:c.node) if(k>=0) ++n;
            if(c.is_closed && n<4) {
                size_t m=c.x.size()/2;
                if(c.node[m]<0) c.node[m]=node(c.p[m]);
                size_t m2=c.x.size()/4;
                if(c.node[m2]<0) c.node[m2]=node(c.p[m2]);
            }
            c.arc.assign(c.p.size(),0);
            for(size_t k=1;k<c.p.size();++k) {
                double q=0;
                for(int m=0;m<4;++m) q+=(c.x[k][m]-c.x[k-1][m])*(c.x[k][m]-c.x[k-1][m]);
                c.arc[k]=c.arc[k-1]+instr::sqrt(q);
            }
            // Towards a degenerate end (two patches that touch along their shared side) the points lie on lines
            // parallel to that side, at halving distances: take the arc length there proportional to the distance to
            // the side, otherwise the edge gets a kink in its parameter.
            for(int e=0;e<2 && c.a!=c.b;++e) {
                const auto& E=c.end[e];
                const size_t n=c.x.size();
                if(E.patch<0 || !E.dense(n)) continue;
                const int part=E.patch==c.a?0:1;
                const Patch& L=patch[E.patch];
                auto spot=[&](size_t i){return e?n-1-i:i;};   // i=0 at the end
                std::vector<double> eps(size_t(E.touch)+1);
                bool rises=true;
                for(size_t i=0;i<eps.size();++i) {
                    const X4& y=c.x[spot(i)];
                    eps[i]=E.tongue?double(i):std::max(0.,L.inner(E.side,{y[2*part],y[2*part+1]}));
                    if(i && !(eps[i]>eps[i-1])) rises=false;
                }
                if(!rises || !(eps[0]<1e-9)) continue;
                const double B0=c.arc[spot(0)],B1=c.arc[spot(eps.size()-1)];
                for(size_t i=1;i+1<eps.size();++i) c.arc[spot(i)]=B0+(B1-B0)*eps[i]/eps.back();
            }
            if(c.tail.on) {
                // tail: arc length proportional to the separation
                auto& st=c.tail;
                st.i0=c.x.size();
                for(size_t k=0;k<c.x.size();++k) if(c.x[k]==st.x0) st.i0=k;
                if(st.i0+2>c.x.size()) refuse("bounding: tail of a swallowtail lost");
                const double B0=c.arc[st.i0],B1=c.arc.back();
                for(size_t k=st.i0+1;k+1<c.x.size();++k) {
                    double r=st.separation(c.x[k]);
                    if(!(r>0 && r<st.r0)) refuse("bounding: tail of a swallowtail not unique");
                    c.arc[k]=B1-(B1-B0)*r/st.r0;
                }
                for(size_t k=st.i0+1;k<c.x.size();++k) if(!(c.arc[k]>c.arc[k-1])) refuse("bounding: tail of a swallowtail not unique");
            }
        }
        if(trace()) std::cerr<<"bounding: "<<points.size()<<" triple points\n";
    }

    // A curve of given neighbors ends in its vertex v, which need not lie on both patches to the last bits. Two curves that are one across a
    // given side share the end of the first of them: the patches there agree to their accuracy, but where the third patch meets them at
    // a small angle the ends lie apart by that misfit over the angle, along the sheets. And a corner that both patches share lies beside
    // their curve in the same way. The curve then goes to the foot points of v over its last piece and leaves the patches by the misfit alone.
    void end_in(Cut& c,int e,V3 v) const {
        Cut::End& end=c.end[e];
        if(c.is_closed || end.polynomial || end.touch>0 || end.apex || (e && c.tail.on)) return;
        const Patch &A=patch[size_t(c.a)],&B=patch[size_t(c.b)];
        X4& x=e?c.x.back():c.x.front();
        X4 to=x;
        if(norm((e?c.p.back():c.p.front())-v)>1e-13*S) {
            for(int part=0;part<2;++part) {
                const V2 u=project_patch(part?B:A,v,at2(x,part));
                to[size_t(2*part)]=u[0];
                to[size_t(2*part+1)]=u[1];
            }
            if(end.patch>=0) end.s=project(patch[size_t(end.patch)],end.side,v).first;
        }
        if(gap(A,B,x)>1e-12*S) if(X4 y=x;nearest(A,B,y)) x=y;
        for(size_t m=0;m<4;++m) end.moved[m]=to[m]-x[m];
    }

    // ------------------------------------------------------------ exact points on a curve
    struct Chart {
        const Work* w;
        int c;
        // Points solved earlier, shared by the two faces at the curve and by every thread that draws them. After
        // smooth() a point depends on s alone, so it does not matter who solves it first.
        struct Memory {std::mutex lock;std::map<double,X4> at;};
        std::shared_ptr<Memory> memory=std::make_shared<Memory>();
        // Smooth pieces (smooth()): per piece of the curve a Chebyshev series in s.
        struct Smooth {double s0=0,s1=0;std::vector<X4> a;X4 e0{},e1{};};
        std::shared_ptr<std::vector<Smooth>> smoothed;
        static X4 cheb(const std::vector<X4>& a,double t) {
            X4 b1{0,0,0,0},b2{0,0,0,0};
            for(size_t k=a.size();k-->1;) {
                X4 b0;
                for(int m=0;m<4;++m) b0[m]=2*t*b1[m]-b2[m]+a[k][m];
                b2=b1;b1=b0;
            }
            X4 r;
            for(int m=0;m<4;++m) r[m]=t*b1[m]-b2[m]+a[0][m];
            return r;
        }
        bool smooth_x(double s,X4& r) const {
            if(!smoothed) return false;
            for(auto& g:*smoothed) {
                if(!(s>=g.s0 && s<=g.s1)) continue;
                const double t=std::clamp((2*s-g.s0-g.s1)/(g.s1-g.s0),-1.,1.);
                r=cheb(g.a,t);
                for(int m=0;m<4;++m) r[m]+=.5*(1-t)*g.e0[m]+.5*(1+t)*g.e1[m];
                return true;
            }
            return false;
        }
        // For a patch with an edge of regression the patches touch towards the end of that edge (and towards corners
        // shared by a sheet, a strip and an end position), and the folding patch compresses a direction in the
        // parameters there: across the curve Newton determines a point only up to the noise of the patches divided by
        // that small singular value (measured 6e-10 in the parameters at a residual of 1e-14, also as a shift along
        // the curve). Every point of that cloud lies equally well on both patches, but the noise breaks the boundary
        // integrals of the measurement. Per piece between two consecutive nodes of the curve (outside the polynomial
        // at an exact end) the curve is therefore sampled at 17 Chebyshev-Lobatto points; if the tail of the series
        // (degree 9 to 16) is noise above 1e-12, the series up to degree 8 holds, with a linear correction so that the
        // nodes stay exact. Checked: every sample of the smooth curve lies on both patches (1e-12 S). If not, the noise sits in a part of the
        // piece (towards the end where the patches touch) and, between given neighbors, the chord of the
        // piece holds if that lies on both patches as closely, and otherwise its halves are tried; at the smallest halves Newton stays.
        void smooth() {
            const Cut& k=w->cut[c];
            const Patch& A=w->patch[k.a];
            const Patch& B=w->patch[k.b];
            if(!w->turn_edges || k.seam || k.x.size()<2 || (!w->given && (k.tail.on || k.a==k.b))) return;
            const size_t n=k.x.size();
            size_t lo=0,hi=k.tail.on?k.tail.i0:n-1;   // pieces [i, i+1] with lo <= i < hi outside the polynomials
            for(int e=0;e<2;++e) if(k.end[e].polynomial && k.end[e].dense(n)) {
                if(e) hi=n-1-size_t(k.end[e].touch); else lo=size_t(k.end[e].touch);
            }
            constexpr int N=16,D=8;
            std::vector<double> cs(N+1);
            for(int j=0;j<=N;++j) cs[size_t(j)]=dmath::cos(PI*j/N);
            auto out=std::make_shared<std::vector<Smooth>>();
            int handled=0,checked=0;
            // An end in a shared corner can lie a rounding outside its patch.
            double beyond=1e-9;
            if(w->given) for(const X4& y:{k.x.front(),k.x.back()}) for(int part=0;part<2;++part) {
                const Patch& L=part?B:A;
                for(int z=0;z<L.n();++z) beyond=std::max(beyond,1e-9-L.inner(z,at2(y,part)));
            }
            auto on_both=[&](const Smooth& g) {
                for(int j=0;j<=2*N;++j) {
                    const double t=-dmath::cos(PI*j/(2*N));
                    X4 r=cheb(g.a,t);
                    for(int m=0;m<4;++m) r[m]+=.5*(1-t)*g.e0[m]+.5*(1+t)*g.e1[m];
                    if(!(gap(A,B,r)<1e-12*w->S) || !A.contains({r[0],r[1]},beyond) || !B.contains({r[2],r[3]},beyond)) return false;
                }
                return true;
            };
            // The point of both patches nearest to where the nodes around it lead: unlike the one in a plane across the curve it does not move
            // along a direction that the equations leave open, but it does not keep to an even pace either.
            auto nearest_place=[&](double s) {
                const size_t j=size_t(std::clamp<std::ptrdiff_t>(std::upper_bound(k.arc.begin(),k.arc.end(),s)-k.arc.begin(),1,std::ptrdiff_t(n)-1))-1;
                X4 r,t;
                guess(k,A,B,j,(s-k.arc[j])/(k.arc[j+1]-k.arc[j]),r,t);
                const X4 guide=r;
                return w->nearest(A,B,r)?r:guide;
            };
            // The series of a piece between two known places from samples in between. False: the samples are not noisy.
            auto series=[&](double s0,double s1,const X4& x0,const X4& x1,const auto& sample,std::vector<X4>& y,Smooth& gl) {
                y.resize(N+1);
                for(int j=0;j<=N;++j) {
                    const double t=-cs[size_t(j)];
                    y[size_t(j)]=j==0?x0:j==N?x1:sample(.5*(s0+s1)+.5*(s1-s0)*t);
                }
                std::vector<X4> a(N+1);
                for(int q=0;q<=N;++q) {
                    X4 sum{0,0,0,0};
                    for(int j=0;j<=N;++j) {
                        const double wj=(j==0 || j==N)?.5:1;
                        // T_q(-cos(pi j/N)) = cos(pi q (N-j)/N)
                        const int mm=(q*(N-j))%(2*N);
                        const double T=cs[size_t(mm<=N?mm:2*N-mm)];
                        for(int m=0;m<4;++m) sum[m]+=wj*y[size_t(j)][m]*T;
                    }
                    const double f=(q==0 || q==N)?1./N:2./N;
                    for(int m=0;m<4;++m) a[size_t(q)][m]=f*sum[m];
                }
                double tail=0;
                for(int q=D+1;q<=N;++q) for(int m=0;m<4;++m) tail=std::max(tail,instr::abs(a[size_t(q)][m]));
                gl.s0=s0;gl.s1=s1;
                gl.a.assign(a.begin(),a.begin()+D+1);
                const X4 f0=cheb(gl.a,-1),f1=cheb(gl.a,1);
                for(int m=0;m<4;++m) {gl.e0[m]=y[0][m]-f0[m];gl.e1[m]=y[size_t(N)][m]-f1[m];}
                return tail>1e-12;
            };
            auto piece=[&](auto&& self,double s0,double s1,const X4& x0,const X4& x1,int depth)->void {
                std::vector<X4> y;
                Smooth gl;
                if(!series(s0,s1,x0,x1,[&](double s){return solved(s);},y,gl)) return;
                ++checked;
                if(on_both(gl)) {out->push_back(std::move(gl));++handled;return;}
                if(!w->given) return;
                series(s0,s1,x0,x1,nearest_place,y,gl);
                if(on_both(gl)) {out->push_back(std::move(gl));++handled;return;}
                Smooth chord{s0,s1,{X4{0,0,0,0}},x0,x1};
                if(on_both(chord)) {out->push_back(std::move(chord));++handled;return;}
                if(depth==10) return;
                const double sm=.5*(s0+s1);
                const X4 middle=y[N/2];
                self(self,s0,sm,x0,middle,depth+1);
                self(self,sm,s1,middle,x1,depth+1);
            };
            for(size_t i=lo;i<hi;++i) if(k.arc[i+1]>k.arc[i]) piece(piece,k.arc[i],k.arc[i+1],k.x[i],k.x[i+1],0);
            if(trace() && checked) std::cerr<<"smooth: curve "<<c<<" ("<<k.a<<" x "<<k.b<<") "<<handled<<" of "<<checked<<" noisy pieces smooth\n";
            if(!out->empty()) smoothed=out;
        }
        // Second derivatives of a clamped cubic spline through the nodes (arc length in the parameters): a guide that
        // can be differentiated twice.
        std::shared_ptr<std::vector<X4>> M;
        void guide() {
            const Cut& k=w->cut[c];
            const Patch& A=w->patch[k.a];
            const Patch& B=w->patch[k.b];
            const size_t n=k.x.size();
            if(n<2 || k.seam) return;
            const auto& s=k.arc;
            for(size_t j=0;j+1<n;++j) if(!(s[j+1]-s[j]>1e-12)) return;
            X4 d0=tangent(k,A,B,0),d1=tangent(k,A,B,n-1);
            auto aim=[&](X4& d,size_t a,size_t b) {
                double tt=0;
                for(int m=0;m<4;++m) tt+=d[m]*(k.x[b][m]-k.x[a][m]);
                if(tt<0) for(auto& q:d) q=-q;
            };
            aim(d0,0,1);
            aim(d1,n-2,n-1);
            // tridiagonal system (Thomas)
            std::vector<double> a(n),b(n),cc(n);
            std::vector<X4> r(n);
            for(size_t j=0;j<n;++j) {
                double hl=j>0?s[j]-s[j-1]:0,hr=j+1<n?s[j+1]-s[j]:0;
                a[j]=hl;cc[j]=hr;b[j]=2*(hl+hr);
                for(int m=0;m<4;++m) {
                    double right=j+1<n?(k.x[j+1][m]-k.x[j][m])/hr:d1[m];
                    double left=j>0?(k.x[j][m]-k.x[j-1][m])/hl:d0[m];
                    r[j][m]=6*(right-left);
                }
            }
            for(size_t j=1;j<n;++j) {
                double f=a[j]/b[j-1];
                b[j]-=f*cc[j-1];
                for(int m=0;m<4;++m) r[j][m]-=f*r[j-1][m];
            }
            auto out=std::make_shared<std::vector<X4>>(n);
            for(size_t j=n;j-->0;) for(int m=0;m<4;++m)
                (*out)[j][m]=(r[j][m]-(j+1<n?cc[j]*(*out)[j+1][m]:0))/b[j];
            M=out;
        }
        // Tangent (parameters per arc length) at node j. Where the patches almost touch or meet in a corner the exact
        // tangent is unreliable: then the derivative of the parabola through three consecutive nodes.
        X4 tangent(const Cut& k,const Patch& A,const Patch& B,size_t j) const {
            const size_t n=k.x.size();
            X4 fd{0,0,0,0};
            const auto& s=k.arc;
            if(n==2) {
                double h=s[1]-s[0];
                for(int m=0;m<4;++m) fd[m]=(k.x[1][m]-k.x[0][m])/h;
            } else {
                size_t i=std::clamp<size_t>(j,1,n-2);
                double h1=s[i]-s[i-1],h2=s[i+1]-s[i];
                double a,b,c;
                if(!(h1>1e-13) || !(h2>1e-13)) {
                    size_t p=j>0?j-1:j,q=j+1<n?j+1:j;
                    double h=std::max(s[q]-s[p],1e-300);
                    for(int m=0;m<4;++m) fd[m]=(k.x[q][m]-k.x[p][m])/h;
                    a=b=c=0;
                    i=0;
                }
                else if(j==i) {a=-h2/(h1*(h1+h2));b=(h2-h1)/(h1*h2);c=h1/(h2*(h1+h2));}
                else if(j<i) {a=-(2*h1+h2)/(h1*(h1+h2));b=(h1+h2)/(h1*h2);c=-h1/(h2*(h1+h2));}
                else {a=h2/(h1*(h1+h2));b=-(h1+h2)/(h1*h2);c=(h1+2*h2)/(h2*(h1+h2));}
                if(i>0) for(int m=0;m<4;++m) fd[m]=a*k.x[i-1][m]+b*k.x[i][m]+c*k.x[i+1][m];
            }
            X4 t;
            if(w->given && w->touching(A,B,k.x[j],fd,t)) return t;
            if(!w->touch(A,B,k.x[j],t)) return fd;
            {
                double n=instr::sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]+t[3]*t[3]);
                for(auto& q:t) q/=n;
            }
            double tf=0,tt=0,ff=0;
            for(int m=0;m<4;++m) {tf+=t[m]*fd[m];tt+=t[m]*t[m];ff+=fd[m]*fd[m];}
            if(tf<0) {for(auto& q:t) q=-q;tf=-tf;}
            if(!(tf>.95*instr::sqrt(tt*ff))) return fd;
            return t;
        }
        // Towards a degenerate end (two patches that touch along their shared side) the system is ill-conditioned:
        // Newton can shift along the curve there. If the guide on the dense pieces already lies on the curve, it holds
        // for the whole piece.
        bool guide_exact(const Cut& k,const Patch& A,const Patch& B,size_t j,double l,X4& r) const {
            if(!M) return false;
            const size_t n=k.x.size();
            bool is_closed=(k.end[1].touch>0 && j+1+size_t(k.end[1].touch)>=n) || (k.end[0].touch>0 && j<size_t(k.end[0].touch));
            if(!is_closed) return false;
            const auto& Q=*M;
            const double h=k.arc[j+1]-k.arc[j];
            auto guide=[&](double t) {
                double Aa=1-t,Bb=t;
                X4 x0;
                for(int m=0;m<4;++m) x0[m]=Aa*k.x[j][m]+Bb*k.x[j+1][m]+((Aa*Aa*Aa-Aa)*Q[j][m]+(Bb*Bb*Bb-Bb)*Q[j+1][m])*h*h/6;
                return x0;
            };
            for(double t:{.25,.5,.75}) {
                X4 x0=guide(t);
                if(!(gap(A,B,x0)<1e-11*w->S)) return false;
            }
            r=guide(l);
            return true;
        }
        // Between an exact end and its dense pieces (end.polynomial): Lagrange in the distance to the side; the arc
        // length is proportional to that distance there.
        bool polynomial_end(const Cut& k,double s,X4& r) const {
            if(k.a==k.b) return false;
            const size_t n=k.x.size();
            for(int e=0;e<2;++e) {
                const auto& E=k.end[e];
                const size_t m=E.dense(n);
                if(!E.polynomial || !m) continue;
                auto spot=[&](size_t i){return e?n-1-i:i;};   // i=0 at the end
                const double B0=k.arc[spot(0)],B1=k.arc[spot(m)];
                if(e?!(s>=B1):!(s<=B1)) continue;
                const int part=E.patch==k.a?0:1;
                if(E.tongue) {
                    const double g=(s-B0)/(B1-B0);
                    const size_t i=std::min(size_t(std::max(0.,g)*double(m)),m-1);
                    const V2 near=at2(k.x[spot(i)],part),next=at2(k.x[spot(i+1)],part);
                    r=w->on_tongue(*E.tongue,k.a,E.tongue->to+(1-E.tongue->to)*g,plus2(near,mul2(g*double(m)-double(i),min2(next,near))));
                    return true;
                }
                const Patch& L=w->patch[E.patch];
                std::vector<double> eps(m+1,0.);
                std::vector<X4> y(m+1);
                for(size_t i=0;i<=m;++i) {
                    y[i]=k.x[spot(i)];
                    if(i) eps[i]=L.inner(E.side,{y[i][2*part],y[i][2*part+1]});
                }
                r=lagrange(eps,y,eps[m]*(s-B0)/(B1-B0));
                if(E.hugs && s!=B0) r=w->on_other(part,r,w->patch[k.a],w->patch[k.b],mul2(1-(s-B0)/(B1-B0),E.apart));
                return true;
            }
            return false;
        }
        // Where x changes from one formula to another: at the inner end of a polynomial and at the start of a tail.
        std::vector<double> kinks() const {
            const Cut& k=w->cut[c];
            const size_t n=k.x.size();
            std::vector<double> r;
            if(k.a!=k.b) for(int e=0;e<2;++e) {
                const auto& E=k.end[e];
                if(const size_t m=E.dense(n);E.polynomial && m) r.push_back(k.arc[e?n-1-m:m]);
            }
            if(k.tail.on) r.push_back(k.arc[k.tail.i0]);
            if(k.end[0].moves()) r.push_back(k.arc[1]);
            if(k.end[1].moves()) r.push_back(k.arc[n-2]);
            if(valley<n) r.push_back(k.arc[valley]);
            if(smoothed) for(const Smooth& g:*smoothed) {r.push_back(g.s0);r.push_back(g.s1);}
            std::stable_sort(r.begin(),r.end());
            r.erase(std::unique(r.begin(),r.end()),r.end());
            return r;
        }
        // Where the curve is expected on piece j, at l in [0,1] of it, and its direction there.
        void guess(const Cut& k,const Patch& A,const Patch& B,size_t j,double l,X4& x0,X4& t) const {
            const double h=k.arc[j+1]-k.arc[j];
            X4 dir;
            for(int m=0;m<4;++m) dir[m]=k.x[j+1][m]-k.x[j][m];
            if(M) {
                const auto& Q=*M;
                double Aa=1-l,Bb=l;
                for(int m=0;m<4;++m) {
                    x0[m]=Aa*k.x[j][m]+Bb*k.x[j+1][m]+((Aa*Aa*Aa-Aa)*Q[j][m]+(Bb*Bb*Bb-Bb)*Q[j+1][m])*h*h/6;
                    t[m]=dir[m]/h-(3*Aa*Aa-1)/6*h*Q[j][m]+(3*Bb*Bb-1)/6*h*Q[j+1][m];
                }
                return;
            }
            X4 t0=tangent(k,A,B,j),t1=tangent(k,A,B,j+1);
            double tt=0;
            for(int m=0;m<4;++m) tt+=t0[m]*dir[m];
            if(tt<0) for(auto& q:t0) q=-q;
            tt=0;
            for(int m=0;m<4;++m) tt+=t1[m]*dir[m];
            if(tt<0) for(auto& q:t1) q=-q;
            double h00=2*l*l*l-3*l*l+1,h10=l*l*l-2*l*l+l,h01=-2*l*l*l+3*l*l,h11=l*l*l-l*l;
            double d00=6*l*l-6*l,d10=3*l*l-4*l+1,d01=-6*l*l+6*l,d11=3*l*l-2*l;
            for(int m=0;m<4;++m) {
                x0[m]=h00*k.x[j][m]+h*h10*t0[m]+h01*k.x[j+1][m]+h*h11*t1[m];
                t[m]=(d00*k.x[j][m]+h*d10*t0[m]+d01*k.x[j+1][m]+h*d11*t1[m])/h;
            }
        }
        // The pieces before a flat tail where Newton on a plane slides along the undetermined middle of the pair: from this one up to the
        // tail every point is the nearest one to the guide. All points of a piece the same way, for the two differ along the curve.
        size_t valley=size_t(-1);
        void find_valley() {
            const Cut& k=w->cut[c];
            if(!k.tail.on || !M) return;
            const Patch& L=w->patch[k.a];
            for(size_t j=k.tail.i0;j-->0;) {
                bool slides=false;
                double chord=0;
                for(int m=0;m<4;++m) chord+=(k.x[j+1][m]-k.x[j][m])*(k.x[j+1][m]-k.x[j][m]);
                for(int i=1;i<8 && !slides;++i) {
                    X4 x0,t;
                    guess(k,L,L,j,i/8.,x0,t);
                    double c0=0,shift=0;
                    for(int m=0;m<4;++m) c0+=t[m]*x0[m];
                    X4 r=x0;
                    slides=!w->newton(L,L,r,t,c0);
                    for(int m=0;m<4;++m) shift+=(r[m]-x0[m])*(r[m]-x0[m]);
                    slides=slides || shift>1e-4*chord+1e-20;   // the guide itself is off by a thousandth of the chord at most
                }
                if(!slides) return;
                valley=j;
            }
        }
        // The point at arc length s; on the last piece before an end that was moved to its vertex it goes along in proportion.
        X4 x(double s) const {
            X4 r=solved(s);
            const Cut& k=w->cut[c];
            const size_t n=k.arc.size();
            for(int e=0;e<2;++e) if(k.end[e].moves()) {
                const double at=k.arc[e?n-1:0],from=k.arc[e?n-2:1],part=(s-from)/(at-from);
                if(part>0) for(int m=0;m<4;++m) r[m]+=part*k.end[e].moved[size_t(m)];
            }
            return r;
        }
        X4 solved(double s) const {
            {X4 r;if(smooth_x(s,r)) return r;}
            {
                std::lock_guard<std::mutex> hold(memory->lock);
                auto it=memory->at.find(s);
                if(it!=memory->at.end()) return it->second;
            }
            const Cut& k=w->cut[c];
            const Patch& A=w->patch[k.a];
            const Patch& B=w->patch[k.b];
            size_t j=std::upper_bound(k.arc.begin(),k.arc.end(),s)-k.arc.begin();
            j=std::clamp<size_t>(j,1,k.arc.size()-1)-1;
            double l=(s-k.arc[j])/std::max(k.arc[j+1]-k.arc[j],1e-300);
            X4 r;
            if(l<=0 && s==k.arc[j]) r=k.x[j];
            else if(l>=1 && s==k.arc[j+1]) r=k.x[j+1];
            else if(k.seam) for(int m=0;m<4;++m) r[m]=k.x[j][m]+l*(k.x[j+1][m]-k.x[j][m]);
            else if(polynomial_end(k,s,r)) {}
            else if(k.tail.on && j>=k.tail.i0) {
                const auto& st=k.tail;
                const double B0=k.arc[st.i0],B1=k.arc.back();
                r=st.point(st.r0*(B1-s)/(B1-B0));
            }
            else if(guide_exact(k,A,B,j,l,r)) {}
            else {
                // Hermite in space, then Newton on the perpendicular plane.
                X4 x0,t,dir;
                guess(k,A,B,j,l,x0,t);
                for(int m=0;m<4;++m) dir[m]=k.x[j+1][m]-k.x[j][m];
                double c0=0;
                for(int m=0;m<4;++m) c0+=t[m]*x0[m];
                r=x0;
                bool succeeded=j>=valley && w->nearest(A,B,r);
                if(!succeeded) {r=x0;succeeded=w->newton(A,B,r,t,c0);}
                if(!succeeded) {r=x0;succeeded=w->newton_lm(A,B,r,t,c0);}
                // With a degenerate system (a fold on the boundary) Newton can run to another branch; if the guide
                // itself lies on the curve, it holds.
                auto guide_good=[&]{
                    return gap(A,B,x0)<1e-9*w->S && A.contains({x0[0],x0[1]},1e-9) && B.contains({x0[2],x0[3]},1e-9);
                };
                if(succeeded && !(A.contains({r[0],r[1]},1e-7) && B.contains({r[2],r[3]},1e-7)) && guide_good()) r=x0;
                if(!succeeded && guide_good()) {r=x0;succeeded=true;}
                if(!succeeded) {
                    if(trace()) std::cerr<<"no point curve "<<c<<" ("<<k.a<<" "<<A.k->name<<" x "<<k.b<<" "<<B.k->name<<") s="<<s<<" j="<<j<<"/"<<k.x.size()
                                         <<" x0="<<x0[0]<<","<<x0[1]<<","<<x0[2]<<","<<x0[3]<<" nodes "<<k.x[j][0]<<","<<k.x[j][1]<<","<<k.x[j][2]<<","<<k.x[j][3]
                                         <<" / "<<k.x[j+1][0]<<","<<k.x[j+1][1]<<","<<k.x[j+1][2]<<","<<k.x[j+1][3]<<"\n";
                    refuse("bounding: point on an intersection curve cannot be solved");
                }
                double jump=0,chord=0;
                for(int m=0;m<4;++m) chord+=dir[m]*dir[m];
                // At a pole or an almost tangent pair the place in the parameters is ill-conditioned: then judge the
                // jump in space.
                auto leaves=[&](const X4& y) {
                    jump=0;
                    for(int m=0;m<4;++m) jump+=(y[m]-x0[m])*(y[m]-x0[m]);
                    return jump>.0625*chord+1e-20 &&
                        !(norm(A.f({y[0],y[1]})-A.f({x0[0],x0[1]}))<.25*norm(k.p[j+1]-k.p[j]));
                };
                bool jumps=leaves(r);
                if(jumps && w->given) {
                    X4 y=x0;
                    if(w->nearest(A,B,y) && !leaves(y)) {r=y;jumps=false;}
                }
                // If the guide itself lies on both patches (at a pole where both patches degenerate), the guide holds.
                if(jumps && guide_good()) r=x0;
                else if(jumps) {
                    if(trace()) std::cerr<<"jump curve "<<c<<" ("<<k.a<<" "<<A.k->name<<" x "<<k.b<<" "<<B.k->name<<") s="<<s<<" j="<<j<<"/"<<k.x.size()
                                         <<" jump "<<instr::sqrt(jump)<<" chord "<<instr::sqrt(chord)<<" x0="<<x0[0]<<","<<x0[1]<<","<<x0[2]<<","<<x0[3]<<" r="<<r[0]<<","<<r[1]<<","<<r[2]<<","<<r[3]<<"\n";
                    refuse("bounding: point on an intersection curve jumps to another branch");
                }
                // Between given neighbors every curve ends where it meets a side, so a point beyond one belongs to another branch. An end
                // that was moved to its vertex may itself lie beyond by as much.
                double beyond=1e-7;
                for(const auto& e:k.end) for(double q:e.moved) beyond=std::max(beyond,2*instr::abs(q));
                if(w->given && !(A.contains({r[0],r[1]},beyond) && B.contains({r[2],r[3]},beyond))) {
                    if(trace()) std::cerr<<"outside: curve "<<c<<" ("<<k.a<<" x "<<k.b<<") s="<<s<<" of "<<k.arc.back()<<" r="<<r[0]<<","<<r[1]<<","<<r[2]<<","<<r[3]<<"\n";
                    refuse("bounding: intersection curve outside its patch");
                }
            }
            std::lock_guard<std::mutex> hold(memory->lock);
            memory->at.emplace(s,r);
            return r;
        }
    };

    // ------------------------------------------------------------ regions
    struct LocalEdge {
        int from,to;              // nodes in the graph of the patch
        std::vector<V2> uv;        // polygon in the parameters
        int kind;                 // 0 side, 1 curve
        int side=-1;double s0=0,s1=0;
        int c=-1,part=0;double b0=0,b1=0;   // curve with arc lengths
        double angle=0;             // departure direction
        int va=-1,vb=-1;            // the nodes at its ends, as numbers in `knots`
        std::array<int,5> name{};   // the same for both patches along it; starts with -1 for a collapsed side
    };

    struct Cycle {std::vector<int> h;double area;std::vector<V2> many;};
    // The subdivision of one patch: its edges, the cycles they form and the regions that stay.
    struct Subdivision {
        struct Region {
            int cycle;
            std::vector<int> holes;
            bool invert;
            V2 lo{1e300,1e300},hi{-1e300,-1e300};   // rectangle of the surface in the parameters
            bool fold=false;                        // it contains a piece of the fold
            std::exception_ptr past_fold;           // what no_fold_inside has against it
        };
        std::vector<LocalEdge> edges;
        std::vector<Cycle> cycles;
        std::vector<Region> kept;
        int total=0;
        std::exception_ptr error;   // comes after the regions found before it
    };
    // Nodes on the sides: (patch, side) -> (parameter, node).
    using Nodes=std::map<std::pair<int,int>,std::vector<std::pair<double,int>>>;

    // The corners of the patches, each at the place of the first corner that is the same vertex: given neighbors share the ends of their side.
    std::vector<std::vector<V3>> given_corners() const {
        std::vector<int> base{0};
        for(auto& L:patch) base.push_back(base.back()+L.n());
        std::vector<int> first(size_t(base.back()));
        std::iota(first.begin(),first.end(),0);
        auto lead=[&](int i){while(first[size_t(i)]!=i) i=first[size_t(i)]=first[size_t(first[size_t(i)])];return i;};
        for(auto& [from,to]:neighbor) for(int e=0;e<2;++e) {
            const auto [l,z]=from;
            const auto [b,y]=to;
            const int i=lead(base[size_t(l)]+(z+e)%patch[size_t(l)].n()),j=lead(base[size_t(b)]+(y+1-e)%patch[size_t(b)].n());
            first[size_t(std::max(i,j))]=std::min(i,j);
        }
        std::vector<V3> place;
        for(auto& L:patch) place.insert(place.end(),L.angle3.begin(),L.angle3.end());
        std::vector<std::vector<V3>> r;
        for(size_t l=0;l<patch.size();++l) {
            r.emplace_back();
            for(int z=0;z<patch[l].n();++z) {
                const V3 q=place[size_t(lead(base[l]+z))];
                if(trace() && norm(q-patch[l].angle3[size_t(z)])>5e-10*S) std::cerr<<"corner "<<z<<" of patch "<<l<<" "<<patch[l].k->name<<" lies "<<norm(q-patch[l].angle3[size_t(z)])/S<<" S from its vertex\n";
                if(!(norm(q-patch[l].angle3[size_t(z)])<given_gap*S)) refuse("bounding: given neighbors do not meet in their corner");
                r.back().push_back(q);
            }
        }
        return r;
    }
    // Times S: farther than this from a shared edge or vertex a face does not fit there (Candidate::across promises less).
    static constexpr double shared_edge=3e-9;
    // A corner of a patch can stick out between the test points of drops_out. Then a curve on it runs along the result, and that curve was
    // followed from a neighbor that does take part: a patch with such a stretch takes part after all.
    void take_back() {
        std::vector<int> back;
        for(const Cut& c:cut) for(size_t i=0,k=1;k<c.x.size();++k) {
            if(c.node[k]<0) continue;
            for(int part=0;part<2;++part) {
                const int l=part?c.b:c.a;
                if(!patch[size_t(l)].away) continue;
                const V2 u=k-i>1?at2(c.x[(i+k)/2],part):mul2(.5,plus2(at2(c.x[i],part),at2(c.x[k],part)));
                if(command.choose(patch[size_t(l)].f(u),patch[size_t(l)].k->part)!=-1) back.push_back(l);
            }
            i=k;
        }
        for(int l:back) patch[size_t(l)].away=false;
        if(trace() && !back.empty()) std::cerr<<"bounding: "<<back.size()<<" stretches of curve on the result in patches that had dropped out\n";
    }
    void regions(Shell& shell) {
        names.apart=shared_edge*S;
        if(given) take_back();
        Nodes off_side;
        for(auto& c:cut) for(int e=0;e<2;++e) {
            if(c.is_closed || c.end[e].patch<0) continue;
            int vid=c.node[e?c.x.size()-1:0];
            off_side[{c.end[e].patch,c.end[e].side}].push_back({c.end[e].s,vid});
            // A curve that passes a crossing of two patch bounds also leaves the other patch: the end then also lies
            // on a side of that one (which patch the following leaves first otherwise depends on where it began).
            if(c.a==c.b || (c.end[e].patch!=c.a && c.end[e].patch!=c.b)) continue;
            const int o=c.end[e].patch==c.a?c.b:c.a,d=o==c.a?0:1;
            const X4& x=c.x[e?c.x.size()-1:0];
            const V2 uv{x[2*d],x[2*d+1]};
            for(int z=0;z<patch[o].n();++z) {
                if(patch[o].pole[z] || !(instr::abs(patch[o].inner(z,uv))<1e-7) || !patch[o].contains(uv,1e-7)) continue;
                auto pr=project(patch[o],z,knots[vid]);
                if(pr.second<1e-8*S) off_side[{o,z}].push_back({pr.first,vid});
            }
        }
        // union with the shared side of the neighboring patch
        auto copy=off_side;
        for(auto& [sl,list]:copy) {
            auto it=neighbor.find(sl);
            if(it==neighbor.end()) continue;
            auto [b,zb]=it->second;
            if(given) {
                auto& there=off_side[{b,zb}];
                for(auto [s,vid]:list) {
                    // Its own curve may already end there, a little apart.
                    bool present=false;
                    const V3 x=patch[sl.first].f(patch[sl.first].side(sl.second,s));
                    for(auto [r,w]:there) if(w==vid && norm(patch[b].f(patch[b].side(zb,r))-x)<given_gap*S) present=true;
                    if(!present) there.push_back({1-s,vid});
                }
                continue;
            }
            for(auto [s,vid]:list) {
                auto pr=project(patch[b],zb,knots[vid]);
                if(pr.second>1e-8*S) pr=project_everywhere(patch[b],zb,knots[vid]);
                if(pr.second>1e-8*S) refuse("bounding: node not on the shared side");
                off_side[{b,zb}].push_back({pr.first,vid});
            }
        }
        std::vector<std::vector<int>> angle_id(patch.size());
        const auto corner=given?given_corners():std::vector<std::vector<V3>>{};
        for(size_t l=0;l<patch.size();++l) if(!patch[l].away) for(V3 q:given?corner[l]:patch[l].angle3) angle_id[l].push_back(node(q));
        std::vector<Subdivision> part(patch.size());
        each(patch.size(),[&](size_t l) {
            if(patch[l].away) return;
            auto& p=part[l];
            try {subdivide(int(l),angle_id[l],off_side,p);}
            catch(...) {p.error=std::current_exception();}
            for(auto& r:p.kept) {
                try {no_fold_inside(patch[l],p,r);}
                catch(...) {r.past_fold=std::current_exception();}
            }
        });
        int kept=0,total=0;
        const auto faces_of=[&](int l) {
            const auto& s=part[size_t(l)];
            for(auto& r:s.kept) {
                make_face(shell,l,s.edges,s.cycles,r);
                provenance.push_back(l);
            }
        };
        const auto first=narrow(part);
        try {
            for(int l:first) faces_of(l);
            for(int l=0;l<int(patch.size());++l) {
                auto& s=part[size_t(l)];
                if(std::find(first.begin(),first.end(),l)==first.end()) faces_of(l);
                if(s.error) std::rethrow_exception(s.error);
                kept+=int(s.kept.size());
                total+=s.total;
            }
        } catch(...) {
            shell.fit(names);                       // an edge that does not fit came first
            throw;
        }
        shell.fit(names);
        if(!first.empty()) in_order(shell);
        if(trace()) std::cerr<<"bounding: "<<kept<<" of "<<total<<" regions kept\n";
    }
    // A shared edge or vertex lies where the first face with it puts it, and the other faces up to shared_edge beside it. A patch that is
    // not much wider than that would no longer be told from its own border: such patches come first, the narrowest in front.
    std::vector<int> narrow(const std::vector<Subdivision>& part) const {
        std::vector<std::pair<double,int>> r;
        if(given) for(int l=0;l<int(patch.size());++l) if(!part[size_t(l)].kept.empty()) {
            const double w=width(patch[size_t(l)]);
            if(w<1e3*shared_edge*S) r.push_back({w,l});
        }
        std::stable_sort(r.begin(),r.end());
        std::vector<int> l;
        for(auto& [w,i]:r) l.push_back(i);
        return l;
    }
    // How far a patch reaches across its longest direction, where it does so most.
    static double width(const Patch& L) {
        double wide=0;
        for(double a:{0.,.25,.5,.75,1.}) for(double b:{0.,.25,.5,.75,1.}) {
            V3 x,u,v;
            L.afg({a,b},x,u,v);
            const double longest=std::max(norm(u),norm(v));
            if(longest>0) wide=std::max(wide,norm(cross(u,v))/longest);
        }
        return wide;
    }
    // The faces in the order of their patches.
    void in_order(Shell& shell) {
        const size_t n=provenance.size(),before=shell.faces.size()-n;
        std::vector<size_t> order(n);
        std::iota(order.begin(),order.end(),size_t(0));
        std::stable_sort(order.begin(),order.end(),[&](size_t i,size_t k){return provenance[i]<provenance[k];});
        std::vector<Face> face;
        std::vector<int> from;
        for(size_t i:order) {face.push_back(std::move(shell.faces[before+i]));from.push_back(provenance[i]);}
        std::move(face.begin(),face.end(),shell.faces.begin()+std::ptrdiff_t(before));
        provenance=std::move(from);
    }
    // The direction in which an edge leaves its node, in the parameters of its patch: along a curve its tangent, which is exact where the
    // two patches cross, and otherwise `chord`, to a next point of the curve. A curve that goes over the fold of the other patch turns back
    // in a cusp here, perhaps before that next point; in the parameters of both patches together it runs on smoothly, which gives the sense.
    double leaving(const LocalEdge& e,bool back,double chord) const {
        if(e.kind!=1) return chord;
        const Cut& k=cut[size_t(e.c)];
        const auto at=std::find(k.arc.begin(),k.arc.end(),back?e.b1:e.b0);
        if(at==k.arc.end()) return chord;
        const size_t i=size_t(at-k.arc.begin());
        if(back?i==0:i+1==k.x.size()) return chord;
        const X4 &x=k.x[i],&next=k.x[back?i-1:i+1];
        const Patch &A=patch[size_t(k.a)],&B=patch[size_t(k.b)];
        const V3 a=outward(A,at2(x,0)),b=outward(B,at2(x,1));
        X4 t;
        if(given && (pinched(A,at2(x,0)) || pinched(B,at2(x,1)))) return chord;       // no tangent plane there
        const bool last=back?i+1==k.x.size():i==0;
        if(given && last && k.end[back?1:0].polynomial && touch_in_corner(a,b)) return chord;
        if(!(norm(cross(a,b))>1e-5*norm(a)*norm(b)) || !touch(A,B,x,t)) return chord;
        double ahead=0;
        for(size_t m=0;m<4;++m) ahead+=t[m]*(next[m]-x[m]);
        const V2 d=mul2(ahead<0?-1:1,at2(t,e.part));
        return dmath::atan2(d[1],d[0]);
    }
    // Half edges around a node (angle of the chord, number) counter-clockwise by their tangents. A chord to the next point says nothing in
    // a narrow tongue of a swallowtail, whose two curves meet again there; it only decides between curves with one tangent.
    void by_tangent(const std::vector<LocalEdge>& edges,std::vector<std::pair<double,int>>& r) const {
        if(r.size()<3) return;
        struct Way {double angle,chord;int h;};
        std::vector<Way> w;
        for(auto [chord,h]:r) w.push_back({leaving(edges[size_t(h/2)],h%2!=0,chord),chord,h});
        std::stable_sort(w.begin(),w.end(),[](const Way& a,const Way& b) {return a.angle<b.angle;});
        auto same=[&](size_t i) {return instr::abs(std::remainder(w[(i+1)%w.size()].angle-w[i%w.size()].angle,2*PI))<1e-5;};
        size_t first=0;                                  // a cyclic order may begin anywhere, but not between equal tangents
        while(first+1<w.size() && same(first+w.size()-1)) ++first;
        std::rotate(w.begin(),w.begin()+std::ptrdiff_t(first),w.end());
        for(size_t i=0;i<w.size();) {
            size_t j=i+1;
            while(j<w.size() && same(j-1)) ++j;
            const double at=w[i].angle;
            std::stable_sort(w.begin()+std::ptrdiff_t(i),w.begin()+std::ptrdiff_t(j),[&](const Way& a,const Way& b) {
                return std::remainder(a.chord-at,2*PI)<std::remainder(b.chord-at,2*PI);
            });
            i=j;
        }
        for(size_t i=0;i<w.size();++i) r[i]={w[i].angle,w[i].h};
    }
    void subdivide(int l,const std::vector<int>& angle_id,const Nodes& off_side,Subdivision& out) const {
        const Patch& L=patch[l];
        const int n=L.n();
        struct Node {V2 uv;int vid;};
        std::vector<Node> kn;
        auto node_id=[&](V2 uv,int vid) {
            // Where a side starts with speed zero, the same point has parameters further apart: then the place decides. Between named neighbors
            // that meet at a small angle their misfit shifts the end of a curve; there the name decides, and the parameters only
            // tell apart the places of a patch that cuts itself in that vertex (see twice).
            for(int i=0;i<int(kn.size());++i) if(kn[i].vid==vid) {
                const double d=length2(min2(kn[i].uv,uv));
                if(d<1e-7 || (given && d<apart && norm(L.f(kn[i].uv)-L.f(uv))<given_gap*S) || (d<1e-3 && norm(L.f(mul2(.5,plus2(kn[i].uv,uv)))-L.f(uv))<1e-9*S && norm(L.f(kn[i].uv)-L.f(uv))<1e-9*S)) return i;
            }
            kn.push_back({uv,vid});
            return int(kn.size())-1;
        };
        auto& edges=out.edges;
        for(int z=0;z<n;++z) {
            std::vector<std::pair<double,int>> r={{0.,angle_id[z]},{1.,angle_id[(z+1)%n]}};
            auto it=off_side.find({l,z});
            if(it!=off_side.end()) for(auto q:it->second) if(q.first>1e-12 && q.first<1-1e-12) r.push_back(q);
            std::stable_sort(r.begin(),r.end());
            std::vector<std::pair<double,int>> u;
            // Two nodes at the same place in space with a short piece of side between them are one node (otherwise
            // an edge without length); a corner of the domain takes precedence.
            auto short_len=[&](double s0,double s1) {
                if(s1-s0<=1e-9) return true;
                if(s1-s0>1e-3) return false;
                return norm(L.f(L.side(z,.5*(s0+s1)))-L.f(L.side(z,s0)))<1e-9*S;
            };
            for(auto q:r) {
                if(u.empty() || q.second!=u.back().second || !short_len(u.back().first,q.first)) u.push_back(q);
                else if(q.first==1.) u.back().first=1.;
            }
            for(size_t i=0;i+1<u.size();++i) {
                LocalEdge e;
                e.kind=0;e.side=z;e.s0=u[i].first;e.s1=u[i+1].first;
                V2 a=L.side(z,e.s0),b=L.side(z,e.s1);
                e.from=node_id(a,u[i].second);
                e.to=node_id(b,u[i+1].second);
                e.uv={a,b};
                e.va=u[i].second;e.vb=u[i+1].second;
                {
                    auto it=neighbor.find({l,z});
                    const std::pair<int,int> lz{l,z},owner=it==neighbor.end()?lz:std::min(lz,it->second);
                    e.name={L.pole[size_t(z)]?-1:0,owner.first,owner.second,std::min(e.va,e.vb),std::max(e.va,e.vb)};
                }
                V2 d=min2(b,a);
                e.angle=dmath::atan2(d[1],d[0]);
                edges.push_back(e);
            }
        }
        for(int c:curves_on(l)) for(int d=0;d<2;++d) {
            auto& k=cut[c];
            if((d?k.b:k.a)!=l || (d && k.seam)) continue;
            size_t i0=0;
            for(size_t i=1;i<k.x.size();++i) {
                if(k.node[i]<0) continue;
                LocalEdge e;
                e.kind=1;e.c=c;e.part=d;e.b0=k.arc[i0];e.b1=k.arc[i];
                for(size_t j=i0;j<=i;++j) e.uv.push_back({k.x[j][2*d],k.x[j][2*d+1]});
                // An end of the whole curve lies in its vertex, where every other curve of that vertex ends too.
                if(i0==0) e.uv.front()=plus2(e.uv.front(),at2(k.end[0].moved,d));
                if(i+1==k.x.size()) e.uv.back()=plus2(e.uv.back(),at2(k.end[1].moved,d));
                e.from=node_id(e.uv.front(),k.node[i0]);
                e.to=node_id(e.uv.back(),k.node[i]);
                e.va=k.node[i0];e.vb=k.node[i];
                e.name={1,c,int(i0),int(i),0};
                edges.push_back(e);
                i0=i;
            }
        }
        // Departure directions along the polygon in the parameters. In a corner where two patches touch the exact
        // tangent is undetermined.
        auto direction=[](std::vector<V2> p) {
            double until=0;
            for(size_t j=1;j<p.size();++j) until+=length2(min2(p[j],p[j-1]));
            double d=std::min(1e-3,.3*until);
            V2 r=min2(p.back(),p[0]);
            for(size_t j=1;j<p.size();++j) if(length2(min2(p[j],p[0]))>=d) {r=min2(p[j],p[0]);break;}
            return dmath::atan2(r[1],r[0]);
        };
        for(auto& e:edges) if(e.kind==1) e.angle=direction(e.uv);
        int m=int(edges.size());
        std::vector<std::vector<std::pair<double,int>>> round(kn.size());
        auto back_angle=[&](const LocalEdge& e) {
            if(e.kind==0) return e.angle+PI;
            auto p=e.uv;
            std::reverse(p.begin(),p.end());
            return direction(p);
        };
        for(int i=0;i<m;++i) {
            round[edges[i].from].push_back({edges[i].angle,2*i});
            round[edges[i].to].push_back({back_angle(edges[i]),2*i+1});
        }
        for(auto& r:round) {
            for(auto& q:r) q.first=std::remainder(q.first,2*PI);
            if(given) by_tangent(edges,r);
            else std::stable_sort(r.begin(),r.end());
        }
        auto target=[&](int h){return h%2?edges[h/2].from:edges[h/2].to;};
        auto next=[&](int h) {
            int w=target(h),tw=h^1;
            auto& r=round[w];
            for(size_t i=0;i<r.size();++i) if(r[i].second==tw) return r[(i+r.size()-1)%r.size()].second;
            refuse("bounding: half edge not around its node");
        };
        auto line=[&](int h) {
            auto p=edges[h/2].uv;
            if(h%2) std::reverse(p.begin(),p.end());
            return p;
        };
        std::vector<bool> seen(2*m,false);
        auto& cycles=out.cycles;
        for(int h=0;h<2*m;++h) {
            if(seen[h]) continue;
            Cycle c;
            int g=h;
            for(int n_=0;n_<4*m+4 && !seen[g];++n_) {
                seen[g]=true;
                c.h.push_back(g);
                auto p=line(g);
                c.many.insert(c.many.end(),p.begin(),p.end()-1);
                g=next(g);
            }
            if(g!=h) refuse("bounding: open cycle in the subdivision");
            c.area=0;
            for(size_t i=0;i<c.many.size();++i) c.area+=kr2(c.many[i],c.many[(i+1)%c.many.size()]);
            c.area/=2;
            cycles.push_back(std::move(c));
        }
        auto inside=[](const std::vector<V2>& v,V2 p) {
            bool in=false;
            for(size_t i=0,j=v.size()-1;i<v.size();j=i++) {
                if(((v[i][1]>p[1])!=(v[j][1]>p[1])) &&
                   p[0]<(v[j][0]-v[i][0])*(p[1]-v[i][1])/(v[j][1]-v[i][1])+v[i][0]) in=!in;
            }
            return in;
        };
        double dom_area=0;
        for(int i=0;i<n;++i) dom_area+=kr2(L.dom[i],L.dom[(i+1)%n]);
        dom_area/=2;
        // A cycle that uses all its edges both ways encloses nothing, whatever the sign of its area. It is a curve that ends in the middle of
        // the patch, because it went on into a neighbor that was left out as lying inside.
        auto dangling=[&](const Cycle& c) {
            std::vector<int> h=c.h;
            std::stable_sort(h.begin(),h.end());
            return std::all_of(h.begin(),h.end(),[&](int g) {return std::binary_search(h.begin(),h.end(),g^1);});
        };
        std::vector<int> pos,neg;
        int outer=-1;
        for(int i=0;i<int(cycles.size());++i) {
            if(given && dangling(cycles[i])) continue;
            if(cycles[i].area>0) pos.push_back(i);
            else if(instr::abs(cycles[i].area+dom_area)<1e-9*dom_area && outer<0) outer=i;
            else neg.push_back(i);
        }
        if(outer<0) {
            if(trace()) {
                std::cerr<<"patch "<<l<<" "<<L.k->name<<" domain "<<dom_area<<" cycles:";
                for(auto& c:cycles) std::cerr<<" "<<c.area<<"("<<c.h.size()<<")";
                std::cerr<<"\n";
                for(auto& e:edges) std::cerr<<"  edge "<<e.kind<<" "<<e.from<<"->"<<e.to<<" uv "<<e.uv.front()[0]<<","<<e.uv.front()[1]<<" -> "<<e.uv.back()[0]<<","<<e.uv.back()[1]<<"\n";
            }
            refuse("bounding: outer boundary of the domain not found");
        }
        std::vector<std::vector<int>> holes(cycles.size());
        for(int g:neg) {
            int best=-1;
            // The region around a hole does not reach it. One that does lies on the other side of the edges of the hole, and whether a point
            // of its own boundary counts as inside says nothing.
            const auto from=[&](int h) {return h%2?edges[size_t(h/2)].to:edges[size_t(h/2)].from;};
            const int node=from(cycles[g].h[0]);
            const auto reaches=[&](int p) {return std::any_of(cycles[p].h.begin(),cycles[p].h.end(),[&](int h) {return from(h)==node;});};
            for(int p:pos) if(!reaches(p) && inside(cycles[p].many,cycles[g].many[0]) &&
                              (best<0 || cycles[p].area<cycles[best].area)) best=p;
            if(best<0) refuse("bounding: hole without a surrounding region");
            holes[best].push_back(g);
        }
        for(int p:pos) {
            ++out.total;
            if(beside_left_out(l,edges,cycles[p].h)) continue;
            // interior point as far as possible from the boundary
            auto& c=cycles[p];
            V2 lo=c.many[0],hi=lo;
            for(auto q:c.many) for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],q[k]);hi[k]=std::max(hi[k],q[k]);}
            std::vector<const std::vector<V2>*> all{&c.many};
            for(int g:holes[p]) all.push_back(&cycles[g].many);
            auto distance=[&](V2 q) {
                double d=1e300,far=1e300;
                for(auto v:all) for(size_t i=0;i<v->size();++i) {
                    V2 a=(*v)[i],b=(*v)[i+1<v->size()?i+1:0],e=min2(b,a);
                    double t=std::clamp(in2(min2(q,a),e)/std::max(in2(e,e),1e-300),0.,1.);
                    const V2 w=min2(q,plus2(a,mul2(t,e)));
                    // The length only where it can be smaller: the squares are exact to a few roundings.
                    if(in2(w,w)>far) continue;
                    d=std::min(d,length2(w));
                    far=d*d*(1+1e-12);
                }
                return d;
            };
            std::vector<std::pair<double,V2>> candidates;
            constexpr int N=24;
            for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
                V2 q{lo[0]+(hi[0]-lo[0])*(i+.5)/N,lo[1]+(hi[1]-lo[1])*(j+.5)/N};
                if(!inside(c.many,q)) continue;
                bool hole=false;
                for(int g:holes[p]) if(inside(cycles[g].many,q)) hole=true;
                if(hole) continue;
                candidates.push_back({distance(q),q});
            }
            if(candidates.empty()) {
                // Thin region: a point inside the polygon through the convex corner with the smallest u and the
                // closest vertex in its triangle.
                const auto& v=c.many;
                const size_t n=v.size();
                size_t i0=0;
                for(size_t i=1;i<n;++i) if(v[i][0]<v[i0][0] || (v[i][0]==v[i0][0] && v[i][1]<v[i0][1])) i0=i;
                V2 P=v[i0],A=v[(i0+n-1)%n],B=v[(i0+1)%n];
                auto in_three=[&](V2 q) {
                    double d1=kr2(min2(P,A),min2(q,A)),d2=kr2(min2(B,P),min2(q,P)),d3=kr2(min2(A,B),min2(q,B));
                    return (d1>0 && d2>0 && d3>0) || (d1<0 && d2<0 && d3<0);
                };
                int best_val=-1;
                double bd=1e300;
                for(size_t i=0;i<n;++i) {
                    if(i==i0 || i==(i0+1)%n || i==(i0+n-1)%n || !in_three(v[i])) continue;
                    double dd=length2(min2(v[i],P));
                    if(dd<bd){bd=dd;best_val=int(i);}
                }
                auto offer=[&](V2 q) {
                    bool hole=false;
                    for(int g:holes[p]) if(inside(cycles[g].many,q)) hole=true;
                    if(!hole && inside(v,q)) candidates.push_back({distance(q),q});
                };
                offer(best_val<0?mul2(1./3,plus2(P,plus2(A,B))):mul2(.5,plus2(P,v[best_val])));
                // A narrow strip: halfway between its two banks, on lines across it.
                if(given) for(int m=0;m<N;++m) {
                    const double at=lo[1]+(hi[1]-lo[1])*(m+.5)/N;
                    std::vector<double> banks;
                    for(size_t i=0;i<n;++i) {
                        const V2 a=v[i],b=v[(i+1)%n];
                        if((a[1]>at)!=(b[1]>at)) banks.push_back(a[0]+(b[0]-a[0])*(at-a[1])/(b[1]-a[1]));
                    }
                    std::stable_sort(banks.begin(),banks.end());
                    for(size_t i=0;i+1<banks.size();i+=2) offer({.5*(banks[i]+banks[i+1]),at});
                }
            }
            std::stable_sort(candidates.begin(),candidates.end(),[](auto& a,auto& b){return a.first>b.first;});
            int pick=0;
            for(size_t i=0;i<candidates.size() && i<8 && !pick;++i) pick=command.choose(L.f(candidates[i].second),L.k->part);
            if(!pick) pick=over_side(l,edges,c.h);
            if(!pick) {
                if(trace()) {
                    std::cerr<<"region patch "<<l<<" "<<L.k->name<<" candidates "<<candidates.size()<<" area "<<c.area<<" lo "<<lo[0]<<","<<lo[1]<<" hi "<<hi[0]<<","<<hi[1];
                    if(!candidates.empty()) {V3 q=L.f(candidates[0].second);std::cerr<<" x "<<q[0]<<","<<q[1]<<","<<q[2]<<" dist "<<candidates[0].first;}
                    std::cerr<<"\n";
                }
                refuse("bounding: region cannot be placed inside or outside");
            }
            if(pick<0) continue;
            if(given && behind(l,edges,c.h)) {
                if(trace()) std::cerr<<"region patch "<<l<<" "<<L.k->name<<": behind the other patch of one of its curves, area "<<c.area<<" at "<<c.many[0][0]<<","<<c.many[0][1]<<"\n";
                continue;
            }
            bool invert=false;
            if(L.k->outer) {
                // sense of the region: du x dv against the outward normal
                double best_val=0;
                for(size_t i=0;i<candidates.size() && i<8;++i) {
                    V2 q=candidates[i].second;
                    V3 x3,fu,fv;
                    L.afg(q,x3,fu,fv);
                    V3 nn=cross(fu,fv),bb=L.k->outer(q[0],q[1]);
                    double z=dot(nn,bb)/std::max(norm(nn)*norm(bb),1e-300);
                    if(instr::abs(z)>instr::abs(best_val)) best_val=z;
                }
                if(!(instr::abs(best_val)>.05)) refuse("bounding: sense of a region on a fold cannot be determined");
                invert=best_val<0;
                if(given && invert) continue;            // past the fold, so covered (see no_fold_inside)
            }
            Subdivision::Region r{p,holes[p],invert};
            rectangle(L,out,r);
            out.kept.push_back(std::move(r));
        }
    }

    // A region along a piece of side whose given neighbor was left out lies inside, for that neighbor does and no curve runs in between. This
    // needs no measuring, which says nothing in a sliver. (If a curve was missed there, the shell stays open.)
    bool beside_left_out(int l,const std::vector<LocalEdge>& edges,const std::vector<int>& loop) const {
        if(given) for(int h:loop) {
            const auto& e=edges[size_t(h/2)];
            if(e.kind==0 && patch[size_t(l)].k->across[size_t(e.side)][0]<0 && !patch[size_t(l)].pole[size_t(e.side)]) return true;
        }
        return false;
    }
    // The direction d in the parameters of a patch at u, in space.
    static V3 in_space(const Patch& L,V2 u,V2 d) {
        V3 x,fu,fv;
        L.afg(u,x,fu,fv);
        return d[0]*fu+d[1]*fv;
    }
    // The outward normal of the body where it makes this place of a given patch.
    V3 outward(const Patch& L,V2 u) const {
        if(L.k->outer) return L.k->outer(u[0],u[1]);
        V3 x,fu,fv;
        L.afg(u,x,fu,fv);
        return cross(fu,fv);
    }
    // Every point of a given patch lies on the body at some moment, so what lies just behind it, against its outward normal, is covered.
    // A region that leaves one of its curves on that side of the other patch is not in the result, however shallow it is. The mean sine
    // along each curve decides: where the patches touch, at its ends, the sign says nothing. With t along the curve the region lies
    // towards N x t, so sine = t . (n x N): only the normals have to be right, and they are at the solved points. Halfway a chord that
    // runs into a pinched corner the two patches are farther apart than the corner is away; and on a narrow strip a chord in the
    // parameters can be square to the curve.
    bool behind(int l,const std::vector<LocalEdge>& edges,const std::vector<int>& loop) const {
        const Patch& L=patch[size_t(l)];
        for(int h:loop) {
            const auto& e=edges[size_t(h/2)];
            if(e.kind!=1 || cut[size_t(e.c)].a==cut[size_t(e.c)].b) continue;
            const Cut& k=cut[size_t(e.c)];
            const Patch& M=patch[size_t(e.part?k.a:k.b)];
            double sum=0,length=0;
            const auto add=[&](const X4& y,V3 along) {
                V3 x,fu,fv;
                L.afg(at2(y,e.part),x,fu,fv);
                const V3 N=cross(fu,fv),n=outward(M,at2(y,1-e.part));
                sum+=dot(along,cross(n,N))/std::max(norm(n)*norm(N),1e-300);
                length+=norm(along);
            };
            for(size_t i=1;i+1<k.x.size();++i) if(k.arc[i]>e.b0 && k.arc[i]<e.b1) add(k.x[i],k.p[i+1]-k.p[i-1]);
            if(!(length>0)) for(size_t i=0;i+1<k.x.size();++i) if(k.arc[i]>=e.b0 && k.arc[i+1]<=e.b1) {
                X4 y;
                for(size_t m=0;m<4;++m) y[m]=.5*(k.x[i][m]+k.x[i+1][m]);
                add(y,k.p[i+1]-k.p[i]);
            }
            if((h%2?-1:1)*sum<-1e-7*length) return true;
        }
        return false;
    }
    // A thin region that the choice function does not decide (all test points in the doubt band, e.g. between a shared
    // side and an almost tangent curve along that side): the boundary of the result continues across a shared side, so
    // the region across a piece of side of this region has the same verdict (otherwise that piece of side would be a
    // free edge). The point across lies on a perpendicular to the side of the neighboring patch, before the first
    // curve of that patch; tried at 1/2, 1/4, 3/4 ... of that piece.
    int over_side(int l,const std::vector<LocalEdge>& edges,const std::vector<int>& loop) const {
        for(int h:loop) {
            const auto& e=edges[h/2];
            if(e.kind!=0 || !(instr::abs(e.s1-e.s0)>1e-9)) continue;
            auto it=neighbor.find({l,e.side});
            if(it==neighbor.end()) continue;
            const auto [nl,nz]=it->second;
            const Patch& N=patch[nl];
            if(N.away) continue;
            const V3 p=patch[l].f(patch[l].side(e.side,.5*(e.s0+e.s1)));
            const auto pr=project(N,nz,p);
            if(!(pr.second<1e-8*S)) continue;
            const V2 a=N.side(nz,pr.first);
            const V2 d=min2(N.dom[(nz+1)%N.n()],N.dom[nz]);
            const V2 in=mul2(1/length2(d),V2{-d[1],d[0]});
            // free piece of the perpendicular: up to the first curve or side of the neighboring patch
            double t=1;
            for(int i=1;i<=64;++i) {
                const V2 q=plus2(a,mul2(i/64.,in));
                if(!N.contains(q,0) || declared(nl,a,q)) {t=(i-1)/64.;break;}
            }
            if(!(t>0)) continue;
            for(double f:{.5,.25,.75,.125,.375,.625,.875}) {
                const int k=command.choose(N.f(plus2(a,mul2(f*t,in))),N.k->part);
                if(k) {
                    if(trace()) std::cerr<<"region patch "<<l<<" "<<patch[l].k->name<<": verdict "<<k<<" of patch "<<nl<<" across side "<<e.side<<"\n";
                    return k;
                }
            }
        }
        return 0;
    }

    // The bounding rectangle of a region, with margin for a free face.
    void rectangle(const Patch& L,const Subdivision& s,Subdivision::Region& r) const {
        auto extend=[&](const std::vector<int>& loop) {
            for(int h:loop) for(auto q:s.edges[size_t(h/2)].uv)
                for(int k=0;k<2;++k){r.lo[k]=std::min(r.lo[k],q[k]);r.hi[k]=std::max(r.hi[k],q[k]);}
        };
        extend(s.cycles[size_t(r.cycle)].h);
        for(int g:r.holes) extend(s.cycles[size_t(g)].h);
        if(L.k->d.type=="plane") return;
        for(int k=0;k<2;++k) {
            double m=.02*(r.hi[k]-r.lo[k])+1e-6;
            r.lo[k]-=m;r.hi[k]+=m;
            if(L.square) {r.lo[k]=std::max(r.lo[k],0.);r.hi[k]=std::min(r.hi[k],1.);}
            else if(given) {
                // No edge leaves the patch, and just beyond it the surface may fold back.
                double low=1e300,high=-1e300;
                for(V2 q:L.dom) {low=std::min(low,q[k]);high=std::max(high,q[k]);}
                r.lo[k]=std::max(r.lo[k],low);r.hi[k]=std::min(r.hi[k],high);
            }
        }
        if(!L.k->turn_edge) return;
        // If the surface contains a piece of the fold, the face asks for a surface of its own
        // (sweep/dovetail_surface.cpp): a reader that projects the edges back onto the surface otherwise also finds
        // them on the folded-back side.
        bool plus=false,min=false;
        for(int i=0;i<=24;++i) for(int j=0;j<=24;++j) {
            const V2 q{r.lo[0]+(r.hi[0]-r.lo[0])*i/24.,r.lo[1]+(r.hi[1]-r.lo[1])*j/24.};
            const double z=sense(L,q,{0,0,0});
            if(z>0) plus=true; else if(z<0) min=true;
        }
        r.fold=plus && min;
    }

    void make_face(Shell& shell,int l,const std::vector<LocalEdge>& edges,const std::vector<Cycle>& cycles,
                   const Subdivision::Region& r) {
        const Patch& L=patch[l];
        auto hold=shared_from_this();
        bool around=command.times[L.k->part]!=r.invert;
        std::vector<std::vector<int>> loops{cycles[r.cycle].h};
        for(int g:r.holes) loops.push_back(cycles[g].h);
        if(r.past_fold) std::rethrow_exception(r.past_fold);
        const V2 lo=r.lo,hi=r.hi;
        const bool flat=L.k->d.type=="plane";
        auto to_surface=[=](V2 p) {
            V2 q{(p[0]-lo[0])/(hi[0]-lo[0]),(p[1]-lo[1])/(hi[1]-lo[1])};
            if(around) q[0]=1-q[0];
            return q;
        };
        if(trace()) {
            std::cerr<<"face from patch "<<l<<":";
            for(auto& loop:loops) {
                std::cerr<<" [";
                for(int h:loop) {
                    const LocalEdge& e=edges[h/2];
                    V2 q=h%2?e.uv.back():e.uv.front();
                    V3 p=L.f(q);
                    if(e.kind==0) std::cerr<<" z"<<e.side; else std::cerr<<" k"<<e.c;
                    std::cerr<<(h%2?"-":"+")<<(e.kind?(e.part?"d1":"d0"):"")<<"@"<<p[0]<<","<<p[1]<<","<<p[2]<<"/uv"<<q[0]<<","<<q[1];
                }
                std::cerr<<" ]";
            }
            std::cerr<<"\n";
        }
        std::vector<Loop> l3;
        std::vector<std::vector<std::function<V2(double)>>> luv;
        std::vector<std::vector<Named>> name;
        for(auto& loop:loops) {
            Loop a;
            std::vector<std::function<V2(double)>> b;
            std::vector<Named> w;
            for(int h:loop) {
                const LocalEdge& e=edges[h/2];
                bool back=h%2;
                // A collapsed side is no edge; its loop runs on through the point.
                Named d=back!=around?Named{e.vb,e.va,e.name}:Named{e.va,e.vb,e.name};
                if(e.kind) for(double s:charts.at(e.c).kinks()) {
                    const double t=(s-e.b0)/(e.b1-e.b0);
                    if(t>0 && t<1) d.kinks.push_back(back!=around?1-t:t);
                }
                std::stable_sort(d.kinks.begin(),d.kinks.end());
                w.push_back(std::move(d));
                Curve k3;
                std::function<V2(double)> kuv;
                if(e.kind==0) {
                    const Patch* P=&L;
                    int z=e.side;
                    double s0=e.s0,s1=e.s1;
                    if(back) std::swap(s0,s1);
                    k3=[P,z,s0,s1,hold](double t){return P->f(P->side(z,s0+t*(s1-s0)));};
                    kuv=[P,z,s0,s1,to_surface](double t){return to_surface(P->side(z,s0+t*(s1-s0)));};
                } else {
                    auto chart=charts.at(e.c);
                    double b0=e.b0,b1=e.b1;
                    if(back) std::swap(b0,b1);
                    int d=e.part;
                    const Patch* A=&patch[cut[e.c].a];
                    // At the ends exactly the arc length of the node (b0 + (b1 - b0) is not always b1): at a touch
                    // point the system is singular and Newton would land just beside it.
                    k3=[chart,b0,b1,A,hold](double t){X4 x=chart.x(t>=1?b1:b0+t*(b1-b0));return A->f({x[0],x[1]});};
                    kuv=[chart,b0,b1,d,to_surface](double t){X4 x=chart.x(t>=1?b1:b0+t*(b1-b0));return to_surface({x[2*d],x[2*d+1]});};
                }
                a.push_back(k3);
                b.push_back(kuv);
            }
            if(around) {
                a=around_loop(a);
                std::reverse(b.begin(),b.end());
                for(auto& f:b) {auto g=f;f=[g](double t){return g(1-t);};}
                std::reverse(w.begin(),w.end());
            }
            name.push_back(std::move(w));
            l3.push_back(std::move(a));
            luv.push_back(std::move(b));
        }
        if(flat) {
            Surface d=L.k->d;
            if(around) d.axis=-1*d.axis;
            Loop outer=l3[0];
            std::vector<Loop> holes(l3.begin()+1,l3.end());
            shell.trim(d,true,outer,holes,name,given?&names:nullptr);
        } else {
            const Patch* P=&L;
            Field g=[P,lo,hi,around,hold](double s,double r) {
                if(around) s=1-s;
                return P->f({lo[0]+s*(hi[0]-lo[0]),lo[1]+r*(hi[1]-lo[1])});
            };
            shell.freeform(g,l3,luv,name,given?&names:nullptr);
            shell.faces.back().rule_check=true;
            if(L.k->jet) shell.faces.back().jet=[P,lo,hi,around,hold](double s,double r,V3& x,V3& du,V3& dv) {
                if(around) s=1-s;
                P->k->jet(lo[0]+s*(hi[0]-lo[0]),lo[1]+r*(hi[1]-lo[1]),x,du,dv);
                du=((around?-1:1)*(hi[0]-lo[0]))*du;
                dv=(hi[1]-lo[1])*dv;
            };
            if(L.k->line) shell.faces.back().line=[P,lo,hi,around,hold](double r,bool slopes)->Isoline {
                return [l=P->k->line(lo[1]+r*(hi[1]-lo[1]),slopes),lo,hi,around](double s,V3& x,V3* du,V3* dv) {
                    if(around) s=1-s;
                    l(lo[0]+s*(hi[0]-lo[0]),x,du,dv);
                    if(du) *du=((around?-1:1)*(hi[0]-lo[0]))**du;
                    if(dv) *dv=(hi[1]-lo[1])**dv;
                };
            };
            if(auto it=apexes.find(l);it!=apexes.end())
                for(V2 q:it->second) shell.faces.back().apex.push_back(to_surface(q));
            shell.faces.back().fold=r.fold;
            if(L.k->outer) {
                const Candidate* K=L.k;
                const bool opposite=command.times[L.k->part];
                shell.faces.back().normal=[K,lo,hi,around,opposite,hold](double s,double r) {
                    if(around) s=1-s;
                    V3 n=K->outer(lo[0]+s*(hi[0]-lo[0]),lo[1]+r*(hi[1]-lo[1]));
                    return opposite?-1*n:n;
                };
            }
        }
    }
    static Loop around_loop(const Loop& l) {return around(l);}
    // A sheet never bounds the result on both sides of its fold: past it the body has already covered the point. How deep, goes with the
    // third power of the way past the fold, so the choice cannot see a small folded corner; the sense of the sheet can. A face with both
    // senses misses a double curve. The places lie inside the loops of the face, on a grid over their rectangle.
    void no_fold_inside(const Patch& L,const Subdivision& s,const Subdivision::Region& r) const {
        if(!given || !L.k->outer || !L.k->jet) return;
        std::vector<std::vector<V2>> loops;
        const auto outline=[&](int cycle) {
            loops.emplace_back();
            for(int h:s.cycles[size_t(cycle)].h) {
                std::vector<V2> q=s.edges[size_t(h/2)].uv;
                if(h%2) std::reverse(q.begin(),q.end());
                loops.back().insert(loops.back().end(),q.begin(),q.end()-1);
            }
        };
        outline(r.cycle);
        for(int g:r.holes) outline(g);
        V2 lo{1e300,1e300},hi{-1e300,-1e300};
        for(auto& l:loops) for(V2 q:l) for(size_t d=0;d<2;++d) {lo[d]=std::min(lo[d],q[d]);hi[d]=std::max(hi[d],q[d]);}
        constexpr int n=96;
        for(int j=0;j<n;++j) {
            const double v=lo[1]+(hi[1]-lo[1])*(j+.5)/n;
            std::vector<double> cross_at;
            for(auto& l:loops) for(size_t i=0;i<l.size();++i) {
                const V2 a=l[i],b=l[(i+1)%l.size()];
                if((a[1]>v)!=(b[1]>v)) cross_at.push_back(a[0]+(b[0]-a[0])*(v-a[1])/(b[1]-a[1]));
            }
            std::stable_sort(cross_at.begin(),cross_at.end());
            for(size_t i=0;i+1<cross_at.size();i+=2) for(int k=0;k<n;++k) {
                const double w=cross_at[i+1]-cross_at[i];
                const V2 u{cross_at[i]+w*(k+.5)/n,v};
                V3 x,fu,fv;
                L.afg(u,x,fu,fv);
                const V3 out=L.k->outer(u[0],u[1]);
                if(dot(cross(fu,fv),out)<-1e-6*norm(fu)*norm(fv)*norm(out)) {
                    if(trace()) std::cerr<<"fold inside a face of "<<L.k->name<<" at "<<u[0]<<","<<u[1]<<" space "<<x[0]<<","<<x[1]<<","<<x[2]<<"\n";
                    refuse("bounding: a face reaches past the fold of its sheet, a double curve near it was not found");
                }
            }
        }
    }

    std::vector<Chart> charts;
    std::vector<int> provenance;
    Names names;               // of the nodes and edges handed to the shell, if the neighbors are given
};
}

void apexes(Shell&,size_t,double);  // sweep/dovetail_tips.cpp
int own_surfaces(Shell&,size_t,bool);    // sweep/dovetail_surface.cpp
int knots_loose(Shell&,size_t);       // sweep/nonmanifold_nodes.cpp

void limit(Shell& s,const Bounding& o) {
    // The edges and faces of the shell refer to the patches and intersection curves. The work stays alive as long as
    // the shell uses it.
    auto p=std::make_shared<Work>(o);
    auto& w=*p;
    const PhaseClock clock("bounding");
    w.patches();
    w.preselection();
    clock("patches");
    w.meshes();
    w.contacts();
    clock("meshes");
    w.start_points();
    clock("starting points");
    w.curves();
    clock("curves");
    w.tangential();
    clock("tangential");
    w.drop_nets();
    w.swallows();
    w.triple_points();
    clock("triple points");
    for(int c=0;c<int(w.cut.size());++c) w.charts.push_back({&w,c});
    each(w.charts.size(),[&](size_t c) {
        w.charts[c].guide();
        w.charts[c].find_valley();
        w.charts[c].smooth();
    });
    clock("smooth curves");
    size_t first=s.faces.size();
    w.regions(s);
    clock("regions");
    if(trace() && w.given) std::cerr<<"given edges: a face at most "<<w.names.worst/w.S<<" S beside its edge\n";
    if(trace()) {
        std::cerr<<"bounding: "<<s.faces.size()<<" faces, "<<s.edges.size()<<" edges\n";
        std::vector<int> forward(s.edges.size()),back(s.edges.size());
        for(size_t f=first;f<s.faces.size();++f) for(auto& l:s.faces[f].loops) for(int k:l) ++(k>0?forward:back)[instr::abs(k)-1];
        for(size_t i=0;i<s.edges.size();++i) if(forward[i]!=1 || back[i]!=1) {
            std::cerr<<"  open edge "<<i<<" "<<forward[i]<<"/"<<back[i]<<" faces:";
            for(size_t f=first;f<s.faces.size();++f) for(auto& l:s.faces[f].loops) for(int k:l)
                if(instr::abs(k)-1==int(i)) std::cerr<<" "<<w.provenance[f-first]<<"("<<w.patch[w.provenance[f-first]].k->name<<")";
            auto& e=s.edges[i];
            std::cerr<<" from "<<s.points[e.a][0]<<","<<s.points[e.a][1]<<","<<s.points[e.a][2]<<" to "<<s.points[e.b][0]<<","<<s.points[e.b][1]<<","<<s.points[e.b][2]<<"\n";
        }
    }
    own_surfaces(s,first,w.given);
    apexes(s,first,o.scale);
    knots_loose(s,first);
}
}
