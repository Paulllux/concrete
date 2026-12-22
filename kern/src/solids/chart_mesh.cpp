#include "solids/chart_mesh.h"
#include "core/mesh_settings.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <stdexcept>
#include "core/libm.h"

namespace wkern::detail {
void chart_mesh(Mesh&, const std::vector<std::array<Id,2>>&);
}

namespace wkern::freeform {
namespace {
using P = Sample6;
using Three = std::array<Id,3>;
using Flank = std::array<Id,2>;
using Key = std::uint64_t;
constexpr double pi = pi_d;

Key pairing(Id a, Id b) { return Key(a)<<32 | b; }
Key line(Id a, Id b) { return a<b ? pairing(a,b) : pairing(b,a); }
P sum(P a,P b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
P mul(P a,double k) { return {a[0]*k,a[1]*k,a[2]*k}; }
P min_point(P a,P b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
double dot(P a,P b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
P cross(P a,P b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
P unit(P p) {
    const double l=std::sqrt(dot(p,p));
    if (!(l>0)) throw std::runtime_error("axis of mesh chart missing");
    return mul(p,1/l);
}
double side(P a,P b,P c) {
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
}

// The pole lies outside the part of the sphere to cover. For a lateral the projection radius decreases with
// height, so that angle × height and the chart have the same sense. Around a sharp apex the chart closes in the
// middle.
class Projection {
    MeshChart k;
    P x,y,z;
    bool point;
public:
    explicit Projection(const MeshChart& chart) : k(chart), point(k.shape==Shape::cone && k.end==0) {
        z=unit(k.shape==Shape::sphere ? mul(k.pole,-1) : k.axis);
        P helper{};
        int j=0;
        for (int i=1;i<3;++i) if (std::abs(z[i])<std::abs(z[j])) j=i;
        helper[j]=1;
        x=unit(cross(helper,z));
        y=cross(z,x);
    }

    P face(P p) const {
        const P q=min_point(p,k.p);
        const double a=dot(q,x), b=dot(q,y), c=dot(q,z);
        if (k.shape==Shape::box) return {a,b,0};
        const double r=dmath::hypot(a,b);
        if (k.shape==Shape::sphere) {
            if (r==0 && c<=0) throw std::runtime_error("mesh pole on a sphere edge");
            const double f=c<0 ? (k.r-c)/(r*r) : 1/(k.r+c);
            return {a*f,b*f,0};
        }
        if (point && r<k.r*1e-14) return {};
        if (!(r>0)) throw std::runtime_error("axis in lateral mesh");
        // Around a touching cap the chord of a circle can fall on the inner arc. A second chart with four
        // straight sides keeps a line of constant height straight there.
        if (k.square) {
            double s=std::max(std::abs(a),std::abs(b)),t=2-c/k.h;
            return {a/s*t,b/s*t,0};
        }
        const double f=(point ? r/k.r : 2-c/k.h)/r;
        return {a*f,b*f,0};
    }

    P space(P a) const {
        const P radial=sum(mul(x,a[0]),mul(y,a[1]));
        if (k.shape==Shape::box) return sum(k.p,radial);
        const double r2=dot(a,a);
        if (k.shape==Shape::sphere)
            return sum(k.p,mul(sum(mul(radial,2),mul(z,1-r2)),k.r/(1+r2)));
        const double rho=std::sqrt(r2);
        const double d=k.square?std::max(std::abs(a[0]),std::abs(a[1])):rho;
        const double t=std::clamp((point ? 1 : 2)-d,0.,1.);
        const double r=(1-t)*k.r+t*k.end;
        return sum(sum(k.p,mul(z,t*k.h)),mul(radial,rho>0 ? r/rho : 0));
    }

    template<class F> void grid(F append) const {
        if (k.shape==Shape::box) return;
        if (point) append(P{},true);
        const bool sphere=k.shape==Shape::sphere;
        // The arc of a narrow cone sector becomes very short near the apex. For STL refine both the layers and
        // the angular division per layer.
        const int factor=detail::fine_mesh && k.shape==Shape::cone ? 4 : 1;
        const int layers=sphere ? int(detail::mesh_minimum(14.,28.)) : 6*factor;
        for (int i=1;i<layers;++i) {
            const double t=double(i)/layers;
            const double r=sphere ? dmath::tan(t*pi/2) : (point ? 1 : 2)-t;
            const int n=sphere ? std::max(6,int(std::ceil(2*layers*dmath::sin(pi*t)))) :
                        point ? std::max(6,int(std::ceil(32*r*factor))) : 32*factor;
            for (int j=0;j<n;++j) {
                const double a=(j+.37+.5*(i%2))*2*pi/n;
                const double s=k.square?r/std::max(std::abs(dmath::cos(a)),std::abs(dmath::sin(a))):r;
                append(P{s*dmath::cos(a),s*dmath::sin(a),0},false);
            }
        }
        if (sphere) append(P{},false);
    }
};

void sphere_mesh(const MeshChart& chart,int sense,Mesh& mesh) {
    constexpr Id n=32, m=16;
    const Id start=Id(mesh.samples.size());
    auto three=[&](Id a,Id b,Id c) {
        if (sense<0) std::swap(b,c);
        mesh.triangles.push_back({a,b,c});
    };
    auto point=[&](P v){ mesh.samples.push_back(sum(chart.p,mul(v,chart.r))); };
    point({0,0,-1});
    for (Id i=1;i<m;++i) {
        const double h=pi*(double(i)/m-.5), r=dmath::cos(h);
        const Id row=Id(mesh.samples.size());
        for (Id j=0;j<n;++j) {
            const double t=2*pi*j/n;
            point({r*dmath::cos(t),r*dmath::sin(t),dmath::sin(h)});
            const Id a=row+j,b=row+(j+1)%n;
            if (i==1) three(start,b,a);
            else { three(a-n,b-n,b); three(a-n,b,a); }
            if (i+1==m) three(a,b,row+n);
        }
    }
    point({0,0,1});
}

// Place only inner samples. The chords of the directed loops stay identical on both sides. For an apex on an
// inner diagonal both adjacent triangles must use the same new index.
void insert(Mesh& chart,Mesh& mesh,const Projection& projection,P q,bool top) {
    auto& d=chart.triangles;
    auto& p=chart.samples;
    for (std::size_t j=0;j<d.size();++j) {
        const auto [a,b,c]=d[j];
        if (top && (p[a]==q || p[b]==q || p[c]==q)) return;
        const double s=side(p[a],p[b],q),t=side(p[b],p[c],q),u=side(p[c],p[a],q);
        if (s<0 || t<0 || u<0) continue;
        const double small=std::min({s,t,u});
        const Id k=Id(p.size());
        if (small<=(s+t+u)*1e-9) {
            if (!top) return;
            const int i=s==small ? 0 : t==small ? 1 : 2;
            const Id v=d[j][i],w=d[j][(i+1)%3],h=d[j][(i+2)%3];
            for (std::size_t l=0;l<d.size();++l) for (int r=0;r<3;++r) {
                if (d[l][r]!=w || d[l][(r+1)%3]!=v) continue;
                const Id g=d[l][(r+2)%3];
                d[j]={v,k,h}; d[l]={w,k,g};
                d.push_back({k,w,h}); d.push_back({k,v,g});
                p.push_back(q);
                mesh.samples.push_back(projection.space(q));
                return;
            }
            return;
        }
        d[j]={a,b,k};
        d.push_back({b,c,k});
        d.push_back({c,a,k});
        p.push_back(q);
        mesh.samples.push_back(projection.space(q));
        return;
    }
}

// Lawson flips on the inner diagonals of one chart only. Two opposite angles with a negative sum of cotangents
// are together larger than π. For nearly equal diagonals we keep the earlier choice. Directed side -> triangle,
// as open addressing (linear probing): the same operations as an unordered_map (set, find, erase, count,
// iterate), without an allocation per side.
class SideChart {
    std::vector<Key> key;
    std::vector<Id> value;
    std::vector<unsigned char> state;           // 0 empty, 1 occupied, 2 erased
    std::size_t occupied=0,used=0,mask=0;
    static std::size_t mix(Key k) {
        k^=k>>33; k*=0xff51afd7ed558ccdULL; k^=k>>33; k*=0xc4ceb9fe1a85ec53ULL; k^=k>>33;
        return std::size_t(k);
    }
    void size(std::size_t n) {
        std::size_t c=16;
        while (c<2*n) c*=2;
        std::vector<Key> s(c);
        std::vector<Id> w(c);
        std::vector<unsigned char> t(c);
        std::swap(s,key); std::swap(w,value); std::swap(t,state);
        mask=c-1; occupied=used=0;
        for (std::size_t i=0;i<t.size();++i) if (t[i]==1) set(s[i],w[i]);
    }
public:
    static constexpr std::size_t no_spot=std::size_t(-1);
    void reserve(std::size_t n) { size(n); }
    std::size_t find(Key k) const {
        if (state.empty()) return no_spot;
        for (std::size_t i=mix(k)&mask;;i=(i+1)&mask) {
            if (state[i]==0) return no_spot;
            if (state[i]==1 && key[i]==k) return i;
        }
    }
    void set(Key k,Id w) {
        if (2*(used+1)>state.size()) size(std::max<std::size_t>(occupied+1,state.size()/2));
        std::size_t freeform=no_spot,i=mix(k)&mask;
        for (;;i=(i+1)&mask) {
            if (state[i]==1 && key[i]==k) { value[i]=w; return; }
            if (state[i]==2 && freeform==no_spot) freeform=i;
            if (state[i]==0) break;
        }
        if (freeform==no_spot) { freeform=i; ++used; }
        key[freeform]=k; value[freeform]=w; state[freeform]=1; ++occupied;
    }
    bool count(Key k) const { return find(k)!=no_spot; }
    Id op(std::size_t i) const { return value[i]; }
    Id at(Key k) const {
        const auto i=find(k);
        if (i==no_spot) throw std::out_of_range("SideChart::at");
        return value[i];
    }
    void dmath_spot(std::size_t i) { state[i]=2; --occupied; }
    void dmath(Key k) { const auto i=find(k); if (i!=no_spot) dmath_spot(i); }
    template<class F> void each(const F& f) const {
        for (std::size_t i=0;i<state.size();++i) if (state[i]==1) f(key[i]);
    }
};

class Diagonals {
    Mesh& chart;
    SideChart neighbor;
    std::vector<Flank> work;

    void record(Id j) {
        auto t=chart.triangles[j];
        for (int i=0;i<3;++i) {
            Id a=t[i], b=t[(i+1)%3];
            neighbor.set(pairing(a,b),j);
            if (neighbor.count(pairing(b,a))) work.push_back({a,b});
        }
    }
    Id third(Id j,Id a,Id b) const {
        for (Id c:chart.triangles[j]) if (c!=a && c!=b) return c;
        throw std::runtime_error("duplicate node in chart");
    }
public:
    explicit Diagonals(Mesh& k):chart(k) {
        neighbor.reserve(4*k.triangles.size());
        for (Id i=0;i<k.triangles.size();++i) record(i);
    }

    void improve() {
        auto& p=chart.samples;
        std::size_t rest=64*chart.triangles.size();
        while (!work.empty() && rest--) {
            auto [a,b]=work.back();
            work.pop_back();
            const auto h=neighbor.find(pairing(a,b)),r=neighbor.find(pairing(b,a));
            if (h==SideChart::no_spot || r==SideChart::no_spot) continue;
            const Id j=neighbor.op(h),k=neighbor.op(r);
            const Id c=third(j,a,b),d=third(k,b,a);
            if (side(p[c],p[d],p[b])<=0 || side(p[d],p[c],p[a])<=0) continue;
            const auto ca=min_point(p[a],p[c]),cb=min_point(p[b],p[c]);
            const auto da=min_point(p[a],p[d]),db=min_point(p[b],p[d]);
            const double l=dot(ca,cb)*side(p[d],p[b],p[a]);
            const double m=dot(da,db)*side(p[c],p[a],p[b]);
            if (l+m>=-1e-12*(std::abs(l)+std::abs(m))) continue;
            if (neighbor.count(pairing(c,d)) || neighbor.count(pairing(d,c))) continue;
            neighbor.dmath_spot(h); neighbor.dmath_spot(r);
            chart.triangles[j]={c,d,b};
            chart.triangles[k]={d,c,a};
            record(j); record(k);
        }
    }

    // An inner chord between two edge samples can also occur on the neighboring surface. Then split that chord
    // on its own surface.
    void distinction(Mesh& mesh,const Projection& projection,Id bound,std::unordered_set<Key>& occupied) {
        std::vector<Flank> is_double;
        neighbor.each([&](Key s) {
            Id a=Id(s>>32), b=Id(s);
            if (a<b && b<bound && neighbor.count(pairing(b,a)) && !occupied.insert(line(a,b)).second)
                is_double.push_back({a,b});
        });
        std::stable_sort(is_double.begin(),is_double.end());
        for (auto [a,b]:is_double) {
            const Id k=Id(mesh.samples.size());
            P q=mul(sum(chart.samples[a],chart.samples[b]),.5);
            mesh.samples.push_back(projection.space(q));
            chart.samples.push_back(q);
            for (int i=0;i<2;++i) {
                const Id j=neighbor.at(pairing(a,b)),c=third(j,a,b);
                chart.triangles[j]={a,k,c};
                chart.triangles.push_back({k,b,c});
                neighbor.dmath(pairing(a,b));
                record(j); record(Id(chart.triangles.size()-1));
                std::swap(a,b);
            }
        }
    }
};

// Point contacts keep one exact node in the B-rep. Only the display gets a separate index for every extra
// closed fan.
void fans(Mesh& mesh) {
    const auto count=mesh.triangles.size()*3;
    auto next=[](Id i){return i%3==2 ? i-2 : i+1;};
    auto point=[&](Id i)->Id& {return mesh.triangles[i/3][i%3];};
    std::unordered_map<Key,Id> flank;
    flank.reserve(count);
    for (Id i=0;i<count;++i)
        if (!flank.emplace(pairing(point(i),point(next(i))),i).second)
            throw std::runtime_error("mesh side directed twice");
    // Record all transitions before the first index is split.
    std::vector<Id> over(count);
    for (Id i=0;i<count;++i) {
        const auto it=flank.find(pairing(point(next(i)),point(i)));
        if (it==flank.end()) throw std::runtime_error("open mesh fan");
        over[i]=next(it->second);
    }
    std::vector<bool> visited(count),known(mesh.samples.size());
    for (Id i=0;i<count;++i) {
        if (visited[i]) continue;
        const Id a=point(i);
        Id b=a;
        if (known[a]) {
            b=Id(mesh.samples.size());
            mesh.samples.push_back(mesh.samples[a]);
        }
        known[a]=true;
        Id j=i;
        do {
            if (visited[j]) throw std::runtime_error("broken mesh fan");
            visited[j]=true;
            point(j)=b;
            j=over[j];
        } while (i!=j);
    }
}
// Small edges can fall on one point after projection onto the face chart. Collapse only adjacent edge samples,
// in both neighboring faces before the triangulation. The B-rep and the measurements stay unchanged.
using Rows = std::vector<std::vector<Id>>;
Rows shorten(const Rows& source,Mesh& mesh) {
    auto& p=mesh.samples;
    if (p.empty()) return {};
    auto lo=p.front(),hi=lo;
    for (auto v:p) for (int k=0;k<3;++k) {
        lo[k]=std::min(lo[k],v[k]);
        hi[k]=std::max(hi[k],v[k]);
    }
    const auto diagonal=min_point(hi,lo);
    const double small=dot(diagonal,diagonal)*0x1p-92; // (64 eps)² in binary64
    // Leave out intermediate samples closer than the binary32 resolution. An end point is kept, also when the
    // arc gets only one chord.
    const double step=detail::fine_mesh ? std::max(dot(lo,lo),dot(hi,hi))*0x1p-48 : 0.;
    auto distance2=[&](Id a,Id b) {
        auto v=min_point(p[a],p[b]);
        return dot(v,v);
    };
    std::vector<Id> group(p.size());
    std::iota(group.begin(),group.end(),Id(0));
    auto find=[&](Id a){ while (group[a]!=a) a=group[a]; return a; };
    Rows out;
    out.reserve(source.size());
    for (const auto& edge:source) {
        auto& row=out.emplace_back();
        row.push_back(edge.front());
        for (std::size_t j=1;j<edge.size();++j) {
            Id a=row.back(),b=edge[j];
            if (j+1<edge.size() && (distance2(a,b)<step || distance2(b,edge.back())<step)) continue;
            row.push_back(b);
            if (distance2(a,b)<=small) {
                a=find(a); b=find(b);
                group[std::max(a,b)]=std::min(a,b);
            }
        }
    }
    std::vector<bool> used(p.size());
    for (const auto& row:out) for (Id j:row) used[find(j)]=true;
    Id count=0;
    for (Id j=0;j<p.size();++j) {
        if (group[j]!=j) group[j]=group[group[j]];
        else if (used[j]) {
            p[count]=p[j];
            group[j]=count++;
        }
    }
    p.resize(count);
    for (auto& row:out) {
        for (auto& a:row) a=group[a];
        row.erase(std::unique(row.begin(),row.end()),row.end());
    }
    return out;
}

// If a narrow strip vanishes completely in the display, its two long sides can become the same chord in
// opposite sense. Only identical mesh indices on the same face may cancel each other.
void strike_return(std::vector<Flank>& flanks) {
    std::unordered_multimap<Key,std::size_t> open;
    open.reserve(flanks.size());
    for (std::size_t j=0;j<flanks.size();++j) {
        auto [a,b]=flanks[j];
        auto t=open.find(pairing(b,a));
        if (t==open.end()) open.emplace(pairing(a,b),j);
        else {
            flanks[t->second][0]=flanks[j][0]=none;
            open.erase(t);
        }
    }
    flanks.erase(std::remove_if(flanks.begin(),flanks.end(),
                                [](Flank k){return k[0]==none;}),flanks.end());
}
} // namespace

void separate_fans(Mesh& mesh) { fans(mesh); }

// Like insert(..., false) for each point: the first triangle (in order) that contains the point gets it, on a
// side or corner nothing happens. The triangles are not all traversed but found via cells on their envelope;
// thin or wrongly oriented triangles are always checked. Same choice, same mesh.
void refine_chart(Mesh& chart,const std::vector<Sample6>& points) {
    auto& d=chart.triangles;
    auto& p=chart.samples;
    if (points.size()<16 || d.size()<64) {
        const Projection face({Shape::box,{},{0,0,1}});
        Mesh loose;
        for (auto q:points) insert(chart,loose,face,q,false);
        Diagonals(chart).improve();
        return;
    }
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for (const auto& t:d) for (Id i:t) for (int k:{0,1}) { lo[k]=std::min(lo[k],p[i][k]); hi[k]=std::max(hi[k],p[i][k]); }
    const double bx=std::max(hi[0]-lo[0],1e-300),by=std::max(hi[1]-lo[1],1e-300);
    const double n=std::sqrt(double(d.size()));
    const int nx=std::clamp(int(std::ceil(n*std::sqrt(bx/by))),1,1024),ny=std::clamp(int(std::ceil(n*std::sqrt(by/bx))),1,1024);
    const double wx=bx/nx,wy=by/ny,margin=1e-9*std::max(bx,by);
    auto cell=[&](double x,double w,double o,int m) { return std::clamp(int(std::floor((x-o)/w)),0,m-1); };
    std::vector<std::vector<Id>> cells(std::size_t(nx)*ny);
    std::vector<Id> always;
    auto take=[&](Id j) {
        const auto [a,b,c]=d[j];
        double l2=0;
        for (auto [x,y]:{std::pair{a,b},std::pair{b,c},std::pair{c,a}}) {
            const double ex=p[y][0]-p[x][0],ey=p[y][1]-p[x][1];
            l2=std::max(l2,ex*ex+ey*ey);
        }
        if (!(side(p[a],p[b],p[c])>1e-9*l2)) { always.push_back(j); return; }
        const int i0=cell(std::min({p[a][0],p[b][0],p[c][0]})-margin,wx,lo[0],nx);
        const int i1=cell(std::max({p[a][0],p[b][0],p[c][0]})+margin,wx,lo[0],nx);
        const int j0=cell(std::min({p[a][1],p[b][1],p[c][1]})-margin,wy,lo[1],ny);
        const int j1=cell(std::max({p[a][1],p[b][1],p[c][1]})+margin,wy,lo[1],ny);
        for (int i=i0;i<=i1;++i) for (int k=j0;k<=j1;++k) cells[std::size_t(i)*ny+k].push_back(j);
    };
    for (Id j=0;j<d.size();++j) take(j);
    for (auto q:points) {
        Id best=none;
        double s=0,t=0,u=0;
        auto check=[&](Id j) {
            if (j>=best) return;
            const auto [a,b,c]=d[j];
            const double s1=side(p[a],p[b],q),t1=side(p[b],p[c],q),u1=side(p[c],p[a],q);
            if (s1<0 || t1<0 || u1<0) return;
            best=j; s=s1; t=t1; u=u1;
        };
        if (q[0]>=lo[0]-margin && q[0]<=hi[0]+margin && q[1]>=lo[1]-margin && q[1]<=hi[1]+margin)
            for (Id j:cells[std::size_t(cell(q[0],wx,lo[0],nx))*ny+cell(q[1],wy,lo[1],ny)]) check(j);
        for (Id j:always) check(j);
        if (best==none) continue;
        if (std::min({s,t,u})<=(s+t+u)*1e-9) continue;
        const auto [a,b,c]=d[best];
        const Id k=Id(p.size());
        d[best]={a,b,k};
        d.push_back({b,c,k});
        d.push_back({c,a,k});
        p.push_back(q);
        take(best);                 // smaller than before: the old cells remain an ample choice
        take(Id(d.size()-2));
        take(Id(d.size()-1));
    }
    Diagonals(chart).improve();
}

void edge_mesh(const BRep& bound,const std::vector<MeshChart>& charts,const Rows& source,Mesh& mesh,bool repair) {
    const auto shortened=detail::fine_mesh || repair ? shorten(source,mesh) : Rows{};
    const auto& rows=shortened.empty() ? source : shortened;
    const Id edge_points=Id(mesh.samples.size());
    std::unordered_set<Key> occupied;
    for (const auto& row:rows) for (std::size_t j=1;j<row.size();++j)
        occupied.insert(line(row[j-1],row[j]));
    for (Id i=0;i<bound.faces.size();++i) {
        const auto& v=bound.faces[i];
        const auto& k=charts.at(i);
        if (v.loops.empty() && k.shape==Shape::sphere) {
            sphere_mesh(k,v.sense,mesh);
            continue;
        }
        const Projection projection(k);
        Mesh chart;
        chart.samples.resize(mesh.samples.size());
        std::vector<Flank> flanks;
        for (Id l:v.loops) {
            const Id start=bound.loops[l].begin;
            Id h=start;
            do {
                const auto& half=bound.half_edges[h];
                const auto& row=rows.at(half.edge);
                const bool forward=(bound.edges[half.edge].forward==h)==(v.sense>0);
                for (Id j:row) chart.samples.at(j)=projection.face(mesh.samples.at(j));
                for (std::size_t j=1;j<row.size();++j)
                    flanks.push_back(forward ? Flank{row[j-1],row[j]} : Flank{row[j],row[j-1]});
                h=half.next;
            } while (h!=start);
        }
        if (repair) strike_return(flanks);
        detail::chart_mesh(chart,flanks);
        projection.grid([&](P q,bool top){insert(chart,mesh,projection,q,top);});
        Diagonals d(chart);
        d.improve();
        d.distinction(mesh,projection,edge_points,occupied);
        for (auto t:chart.triangles) {
            if (v.sense<0) std::swap(t[0],t[1]);
            mesh.triangles.push_back(t);
        }
    }
    fans(mesh);
    if (repair && !closed(mesh)) throw std::runtime_error("open mesh after collapsing edge samples");
}
} // namespace wkern::freeform
