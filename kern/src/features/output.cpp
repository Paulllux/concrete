// Output of the loop model: shared edges, mesh and STEP.
#include "features/output.h"
#include "solids/chart_mesh.h"
#include <cstdio>
#include <map>
#include <numeric>
#include "core/libm.h"

namespace wkern::detail {void chart_mesh(Mesh&,const std::vector<std::array<Id,2>>&);}
namespace wkern::feat {
namespace {
using V=Vec;
V operator+(V a,V b){for(int j=0;j<3;++j) a[j]+=b[j]; return a;}
V operator-(V a,V b){for(int j=0;j<3;++j) a[j]-=b[j]; return a;}
V operator*(V a,double k){for(auto& x:a) x*=k;return a;}
double in(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V out(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double length(V a){return std::sqrt(in(a,a));}
V unit(V a){
    auto d=length(a);
    if(!(d>0)) throw Unsupported("zero direction in output");
    return a*(1/d);
}
V transverse(V a,V n){return a-n*in(a,n);}
V vector(const P& p){
    V q;
    for(int j=0;j<3;++j){
        auto& i=p[j].i.c[0];
        q[j]=!p[j].q && i.l.sign()<=0 && i.h.sign()>=0 ? 0.:ben(p[j]);
        if(!std::isfinite(q[j])) throw Unsupported("coordinate outside output range");
    }
    return q;
}
// The two radii choose the short arc. For a quarter ellipse they are the two semi-axes in the order of the
// edge.
V sample_point(V a,V b,V c,const std::string& kind,double t){
    V x=a-c,y=b-c;
    if(kind=="spiral"){
        double z=x[2]+t*(y[2]-x[2]);
        x[2]=y[2]=0;
        double h=t*dmath::atan2(out(x,y)[2],in(x,y));
        auto u=unit(x);
        V v{-u[1],u[0],0};
        return c+V{0,0,z}+(u*dmath::cos(h)+v*dmath::sin(h))*(length(x)+t*(length(y)-length(x)));
    }
    V n=unit(out(x,y));
    if(kind=="miter"){
        bool back=x[2]!=0;
        if(back){std::swap(x,y);t=1-t;}
        double h=t*dmath::atan2(std::sqrt(2.)*std::abs(y[2])*length(x),in(x,y));
        return c+x*dmath::cos(h)+V{0,0,std::copysign(length(x)/std::sqrt(2.),y[2])}*dmath::sin(h);
    }
    if(kind=="ellipse"){
        double h=t*1.5707963267948966;
        return c+x*dmath::cos(h)+y*dmath::sin(h);
    }
    double h=t*dmath::atan2(length(out(x,y)),in(x,y));
    return c+x*dmath::cos(h)+out(n,x)*dmath::sin(h);
}
V normal(const Face9& f,V p){
    auto v=p-f.c;
    auto& s=*f.piece;
    if(s.type=="sphere") return unit(v);
    V u=unit(transverse(v,f.n));
    if(s.type=="torus") return unit(v-u*ben(s.r));
    if(s.type=="cone") return unit(u-f.n*dmath::tan(ben(s.s)));
    return u;
}
}
Skin::Skin(const Model& m){
    std::map<V,Id> ids;
    std::map<std::tuple<Id,Id,std::string,V>,int> pairs;
    std::vector<int> use;
    auto node=[&](V p){
        auto [it,created]=ids.emplace(p,Id(points.size()));
        if(created) points.push_back(p);
        return it->second;
    };
    for(auto& s:m.pieces){
        Face9 f{&s,vector(s.c),vector(s.n),true,{}};
        bool freeform=s.type=="variation" || s.type=="bilinear" || s.type=="spiral" ||
                  s.type=="helicoid" || s.type=="roll_edge" || s.type=="tube";
        if(freeform) f.n={0,0,1};
        else if(s.type!="plane" && s.type!="sphere") f.n=unit(f.n);
        for(auto& l:s.loops){
            if(l.size()<2) throw Unsupported("loop too short in operation");
            auto& row=f.loops.emplace_back();
            V sum{},base=vector(l.front().p);
            for(std::size_t j=0;j<l.size();++j){
                auto& r=l[j];
                V p=vector(r.p),q=vector(l[(j+1)%l.size()].p),c=vector(r.c);
                Id a=node(p),b=node(q);
                if(a==b){
                    // Two consecutive vertices of an exact loop round to the same double point: the edge between them
                    // is shorter than double resolution there (a face 1e-16 mm wide), so the output cannot hold it.
                    char t[240];
                    std::snprintf(t,sizeof t,"edge vanishes in output: both ends of an edge round to the same double point "
                                  "(%.17g, %.17g, %.17g); the edge is shorter than double resolution there",p[0],p[1],p[2]);
                    throw Unsupported(t);
                }
                auto key=std::make_tuple(std::min(a,b),std::max(a,b),r.kind,c);
                auto [it,created]=pairs.emplace(key,int(edges.size()+1));
                if(created){edges.push_back({a,b,r.kind,c,r.track,r.stretches}); use.push_back(1);}
                int k=it->second;
                if(!created && (edges[k-1].a!=b || ++use[k-1]!=2))
                    throw Unsupported("double or undirected edge in operation");
                row.push_back(created?k:-k);
                V h=r.track?r.track(.5):r.kind.empty()?(p+q)*.5:sample_point(p,q,c,r.kind,.5);
                sum=sum+out(p-base,h-base)+out(h-base,q-base);
            }
            if(f.loops.size()!=1) continue;
            if(s.type=="plane"){f.n=unit(sum);f.c=base;}
            else if(s.type!="roll" && !freeform && s.type!="roof_sphere" && s.type!="roof_cylinder") {
                // In the corners of a rectangular parameter strip the tangent directions determine the sense,
                // also on a hollow torus.
                double best=0;
                for(std::size_t j=0;j<l.size();++j){
                    auto& r=l[j];
                    auto& prior=l[(j+l.size()-1)%l.size()];
                    auto p=vector(r.p),a=vector(prior.p),b=vector(l[(j+1)%l.size()].p);
                    if(s.type!="sphere" && length(transverse(p-f.c,f.n))<=ben(s.r)*1e-14) continue;
                    auto t=[&](const LoopEdge& g,V q,V w,V end){
                        V c=vector(g.c);
                        if(g.kind.empty()) return unit(w-q);
                        if(g.track) return unit(w-q);
                        if(g.kind=="spiral") return unit(w-q);
                        if(g.kind=="ellipse") return unit(end==q?w-c:c-q);
                        return unit(out(out(q-c,w-c),end-c));
                    };
                    auto d=in(out(t(prior,a,p,p),t(r,p,b,p)),normal(f,p));
                    if(std::abs(d)>std::abs(best)) best=d;
                }
                if(best==0) throw Unsupported("undetermined face sense in output");
                f.positive=best>0;
            }
        }
        faces.push_back(std::move(f));
    }
    if(faces.empty() || std::find(use.begin(),use.end(),1)!=use.end())
        throw Unsupported("open boundary in operation");
}

Mesh Skin::mesh(bool fine) const{
    Mesh mesh;
    auto& p=mesh.samples;
    p=points;
    auto append=[&](V v){ p.push_back(v); return Id(p.size()-1); };
    auto three=[&](Id a,Id b,Id c){
        if(a!=b && b!=c && a!=c) mesh.triangles.push_back({a,b,c});
    };
    using Row=std::vector<Id>;
    std::vector<Row> rows;
    const int n=fine?96:16;
    for(auto& e:edges){
        Row r={e.a};
        if(!e.kind.empty()) for(int i=1;i<n;++i)
            r.push_back(append(e.track?e.track(double(i)/n):sample_point(p[e.a],p[e.b],e.c,e.kind,double(i)/n)));
        r.push_back(e.b);
        rows.push_back(std::move(r));
    }
    auto row=[&](int k){
        auto r=rows[std::abs(k)-1];
        if(k<0) std::reverse(r.begin(),r.end());
        return r;
    };
    auto strip=[&](const Row& a,const Row& b){
        if(a.size()!=b.size()) throw Unsupported("different sample counts");
        for(std::size_t i=1;i<a.size();++i){
            three(a[i-1],a[i],b[i]);
            three(a[i-1],b[i],b[i-1]);
        }
    };
    for(auto& f:faces){
        auto& s=*f.piece;
        auto& l=f.loops.front();
        bool roof=s.type=="roof_cylinder" || s.type=="roof_sphere";
        if(s.type=="plane" || roof){
            int k=0;
            for(int j=1;j<3;++j) if(std::abs(f.n[j])>std::abs(f.n[k])) k=j;
            if(roof) k=2;
            Mesh chart;
            chart.samples.resize(p.size());
            std::vector<std::array<Id,2>> flanks;
            for(auto& loop:f.loops) for(auto e:loop){
                auto r=row(e);
                for(auto j:r) chart.samples[j]={p[j][(k+1)%3],std::copysign(1.,f.n[k])*p[j][(k+2)%3],0};
                for(std::size_t j=1;j<r.size();++j) flanks.push_back({r[j-1],r[j]});
            }
            detail::chart_mesh(chart,flanks);
            if(roof){
                V a=p[row(l[0]).front()],b=a;
                for(auto e:l) for(auto j:row(e)) for(int i=0;i<2;++i){
                    a[i]=std::min(a[i],p[j][i]);
                    b[i]=std::max(b[i],p[j][i]);
                }
                std::vector<V> inner;
                for(int i=0;i<30;++i) for(int j=0;j<30;++j)
                    inner.push_back({a[0]+(b[0]-a[0])*(i+.47)/30,a[1]+(b[1]-a[1])*(j+.53)/30,0});
                freeform::refine_chart(chart,inner);
                double r=ben(s.r);
                for(auto j=p.size();j<chart.samples.size();++j){
                    auto q=chart.samples[j];
                    double x=s.type=="roof_sphere"?q[0]-f.c[0]:0,y=q[1]-f.c[1];
                    q[2]=f.c[2]+std::sqrt(r*r-x*x-y*y);
                    append(q);
                }
            }
            for(auto t:chart.triangles) mesh.triangles.push_back(t);
        } else if(s.type=="sphere"){
            Row a;
            V sum{};
            for(auto e:l){
                auto r=row(e);
                a.insert(a.end(),r.begin(),r.end()-1);
                sum=sum+(p[r.front()]-f.c);
            }
            V pole=unit(sum);
            Id top=append(f.c+pole*ben(s.r));
            a.push_back(a.front());
            auto prior=a;
            for(int i=1;i<=n;++i){
                Row b;
                for(std::size_t j=0;j+1<a.size();++j){
                    auto v=p[a[j]]-f.c;
                    b.push_back(i==n?top:append(f.c+unit(v*(n-i)+pole*(i*ben(s.r)))*ben(s.r)));
                }
                b.push_back(b.front());
                strip(prior,b);
                prior=std::move(b);
            }
        } else if(s.type=="bilinear"){
            // A bilinear face has straight edges. Add a grid inside and connect it with the four edge chords.
            V a=p[row(l[0])[0]],b=p[row(l[1])[0]],c=p[row(l[2])[0]],d=p[row(l[3])[0]];
            std::vector<Row> r(n-1);
            for(int i=1;i<n;++i){
                double v=double(i)/n;
                for(int j=1;j<n;++j){
                    double u=double(j)/n;
                    r[i-1].push_back(append((a*(1-u)+b*u)*(1-v)+(d*(1-u)+c*u)*v));
                }
                if(i>1) strip(r[i-2],r[i-1]);
            }
            for(int k=0;k<4;++k){
                auto flank=row(l[k]);
                Row inner;
                for(int j=0;j<n-1;++j)
                    inner.push_back(k==0?r.front()[j]:k==1?r[j].back():k==2?r.back()[n-2-j]:r[n-2-j].front());
                three(flank[0],flank[1],inner[n/2-1]);
                for(int j=1;j<n-1;++j) three(flank[j>=n/2],inner[j],inner[j-1]);
            }
        } else if(s.type=="roll" || s.type=="spiral" || s.type=="roll_edge"){
            // On every ruling the rolling ball touches both the end face and the cylinder. Sample the short
            // arc.
            auto a=row(l[0]),b=row(-l[2]),left=row(-l[3]),right=row(l[1]);
            auto prior=a;
            for(int i=1;i<=n;++i){
                Row r;
                if(i==n) r=b;
                else {
                    r.push_back(left[i]);
                    for(int j=1;j<n;++j){
                        V c=p[b[j]]-f.n*ben(s.s);
                        if(s.center_points) c=s.center_points(double(j)/n);
                        if(s.type=="spiral") c[2]=p[a[j]][2];
                        r.push_back(append(sample_point(p[a[j]],p[b[j]],c,"arc",double(i)/n)));
                    }
                    r.push_back(right[i]);
                }
                strip(prior,r);
                prior=std::move(r);
            }
        } else if(s.type=="torus"){
            if(l.size()!=3 && l.size()!=4) throw Unsupported("invalid torus strip");
            auto it=std::find_if(l.begin(),l.end(),[&](int k){
                V c=edges[std::abs(k)-1].c;
                return length(transverse(c-f.c,f.n))<ben(s.r)*.5;
            });
            if(it==l.end()) throw Unsupported("no parallel of torus");
            auto k=std::size_t(it-l.begin());
            auto a=row(*it),left=row(-l[(k+l.size()-1)%l.size()]),right=row(l[(k+1)%l.size()]);
            auto prior=a;
            for(int i=1;i<=n;++i){
                Row b;
                if(i==n) b=l.size()==4?row(-l[(k+2)%4]):Row(n+1,left[i]);
                else {
                    auto v=p[left[i]]-f.c;
                    auto c=f.c+f.n*in(v,f.n);
                    double d=length(transverse(v,f.n));
                    b.push_back(left[i]);
                    for(int j=1;j<n;++j) b.push_back(append(c+unit(transverse(p[a[j]]-f.c,f.n))*d));
                    b.push_back(right[i]);
                }
                strip(prior,b);
                prior=std::move(b);
            }
        } else {
            auto it=std::find_if(l.begin(),l.end(),[&](int k){return !edges[std::abs(k)-1].kind.empty();});
            if(it==l.end() || (l.size()!=4 && l.size()!=3)) throw Unsupported("invalid lateral strip");
            auto k=std::size_t(it-l.begin());
            auto a=row(*it);
            strip(a,l.size()==4?row(-l[(k+2)%4]):Row(a.size(),row(l[(k+1)%3]).back()));
        }
    }
    for(auto& v:p) v=v*1000.;
    return mesh;
}
}
