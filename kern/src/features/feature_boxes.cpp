// Boxes with openings, fillets, draft and wall thickness in the loop model.
#include "features/feature_model.h"
#include <set>

namespace wkern::feat {
namespace {
// At an opening the coordinates of that boundary face stay. A positive arc offset adds the normal bundle of
// every selected face, edge pair and three-face corner.
using Pick=std::array<bool,6>;
constexpr Pick everything{true,true,true,true,true,true};
P direction(int f){return axis(f/2)*(f%2?1:-1);}
R level(const P& a,const P& b,int f){return (f%2?b:a)[f/2];}
P angle(const P& a,const P& b,int f,int g,int h){
    P p;
    for(int k:{f,g,h}) p[k/2]=level(a,b,k);
    return p;
}
std::array<int,4> round(int f){
    int u=(f/2+1)%3*2,v=(f/2+2)%3*2;
    if(f%2==0) std::swap(u,v);
    return {v,u+1,v+1,u};
}
Loop rectangle(P a,P b,int f){
    auto r=round(f);
    Loop l;
    for(int i=0;i<4;++i) l.push_back(angle(a,b,f,r[(i+3)%4],r[i]));
    return l;
}
struct Box {
    P a,b;
    R r;
    Pick k;
    Box(P x,P y,Pick pick,R d,bool cut):a(x),b(y),r(cut||d<0?R(0):d),k(pick){
        for(int i=0;i<3;++i){
            if(k[2*i]) a[i]=a[i]-(d-r);
            if(k[2*i+1]) b[i]=b[i]+d-r;
        }
    }
    bool empty()const{
        for(int i=0;i<3;++i) if(b[i]<=a[i]) return true;
        return false;
    }
    R area(int f)const{
        int u=(f/2+1)%3,v=(f/2+2)%3;
        R x=b[u]-a[u],y=b[v]-a[v];
        int i=k[2*u]+k[2*u+1],j=k[2*v]+k[2*v+1];
        return x*y+(x*j+y*i)*r+pi()*r*r*i*j/4;
    }
    void skin(Model& m,int sense,std::vector<Loop> lower={},std::vector<Loop> upper={})const{
        P d=b-a;
        R volume=d[0]*d[1]*d[2];
        auto loop=[&](Loop l,int s){return s*sense>0?l:times(l);};
        for(int f=0;f<6;++f) if(k[f]){
            int u=(f/2+1)%3,v=(f/2+2)%3;
            R a0=d[u]*d[v];
            volume=volume+a0*r;
            if(a0==0) continue;
            auto l=rectangle(a,b,f);
            for(auto& e:l) e.p=e.p+direction(f)*r;
            m.face(loop(l,1),f==4?lower:f==5?upper:std::vector<Loop>{});
            m.area=m.area+a0;
        }
        if(r>0){
            for(int j=0;j<3;++j) if(d[j]>0){
                for(int u:{0,1}) for(int v:{0,1}){
                    int f=(j+1)%3*2+u,g=(j+2)%3*2+v;
                    if(!k[f] || !k[g]) continue;
                    P p=angle(a,b,f,g,j*2),q=p+axis(j)*d[j],s=direction(f)*r,t=direction(g)*r;
                    m.cylinder(loop({arc(p+s,p),p+t,arc(q+t,q),q+s},u==v?1:-1),p,axis(j),r);
                    volume=volume+pi()*r*r*d[j]/4;
                    m.area=m.area+pi()*r*d[j]/2;
                }
            }
            for(int x:{0,1}) for(int y:{2,3}) for(int z:{4,5}) if(k[x]&&k[y]&&k[z]){
                P p=angle(a,b,x,y,z);
                int s=(x+y+z)%2?1:-1;
                m.sphere(loop({arc(p+direction(x)*r,p),arc(p+direction(y)*r,p),arc(p+direction(z)*r,p)},s),p,r);
                volume=volume+pi()*r*r*r/6;
                m.area=m.area+pi()*r*r/2;
            }
        }
        m.volume=m.volume+sense*volume;
    }
    // Follow one connected series of walls on an opening face. With two adjacent openings the loop ends on
    // their intersection line.
    Loop path(int f,int start,int n)const{
        auto row=round(f);
        Loop l;
        for(int i=start;i<start+n;++i){
            int g=row[i%4],h=row[(i+1)%4];
            l.push_back(angle(a,b,f,row[(i+3)%4],g)+direction(g)*r);
            P c=angle(a,b,f,g,h),q=c+direction(g)*r;
            if(!k[h]) l.push_back(q);
            else if(r>0) l.push_back(arc(q,c));
        }
        return l;
    }
    void close(Model& m,const Box& inner)const{
        skin(m,1);
        if(k==everything) m.part=-1;
        inner.skin(m,-1);
        m.part=0;
        for(int f=0;f<6;++f) if(!k[f]){
            auto row=round(f);
            if(std::all_of(row.begin(),row.end(),[&](int i){return k[i];}))
                m.face(path(f,0,4),{times(inner.path(f,0,4))});
            else for(int i=0;i<4;++i) if(k[row[i]] && !k[row[(i+3)%4]]){
                int n=1;
                while(k[row[(i+n)%4]]) ++n;
                auto l=path(f,i,n),g=times(inner.path(f,i,n));
                // times starts in the original start point. For an open path put that point last.
                std::rotate(g.begin(),g.begin()+1,g.end());
                l.insert(l.end(),g.begin(),g.end());
                m.face(l);
            }
            m.area=m.area+area(f)-inner.area(f);
        }
    }
    // Section at the end of a partial fillet. A quarter circle on the edge cylinder connects to two chosen
    // walls.
    void lid(Model& m,int f)const{
        auto row=round(f);
        Loop l;
        for(int i=0;i<4;++i){
            int g=row[i],h=row[(i+1)%4];
            P p=angle(a,b,f,g,h);
            if(k[g] && k[h]){
                l.push_back(arc(p+direction(g)*r,p));
                l.emplace_back(p+direction(h)*r);
            } else l.emplace_back(p+direction(g)*(k[g]?r:R(0))+direction(h)*(k[h]?r:R(0)));
        }
        m.face(l);
        m.area=m.area+area(f);
    }
    void seal(Model& m)const{
        skin(m,1);
        for(int i=0;i<6;++i) if(!k[i]) lid(m,i);
    }
};
Pick choose(const P& a,const P& b,const Op& o){
    Pick k{};
    for(auto& p:o.points){
        int f=-1;
        for(int i=0;i<3;++i){
            if(p[i]>a[i] && p[i]<b[i]) continue;
            if(f!=-1 || (p[i]!=a[i] && p[i]!=b[i])) throw Unsupported("face point outside box face");
            f=i*2+(p[i]==b[i]);
        }
        if(f==-1) throw Unsupported("face point inside box");
        k[f]=true;
    }
    return k;
}
std::vector<std::array<int,2>> edges(P a,P b,const Op& o){
    std::vector<std::array<int,2>> row;
    for(auto& [p,q]:o.edges){
        int j=-1;
        std::array<int,2> pairing{};
        int n=0;
        for(int i=0;i<3;++i){
            if(p[i]==q[i] && (p[i]==a[i] || p[i]==b[i]) && n<2) pairing[n++]=2*i+(p[i]==b[i]);
            else if(j==-1 && std::min(p[i],q[i])==a[i] && std::max(p[i],q[i])==b[i]) j=i;
            else return {};
        }
        if(n!=2) return {};
        if(std::find(row.begin(),row.end(),pairing)==row.end()) row.push_back(pairing);
    }
    return row;
}

// If all edges between the faces involved are chosen, the rolling ball construction is an erosion and growth on
// exactly those faces. This also covers one three-face corner and the three end arcs opposite it.
bool all_edges(const std::vector<std::array<int,2>>& row,Pick& k){
    for(auto& pairing:row) for(int f:pairing) k[f]=true;
    std::size_t n=0;
    for(int f=0;f<6;++f) for(int g=f+1;g<6;++g)
        if(f/2!=g/2 && k[f] && k[g]) ++n;
    return row.size()==n;
}
bool sphere_corners(Model& m,P a,P b,const Op& o){
    auto row=edges(a,b,o);
    Pick k{};
    if(row.size()<3 || !all_edges(row,k)) return false;
    Box kernel(a,b,k,-o.d,true);
    if(k==everything){
        grow_box(m,kernel.a,kernel.b,o.d);
        return true;
    }
    if(kernel.empty()) return false;
    Box(kernel.a,kernel.b,k,o.d,false).seal(m);
    return true;
}

// Projection onto the core of a filleted box. Every exceeded support plane gives one bit. Two bits designate a
// quarter cylinder, three a sphere octant. On a tangent seam the choice is not unique.
struct Projection {
    int support=0,lid=-1;
    R square;
    bool seam=false;
    Projection(const Box& kernel,const P& p){
        for(int f=0;f<6;++f){
            int j=f/2;
            R x=f%2?p[j]-kernel.b[j]:kernel.a[j]-p[j];
            if(x<0) continue;
            if(!kernel.k[f]){
                if(x>0 || lid!=-1) throw Unsupported("face point outside the open box side");
                lid=f;
            } else if(x==0) seam=true;
            else{
                support|=1<<f;
                square=square+x*x;
            }
        }
    }
    int face(R r)const{
        if(lid>=0) return !support || square<r*r ? lid:-1;
        if(!seam && square==r*r)
            for(int f=0;f<6;++f) if(support==(1<<f)) return f;
        return -1;
    }
};
std::set<int> round_faces(Pick k){
    std::set<int> out;
    for(int f=0;f<6;++f) if(k[f])
        for(int g=f+1;g<6;++g) if(k[g] && f/2!=g/2) out.insert((1<<f)|(1<<g));
    for(int x:{0,1}) for(int y:{2,3}) for(int z:{4,5})
        if(k[x] && k[y] && k[z]) out.insert((1<<x)|(1<<y)|(1<<z));
    return out;
}
// Full touch ring on an end face. In the section perpendicular to the outline the profile is a quarter circle,
// also along the corner arcs.
bool cap_chain(const Box& kernel,R r,const Op& ring,const Op& choice){
    if(ring.kind!="fillet" || !ring.course.empty() || ring.edges.empty() ||
       ring.d<=0 || ring.d>=r || choice.kind!="delete_faces") return false;
    int j=0;
    while(j<3 && kernel.k[2*j] && kernel.k[2*j+1]) ++j;
    if(j==3 || kernel.k[2*j] || kernel.k[2*j+1] ||
       std::count(kernel.k.begin(),kernel.k.end(),true)!=4 || kernel.b[j]-kernel.a[j]<=ring.d) return false;
    int f=2*j+(ring.edges.front()[0][j]==kernel.b[j]);
    auto loop=Box(kernel.a,kernel.b,kernel.k,r,false).path(f,0,4);
    if(ring.edges.size()!=loop.size()) return false;
    for(std::size_t i=0;i<loop.size();++i){
        auto& a=loop[i].p;
        auto& b=loop[(i+1)%loop.size()].p;
        auto past=[&](const auto& pairing){
            for(int k=0;k<3;++k)
                if(std::min(a[k],b[k])!=std::min(pairing[0][k],pairing[1][k]) ||
                   std::max(a[k],b[k])!=std::max(pairing[0][k],pairing[1][k])) return false;
            return true;
        };
        if(std::none_of(ring.edges.begin(),ring.edges.end(),past)) return false;
    }
    R d=ring.d,z=level(kernel.a,kernel.b,f);
    std::set<int> seen;
    for(auto& p:choice.points){
        Projection q(kernel,p);
        if(q.lid>=0 || q.seam || !q.support || !seen.insert(q.support).second) return false;
        R u=root(q.square)-(r-d),v=d+(f%2?1:-1)*(p[j]-z);
        if(u<=0 || v<=0 || u*u+v*v!=d*d) return false;
    }
    return seen.size()==loop.size();
}
// A section at z shifts every chosen support line inward by (z-z0) tan(h). Stop exactly at the first width of
// zero. At that height the side faces share one apex or a ridge.
bool draft(Model& m,P a,P b,const Op& o){
    int k=-1;
    for(int j=0;j<3;++j) if(o.direction[j]!=0){
        if(k!=-1) return false;
        k=j;
    }
    auto pick=choose(a,b,o);
    if(k<0 || pick==Pick{} || pick[2*k] || pick[2*k+1]) return false;
    auto r=round(2*k+1);
    const int sense=sign(o.direction[k]);
    const R z0=o.neutral[k];
    R t=o.angle_degrees==0?R(0):abs(o.angle_degrees)==45?R(sign(o.angle_degrees)):tan(pi()*o.angle_degrees/180);
    t=t*sense;
    int x=(k+1)%3,y=(k+2)%3;
    int n=pick[2*x]+pick[2*x+1],q=pick[2*y]+pick[2*y+1];
    R w=b[x]-a[x],h=b[y]-a[y];
    R bound=!n?h/q:!q?w/n:std::min(w/n,h/q);
    auto step=[&](R z){return o.separation && sense*(z-z0)<0 ? R(0):t*(z-z0);};
    R l=a[k],u=b[k],dl=step(l),du=step(u);
    if(dl>=bound && du>=bound) throw Unsupported("draft removes the whole box");
    if(dl>=bound){l=z0+bound/t;dl=bound;}
    if(du>=bound){u=z0+bound/t;du=bound;}
    auto sect=[&](R z,R d){
        P p=a,s=b;
        for(int j:{x,y}){
            if(pick[2*j]) p[j]=p[j]+d;
            if(pick[2*j+1]) s[j]=s[j]-d;
        }
        s[k]=z;
        return rectangle(p,s,2*k+1);
    };
    auto area=[&](R d){return (w-n*d)*(h-q*d);};
    auto band=[&](R z,R e,R d,R f){
        auto p=sect(z,d),s=sect(e,f);
        R height=e-z,slanted=root(height*height+(d-f)*(d-f));
        m.volume=m.volume+height*(area(d)+4*area((d+f)/2)+area(f))/6;
        for(int j=0;j<4;++j){
            int i=(j+1)%4;
            int count=j%2?q:n;
            R wide=j%2?h:w;
            Loop loop{p[j]};
            if(wide>d*count) loop.push_back(p[i]);
            loop.push_back(s[i]);
            if(wide>f*count) loop.push_back(s[j]);
            m.face(loop);
            m.area=m.area+(pick[r[j]]?slanted:height)*(wide-count*(d+f)/2);
        }
    };
    if(o.separation && l<z0 && z0<u){band(l,z0,dl,0);band(z0,u,0,du);}
    else band(l,u,dl,du);
    if(dl<bound) m.face(times(sect(l,dl)));
    if(du<bound) m.face(sect(u,du));
    m.area=m.area+area(dl)+area(du);
    return true;
}

bool flange(Model& m,P a,P b,const Op& o,const Op& v){
    if(v.cut || !o.course.empty()) return false;
    auto row=edges(a,b,o);
    if(row.size()!=1) return false;
    auto [f,g]=row.front();
    int j=3-f/2-g/2;
    R r=o.d;
    for(int h:{f,g}) (h%2?b:a)=(h%2?b:a)-direction(h)*r;
    Pick k{}; k[f]=k[g]=true;
    bool round_face=false;
    Pick face{};
    for(auto& p:v.points){
        if(p[j]<=a[j] || p[j]>=b[j]) return false;
        P c=angle(a,b,f,g,j*2);
        auto u=dot(p-c,direction(f)),w=dot(p-c,direction(g));
        if(u>0 && w>0 && abs(u*u+w*w-r*r)<r*r/500000000) round_face=true;
        else if(u==r && w<0 && w>a[g/2]-b[g/2]) face[f]=true;
        else if(w==r && u<0 && u>a[f/2]-b[f/2]) face[g]=true;
        else return false;
    }
    if(!round_face || face!=k) return false;
    Box outer(a,b,k,r+(v.side=="inside"?R(0):v.d),false);
    Box inner(a,b,k,r-(v.side=="outside"?R(0):v.d),false);
    if(inner.empty()) return false;
    outer.close(m,inner);
    return true;
}
}
void grow_box(Model& m,P a,P b,R r,std::vector<Loop> lower,std::vector<Loop> upper){
    for(int j=0;j<3;++j) if(b[j]<a[j] || r<0) throw Unsupported("fillet leaves no core");
    Box(a,b,everything,r,false).skin(m,1,lower,upper);
}
bool edit_box9(const Ops& ops,Model& m){
    if(ops.size()<2 || ops.size()>4 || ops.front().shape!="box" || ops.front().rotate) return false;
    const auto& edit=ops.back();
    if(edit.points.empty()) return false;
    P a=ops.front().angle,b=a+ops.front().sizes;
    Pick k{};
    R r;
    if(ops.size()>2){
        const auto& o=ops[1];
        if(o.kind!="fillet" || !o.course.empty() || o.d<=0) return false;
        auto row=edges(a,b,o);
        if(row.empty() || row.size()!=o.edges.size() || !all_edges(row,k)) return false;
        r=o.d;
    }
    Box kernel(a,b,k,-r,true);
    if(kernel.empty()) return false;
    if(ops.size()==4){
        if(!cap_chain(kernel,r,ops[2],edit)) return false;
    } else if(edit.kind=="delete_faces"){
        auto over=round_faces(k);
        for(auto& p:edit.points){
            Projection q(kernel,p);
            if(q.lid>=0 || q.seam || q.square!=r*r || !over.erase(q.support)) return false;
        }
        // Let the faces continue at their old level. The remaining surfaces must give exactly all required
        // cylinders and spheres.
        Pick rest{};
        for(int s:over) for(int f=0;f<6;++f) if(s&(1<<f)) rest[f]=true;
        if(round_faces(rest)!=over) return false;
        kernel=Box(a,b,rest,-r,true);
    } else if(edit.kind=="move_faces" || edit.kind=="offset_faces"){
        Pick chosen{};
        for(auto& p:edit.points){
            int f=Projection(kernel,p).face(r);
            if(f<0 || chosen[f]) return false;
            chosen[f]=true;
        }
        // The position of the touch plane and the level of the core change equally. The ball radius and the two
        // touch conditions stay valid.
        for(int f=0;f<6;++f) if(chosen[f]){
            auto& x=(f%2?kernel.b:kernel.a)[f/2];
            x=x+(edit.kind=="move_faces"?edit.shift[f/2]:(f%2?edit.d:-edit.d));
        }
        if(kernel.empty()) return false;
    } else return false;
    Box(kernel.a,kernel.b,kernel.k,r,false).seal(m);
    return true;
}
bool box9(const Ops& ops,Model& m){
    auto& x=ops.front();
    if(x.shape!="box" || x.rotate || ops.size()<2) return false;
    auto& o=ops.back();
    P a=x.angle,b=a+x.sizes;
    if(ops.size()==3 && o.kind=="fillet" && o.course.empty() &&
       ops[1].kind=="subtract" && ops[1].shape=="box" && !ops[1].rotate){
        // A sphere corner of a fully enclosed recess is the complement of the same operation on the inner box.
        P p=ops[1].angle,q=p+ops[1].sizes;
        for(int j=0;j<3;++j) if(p[j]<=a[j] || q[j]>=b[j]) return false;
        if(!sphere_corners(m,p,q,o)) return false;
        for(auto& piece:m.pieces){
            piece.part=-1;
            for(auto& loop:piece.loops) loop=times(std::move(loop));
        }
        m.volume=-m.volume;
        Box(a,b,everything,0,true).skin(m,1);
        return true;
    }
    if(ops.size()==3 && ops[1].kind=="fillet" && o.kind=="thicken") return flange(m,a,b,ops[1],o);
    if(ops.size()!=2) return false;
    if(o.kind=="draft") return draft(m,a,b,o);
    if(o.kind=="fillet" && o.course.empty()) return sphere_corners(m,a,b,o);
    if(o.kind=="offset"){
        Box out(a,b,everything,o.d,o.cut);
        if(out.empty()) throw Unsupported("offset leaves nothing");
        out.skin(m,1);
    } else if(o.kind=="shell" || o.kind=="thicken"){
        Pick k=choose(a,b,o);
        if(o.kind=="shell") for(auto& z:k) z=!z;
        if(k==Pick{}) throw Unsupported("no plate faces");
        Box outer(a,b,k,o.side=="inside"?R(0):o.d,o.cut);
        Box inner(a,b,k,o.side=="outside"?R(0):-o.d,o.cut);
        if(inner.empty() && o.side=="both") throw Unsupported("inner plate past the opposite side");
        if(inner.empty()) Box(a,b,everything,0,true).skin(m,1);
        else {
            // Two opposite plates without a connecting wall each have their own closed outer shell.
            if(std::count(k.begin(),k.end(),true)==2) for(int j=0;j<3;++j) if(k[2*j] && k[2*j+1]){
                auto p=a,q=b;
                p[j]=a[j]-(o.side=="inside"?R(0):o.d);
                q[j]=inner.a[j];
                Box(p,q,everything,0,true).skin(m,1);
                m.part=1;
                p[j]=inner.b[j];
                q[j]=b[j]+(o.side=="inside"?R(0):o.d);
                Box(p,q,everything,0,true).skin(m,1);
                return true;
            }
            outer.close(m,inner);
        }
    } else return false;
    return true;
}
}
