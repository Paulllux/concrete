// The arcs and regions of the envelope of a moving solid. See contact_complex.h.
//
// Nodes: {0, rim, side, level, i}      zero i of g along the rim at a level
//        {1, corner, i, place, 0}      moment i that the velocity of a vertex lies in the tangent plane of a corner; place: where in the loop
//        {2, rim, slab, i, part}       both sides of an edge have g = 0 at once: V runs along the edge
//        {3, vertex, level, place, 0}  a vertex at a level
#include "sweep/contact_complex.h"
#include "sweep/plane_curve.h"
#include "sweep/phase_clock.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
int vertex_at(const Rim& r,double t) {
    if (t==0) return r.a;
    if (t==1) return r.b;
    for (const auto& b:r.breaks) if (b.t==t) return b.vertex;
    throw Unsupported("envelope: no vertex at this place of an edge");
}
// An error with the place where it arose.
template<class F> void located(const std::string& where,const F& f) {
    try { f(); } catch (const Unsupported& e) { throw Unsupported(e.what()+(" ("+where+")")); }
}
std::string name_of(const Rim& r,std::size_t i) { return (r.edge>=0?"edge ":"cut ")+std::to_string(r.edge>=0?r.edge+1:int(i)); }
double sign_area(const std::vector<Xy>& p) {
    double a=0;
    for (std::size_t i=0;i<p.size();++i) { const Xy &q=p[i],&r=p[(i+1)%p.size()]; a+=q[0]*r[1]-q[1]*r[0]; }
    return a;
}
void turn_round(std::vector<ContactLink>& l) {
    std::reverse(l.begin(),l.end());
    for (auto& k:l) std::swap(k.s0,k.s1);
}
}

ContactComplex::ContactComplex(const ContactBody& b,const BodyMotion& m):body(b),motion(m) {
    const PhaseClock clock("complex");
    find_events();
    choose_levels();
    clock("levels");
    make_belts();
    clock("belts");
    make_level_arcs();
    clock("level arcs");
    sheets();
    strips();
    caps();
    clock("regions");
}

std::array<double,3> ContactComplex::on_rim(const Rim& r,int side,double x,const BodyMotion::Moment& m,double lo,double hi) const {
    std::array<double,3> p,dp,n,dn;
    r.p(x,lo,hi,p,dp);
    r.side[r.smooth?0:side].n(x,lo,hi,n,dn);
    const P q{p[0],p[1],p[2]},dq{dp[0],dp[1],dp[2]},N{n[0],n[1],n[2]},dN{dn[0],dn[1],dn[2]};
    const P V=m.speed(q);
    return {dot(N,V),dot(dN,V)+dot(N,cross(m.w,dq)),dot(N,m.change(q))};
}

ContactComplex::OnFace ContactComplex::on_face(int face,const Span& s,Uv q,const BodyMotion::Moment& m) const {
    const auto x=body.faces[std::size_t(face)](q,s);
    const P V=m.speed(x.p);
    return {x.p,dot(x.n,V),dot(x.nu,V)+dot(x.n,cross(m.w,x.u)),dot(x.nv,V)+dot(x.n,cross(m.w,x.v)),dot(x.n,m.change(x.p))};
}

void ContactComplex::find_events() {
    events.resize(body.corners.size());
    threads::for_all(events.size(),[&](std::size_t c) {
        const P n=body.corners[c].n,p=body.vertices[std::size_t(body.corners[c].vertex)];
        events[c]=zeros([&](double t) { const auto m=motion(t); return std::pair{dot(n,m.speed(p)),dot(n,m.change(p))}; },motion.from,motion.until,256);
    });
}

// Slabs in which the body turns by about half a radian, their borders as far as possible from the moments that a vertex is passed:
// a region that is cut off just beyond such a moment is needlessly thin. A body that does not turn gets slabs of equal duration.
void ContactComplex::choose_levels() {
    constexpr int n=512;
    std::vector<double> turned{0},all;
    const double step=(motion.until-motion.from)/n;
    for (int i=0;i<n;++i) turned.push_back(turned.back()+norm(motion(motion.from+(i+.5)*step).w)*step);
    for (const auto& e:events) all.insert(all.end(),e.begin(),e.end());
    std::stable_sort(all.begin(),all.end());
    const int slabs=std::max(4,int(turned.back()/.5)+1);
    if (turned.back()==0) for (std::size_t i=0;i<turned.size();++i) turned[i]=double(i);
    levels.push_back(motion.from);
    for (int k=1;k<slabs;++k) {
        const auto i=std::size_t(std::lower_bound(turned.begin(),turned.end(),turned.back()*k/slabs)-turned.begin());
        const double middle=motion.from+double(i)*step,reach=.2*(motion.until-motion.from)/slabs;
        double best=middle,gap=-1;
        std::vector<double> stop{middle-reach};
        for (double t:all) if (instr::abs(t-middle)<reach) stop.push_back(t);
        stop.push_back(middle+reach);
        for (std::size_t j=0;j+1<stop.size();++j) if (stop[j+1]-stop[j]>gap) { gap=stop[j+1]-stop[j]; best=.5*(stop[j]+stop[j+1]); }
        levels.push_back(best);
    }
    levels.push_back(motion.until);
    for (double t:levels) moments.push_back(motion(t));
}

// The belt of a rim: the zeros of g over (rim parameter, t), cut at the levels.
void ContactComplex::make_belts() {
    belts.resize(body.rims.size());
    struct Made { ContactArc arc; std::vector<Stop> stops; };
    std::vector<std::array<std::vector<Made>,2>> made(body.rims.size());
    threads::for_all(body.rims.size(),[&](std::size_t i) {
        const Rim& r=body.rims[i];
        if (r.pole) return;
        for (int s=0;s<(r.smooth?1:2);++s) {
            Belt& b=belts[i][std::size_t(s)];
            const int need=r.smooth?3:1<<s;
            b.cut.push_back(0);
            for (const auto& k:r.breaks) if ((k.mask&need)==need) b.cut.push_back(k.t);
            b.cut.push_back(1);
            b.arcs.resize(std::size_t(slab_count()));
            b.root.resize(levels.size());
            for (std::size_t k=0;k<levels.size();++k) for (std::size_t p=0;p+1<b.cut.size();++p) {
                const auto z=zeros([&](double x) { const auto g=on_rim(r,s,x,moments[k],b.cut[p],b.cut[p+1]); return std::pair{g[0],g[1]}; },b.cut[p],b.cut[p+1],48);
                b.root[k].insert(b.root[k].end(),z.begin(),z.end());
            }
            const int face=r.side[s].face;
            for (int k=0;k<slab_count();++k) {
                const double t0=levels[std::size_t(k)],t1=levels[std::size_t(k)+1];
                const double speed=std::max(1e-3*body.size/(t1-t0),norm(motion(.5*(t0+t1)).speed(r.place(.5))));
                for (std::size_t p=0;p+1<b.cut.size();++p) {
                    const double lo=b.cut[p],hi=b.cut[p+1];
                    const PlaneFunction f=[&](double x,double y) {
                        const auto g=on_rim(r,s,x/r.length,motion(t0+y/speed),lo,hi);
                        return std::array<double,3>{g[0],g[1]/r.length,g[2]/speed};
                    };
                    std::vector<Xy> node,inward;
                    std::vector<Node> name;
                    auto add=[&](double x,double t,Node n,Xy in) { node.push_back({x*r.length,(t-t0)*speed}); name.push_back(n); inward.push_back(in); };
                    for (int up=0;up<2;++up) {
                        const auto& z=b.root[std::size_t(k+up)];
                        for (std::size_t q=0;q<z.size();++q) if (lo<z[q] && z[q]<hi) add(z[q],up?t1:t0,{0,int(i),s,k+up,int(q)},{0,up?-1.:1.});
                    }
                    for (double x:{lo,hi}) {
                        const int c=body.corner(vertex_at(r,x),face);
                        const auto& e=events[std::size_t(c)];
                        for (std::size_t q=0;q<e.size();++q) if (t0<e[q] && e[q]<t1) add(x,e[q],{1,c,int(q),0,0},{x==lo?1.:-1.,0});
                    }
                    require(node.size()%2==0,"envelope: contact curve of an edge leaves its slab an odd number of times");
                    std::vector<bool> used(node.size(),false);
                    const double step=dmath::hypot((hi-lo)*r.length,(t1-t0)*speed)/24;
                    located(name_of(r,i)+" side "+std::to_string(s)+", face "+std::to_string(face)+", t "+std::to_string(t0)+" to "+std::to_string(t1),[&] {
                    for (std::size_t q=0;q<node.size();++q) if (!used[q]) {
                        std::size_t to=q;
                        const auto line=trace(f,node,q,inward[q],step,to);
                        require(!used[to],"envelope: two contact curves of an edge end in one point");
                        used[q]=used[to]=true;
                        Made m;
                        m.arc.kind=ContactArc::belt;
                        m.arc.rim=int(i); m.arc.side=s; m.arc.level=k;
                        m.arc.q=smooth_arc(f,line,{1/r.length,1/speed},{0,t0});
                        m.stops={{0,name[q]},{1,name[to]}};
                        made[i][std::size_t(s)].push_back(std::move(m));
                    }
                    });
                }
            }
        }
    });
    for (std::size_t i=0;i<made.size();++i) for (std::size_t s=0;s<2;++s) for (auto& m:made[i][s]) {
        belts[i][s].arcs[std::size_t(m.arc.level)].push_back(int(arcs.size()));
        arcs.push_back(std::move(m.arc));
        stops.push_back(std::move(m.stops));
    }
    // Marks: where an arc passes a vertex that is no corner for it, and where the arcs of both sides cross.
    std::vector<std::vector<std::pair<int,Stop>>> marks(body.rims.size());
    threads::for_all(body.rims.size(),[&](std::size_t i) {
        const Rim& r=body.rims[i];
        if (r.pole) return;
        auto crossings=[](const auto& f,double from=0,double to=1) {
            std::vector<double> z;
            double s0=from,f0=f(from);
            for (int j=1;j<=64;++j) {
                const double s1=from+(to-from)*j/64,f1=f(s1);
                if ((f0<0)!=(f1<0)) {
                    double lo=s0,hi=s1;
                    for (int k=0;k<60;++k) { const double m=.5*(lo+hi); ((f(m)<0)==(f0<0)?lo:hi)=m; }
                    z.push_back(.5*(lo+hi));
                }
                s0=s1; f0=f1;
            }
            return z;
        };
        for (int s=0;s<(r.smooth?1:2);++s) for (const auto& list:belts[i][std::size_t(s)].arcs) for (int a:list) {
            const auto& q=arcs[std::size_t(a)].q;
            const auto& cut=belts[i][std::size_t(s)].cut;
            for (const auto& b:r.breaks) {
                if (std::find(cut.begin(),cut.end(),b.t)!=cut.end()) continue;
                const int c=body.corner(b.vertex,r.side[s].face);
                for (double z:crossings([&](double x) { return q(x)[0]-b.t; })) {
                    const double t=q(z)[1];
                    const auto& e=events[std::size_t(c)];
                    require(!e.empty(),"envelope: vertex on an edge passed at no known moment");
                    std::size_t best=0;
                    for (std::size_t j=0;j<e.size();++j) if (instr::abs(e[j]-t)<instr::abs(e[best]-t)) best=j;
                    require(instr::abs(e[best]-t)<1e-6*(motion.until-motion.from),"envelope: vertex on an edge passed at another moment");
                    marks[i].push_back({a,{z,{1,c,int(best),0,0}}});
                }
            }
        }
        if (r.smooth) return;
        for (int k=0;k<slab_count();++k) {
            struct Hit { int arc; double s; Xy at; };
            std::array<std::vector<Hit>,2> hits;
            for (int s=0;s<2;++s) for (int a:belts[i][std::size_t(s)].arcs[std::size_t(k)]) {
                const auto& q=arcs[std::size_t(a)].q;
                const auto other=[&](double x) { const auto p=q(x); return this->on_rim(r,1-s,p[0],this->motion(p[1]))[0]; };
                // In a vertex where the edge fades out both sides have the same normal: there the curves meet and do not cross.
                auto fades=[&](const Node& n) {
                    if (n[0]!=1) return false;
                    const int v=body.corners[std::size_t(n[1])].vertex;
                    return body.corner(v,r.side[0].face)==body.corner(v,r.side[1].face);
                };
                const auto& w=stops[std::size_t(a)];
                const auto found=crossings(other,fades(w.front().node)?1e-4:0,fades(w.back().node)?1-1e-4:1);
                for (double z:found) hits[std::size_t(s)].push_back({a,z,q(z)});
            }
            if (hits[0].size()!=hits[1].size()) {
                std::string w="envelope: contact curves of the two sides of an edge cross unclearly ("+name_of(r,i)+", slab "+std::to_string(k)+")";
                for (int s=0;s<2;++s) for (const auto& h:hits[std::size_t(s)]) w+=" side "+std::to_string(s)+": "+std::to_string(h.at[0])+" "+std::to_string(h.at[1])+" at "+std::to_string(h.s);
                throw Unsupported(w);
            }
            for (std::size_t j=0;j<hits[0].size();++j) {
                auto far=[&](const Hit& h) { return dmath::hypot((h.at[0]-hits[0][j].at[0])*r.length,(h.at[1]-hits[0][j].at[1])*body.size); };
                const auto h=std::min_element(hits[1].begin(),hits[1].end(),[&](const Hit& a,const Hit& b) { return far(a)<far(b); });
                require(far(*h)<1e-3,"envelope: contact curves of the two sides of an edge cross unclearly");
                const Node n{2,int(i),k,int(j),0};
                marks[i].push_back({hits[0][j].arc,{hits[0][j].s,n}});
                marks[i].push_back({h->arc,{h->s,n}});
            }
        }
    });
    for (const auto& list:marks) for (const auto& [a,stop]:list) stops[std::size_t(a)].push_back(stop);
    for (auto& s:stops) std::stable_sort(s.begin(),s.end(),[](const Stop& a,const Stop& b) { return a.s<b.s; });
}

// The contact curves on the panels at the levels.
void ContactComplex::make_level_arcs() {
    level_arcs.assign(body.panels.size(),std::vector<std::vector<LevelArc>>(levels.size()));
    std::vector<std::vector<std::vector<ContactArc>>> made(body.panels.size(),std::vector<std::vector<ContactArc>>(levels.size()));
    threads::for_all(body.panels.size(),[&](std::size_t i) {
        const Panel& p=body.panels[i];
        const FaceSurface& F=body.faces[std::size_t(p.face)];
        for (std::size_t k=0;k<levels.size();++k) {
            const auto& m=moments[k];
            std::vector<Xy> node,inward;
            std::vector<Node> name;
            std::vector<P> exact;
            Xy lo{1e300,1e300},hi{-1e300,-1e300};
            for (const HalfRim& h:p.loop) {
                const Rim& r=body.rims[std::size_t(h.rim)];
                for (int j=0;j<=4;++j) { const auto q=r.side[h.side].uv(h.from+(h.to-h.from)*j/4); for (std::size_t d=0;d<2;++d) { lo[d]=std::min(lo[d],q[d]); hi[d]=std::max(hi[d],q[d]); } }
                if (r.pole) continue;
                const int s=r.smooth?0:h.side;
                const auto& z=belts[std::size_t(h.rim)][std::size_t(s)].root[k];
                for (std::size_t j=0;j<z.size();++j) if (std::min(h.from,h.to)<z[j] && z[j]<std::max(h.from,h.to)) {
                    Xy q,d;
                    r.side[h.side].uv(z[j],q,d);
                    const double w=h.to>h.from?F.flip:-F.flip;
                    node.push_back(q);
                    inward.push_back({-w*d[1],w*d[0]});
                    name.push_back({0,h.rim,s,int(k),int(j)});
                    exact.push_back(r.place(z[j]));
                }
            }
            if (node.empty()) continue;
            require(node.size()%2==0,"envelope: contact curve leaves its face an odd number of times");
            auto add=[&](std::size_t a,std::size_t b,Series<2> q) {
                ContactArc c;
                c.kind=ContactArc::across;
                c.panel=int(i); c.level=int(k);
                c.q=std::move(q);
                for (std::size_t e=0;e<2;++e) c.off[e]=exact[e?b:a]-F.place(c.q(double(e)));
                made[i][k].push_back(std::move(c));
                level_arcs[i][k].push_back({-1,name[a],name[b]});
            };
            if (F.flat()) {
                // g is linear: one straight line, and its part inside lies between the first and second node, the third and fourth, ...
                const auto g=[&](Uv q) { const auto x=F(q,p.span); return std::array<double,2>{dot(x.n,cross(m.w,x.u)),dot(x.n,cross(m.w,x.v))}; }(node[0]);
                std::vector<std::size_t> order(node.size());
                for (std::size_t j=0;j<order.size();++j) order[j]=j;
                std::stable_sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b) {
                    return -g[1]*node[a][0]+g[0]*node[a][1]<-g[1]*node[b][0]+g[0]*node[b][1];
                });
                for (std::size_t j=0;j<order.size();j+=2) {
                    const Xy a=node[order[j]],b=node[order[j+1]];
                    add(order[j],order[j+1],Series<2>::fit([&](double s) { return Xy{a[0]+s*(b[0]-a[0]),a[1]+s*(b[1]-a[1])}; },{0,1},1e-9,1e-9,"envelope: straight contact curve"));
                }
                continue;
            }
            const PlaneFunction f=[&](double u,double v) { const auto x=on_face(p.face,p.span,{u,v},m); return std::array<double,3>{x.g,x.gu,x.gv}; };
            const double step=dmath::hypot(hi[0]-lo[0],hi[1]-lo[1])/24;
            std::vector<bool> used(node.size(),false);
            located("panel "+std::to_string(i)+" of face "+std::to_string(p.face)+", t "+std::to_string(m.t),[&] {
                for (std::size_t q=0;q<node.size();++q) if (!used[q]) {
                    std::size_t to=q;
                    const auto line=trace(f,node,q,inward[q],step,to);
                    require(!used[to],"envelope: two contact curves on a face end in one point");
                    used[q]=used[to]=true;
                    add(q,to,smooth_arc(f,line,{1,1},{0,0}));
                }
            });
        }
    });
    for (std::size_t i=0;i<made.size();++i) for (std::size_t k=0;k<levels.size();++k) for (std::size_t j=0;j<made[i][k].size();++j) {
        level_arcs[i][k][j].arc=int(arcs.size());
        stops.push_back({{0,level_arcs[i][k][j].a},{1,level_arcs[i][k][j].b}});
        arcs.push_back(std::move(made[i][k][j]));
    }
}

int ContactComplex::edge_at(int rim,int level) {
    const auto [it,fresh]=edge_arc.emplace(std::pair{rim,level},int(arcs.size()));
    if (fresh) {
        ContactArc a;
        a.kind=body.rims[std::size_t(rim)].pole?ContactArc::pole:ContactArc::edge;
        a.rim=rim; a.level=level; a.t=levels[std::size_t(level)];
        arcs.push_back(std::move(a));
        stops.push_back({});
    }
    return it->second;
}
int ContactComplex::path_at(int vertex,int slab) {
    const auto [it,fresh]=path_arc.emplace(std::pair{vertex,slab},int(arcs.size()));
    if (fresh) {
        ContactArc a;
        a.kind=ContactArc::path;
        a.vertex=vertex; a.level=slab;
        arcs.push_back(std::move(a));
        stops.push_back({});
    }
    return it->second;
}

// Links with two at every node, as closed loops; stretches of one arc that follow each other become one.
std::vector<std::vector<ContactLink>> ContactComplex::cycles(const std::vector<Link>& links,const char* what) const {
    std::map<Node,std::vector<std::size_t>> at;
    for (std::size_t i=0;i<links.size();++i) { at[links[i].a].push_back(i); at[links[i].b].push_back(i); }
    for (const auto& [n,l]:at) if (l.size()!=2 || l[0]==l[1]) {
        std::string w=what;
        w+=": "+std::to_string(l.size())+" arcs at node";
        for (int x:n) w+=" "+std::to_string(x);
        throw Unsupported(w);
    }
    std::vector<std::vector<ContactLink>> r;
    std::vector<bool> used(links.size(),false);
    for (std::size_t i=0;i<links.size();++i) if (!used[i]) {
        std::vector<ContactLink> loop;
        std::size_t k=i;
        Node n=links[i].a;
        while (!used[k]) {
            used[k]=true;
            const Link& l=links[k];
            const bool ahead=l.a==n;
            ContactLink c=l.l;
            if (!ahead) std::swap(c.s0,c.s1);
            if (!loop.empty() && loop.back().arc==c.arc && loop.back().s1==c.s0) loop.back().s1=c.s1;
            else loop.push_back(c);
            n=ahead?l.b:l.a;
            const auto& two=at.at(n);
            k=two[0]==k?two[1]:two[0];
        }
        if (loop.size()>1 && loop.front().arc==loop.back().arc && loop.back().s1==loop.front().s0) { loop.front().s0=loop.back().s0; loop.pop_back(); }
        r.push_back(std::move(loop));
    }
    return r;
}

void ContactComplex::sheets() {
    std::map<std::pair<int,int>,int> pole_arc;                 // (corner, event)
    for (std::size_t i=0;i<body.panels.size();++i) {
        const Panel& p=body.panels[i];
        const FaceSurface& F=body.faces[std::size_t(p.face)];
        const int size=int(p.loop.size());
        for (int k=0;k<slab_count();++k) {
            const double t0=levels[std::size_t(k)],t1=levels[std::size_t(k)+1];
            std::vector<Link> links;
            for (int j=0;j<size;++j) {
                const HalfRim& h=p.loop[std::size_t(j)];
                const Rim& r=body.rims[std::size_t(h.rim)];
                if (r.pole) {
                    const int c=body.corner(r.a,p.face);
                    const auto& e=events[std::size_t(c)];
                    for (std::size_t q=0;q<e.size();++q) if (t0<e[q] && e[q]<t1) {
                        const auto [it,fresh]=pole_arc.emplace(std::pair{h.rim,int(q)},int(arcs.size()));
                        if (fresh) {
                            ContactArc a;
                            a.kind=ContactArc::pole;
                            a.rim=h.rim; a.level=k; a.t=e[q];
                            arcs.push_back(std::move(a));
                            stops.push_back({});
                        }
                        links.push_back({{it->second,h.from,h.to,double(j)},{1,c,int(q),j,0},{1,c,int(q),(j+1)%size,0}});
                    }
                    continue;
                }
                const double lo=std::min(h.from,h.to),hi=std::max(h.from,h.to);
                for (int a:belts[std::size_t(h.rim)][std::size_t(r.smooth?0:h.side)].arcs[std::size_t(k)]) {
                    const auto& s=stops[std::size_t(a)];
                    const auto& q=arcs[std::size_t(a)].q;
                    for (std::size_t x=0;x+1<s.size();++x) {
                        const double m=q(.5*(s[x].s+s[x+1].s))[0];
                        if (m<lo || m>hi) continue;
                        // A vertex in the middle of this half rim keeps place -1: the loop passes it without a corner.
                        auto place=[&](const Stop& w) {
                            Node n=w.node;
                            if (n[0]!=1) return n;
                            const double y=q(w.s)[0],from=instr::abs(y-h.from),to=instr::abs(y-h.to);
                            n[3]=std::min(from,to)*r.length>1e-4?-1-j:from<to?j:(j+1)%size;
                            return n;
                        };
                        links.push_back({{a,s[x].s,s[x+1].s,double(j)},place(s[x]),place(s[x+1])});
                    }
                }
            }
            for (int up=0;up<2;++up) for (const auto& a:level_arcs[i][std::size_t(k+up)]) links.push_back({{a.arc,0,1},a.a,a.b});
            for (auto& loop:cycles(links,"envelope: sheet of a face does not close")) {
                // The direction: the clearest place on an edge of the panel decides. There the inside of the panel is known, and the
                // region must lie on the left seen along Z = -flip grad g.
                double best=0;
                for (const ContactLink& l:loop) {
                    const ContactArc& a=arcs[std::size_t(l.arc)];
                    if (a.kind!=ContactArc::belt) continue;
                    const Rim& r=body.rims[std::size_t(a.rim)];
                    for (int w=1;w<4;++w) {
                        const double s=l.s0+(l.s1-l.s0)*w/4;
                        std::array<double,2> x,dx;
                        a.q(s,x,dx);
                        if (l.s1<l.s0) for (double& y:dx) y=-y;
                        const HalfRim* h=&p.loop[std::size_t(l.place)];
                        Uv uv,duv;
                        r.side[h->side].uv(x[0],uv,duv);
                        const auto m=motion(x[1]);
                        const auto c=on_face(p.face,p.span,uv,m);
                        const double scale=norm(m.speed(c.p));
                        const P G{c.gu,c.gv,c.gt/scale};
                        const P d{duv[0]*dx[0],duv[1]*dx[0],dx[1]*scale};
                        const double side=h->to>h->from?F.flip:-F.flip;
                        const P in{-side*duv[1],side*duv[0],0};
                        const P left=cross(G*(-F.flip),d);
                        const double clear=dot(left,in)/std::max(norm(left)*norm(in),1e-300);
                        if (instr::abs(clear)>instr::abs(best)) best=clear;
                    }
                }
                require(instr::abs(best)>1e-6,"envelope: sheet of a face without a direction");
                if (best<0) turn_round(loop);
                regions.push_back({ContactRegion::sheet,int(i),-1,k,std::move(loop)});
            }
        }
    }
}

void ContactComplex::strips() {
    for (std::size_t i=0;i<body.rims.size();++i) {
        const Rim& r=body.rims[i];
        if (r.pole || r.smooth) continue;
        std::vector<double> cut{0};
        for (const auto& b:r.breaks) cut.push_back(b.t);
        cut.push_back(1);
        auto product=[&](double x,const BodyMotion::Moment& m) { return on_rim(r,0,x,m)[0]*on_rim(r,1,x,m)[0]; };
        for (int k=0;k<slab_count();++k) for (std::size_t c=0;c+1<cut.size();++c) {
            const double lo=cut[c],hi=cut[c+1],t0=levels[std::size_t(k)],t1=levels[std::size_t(k)+1];
            std::vector<Link> links;
            for (int up=0;up<2;++up) {
                const int level=k+up;
                std::vector<std::pair<double,Node>> x{{lo,{3,vertex_at(r,lo),level,int(c),0}}};
                for (int s=0;s<2;++s) {
                    const auto& z=belts[i][std::size_t(s)].root[std::size_t(level)];
                    for (std::size_t j=0;j<z.size();++j) if (lo<z[j] && z[j]<hi) x.push_back({z[j],{0,int(i),s,level,int(j)}});
                }
                x.push_back({hi,{3,vertex_at(r,hi),level,int(c)+1,0}});
                std::stable_sort(x.begin(),x.end(),[](const auto& a,const auto& b) { return a.first<b.first; });
                for (std::size_t j=0;j+1<x.size();++j)
                    if (product(.5*(x[j].first+x[j+1].first),moments[std::size_t(level)])<0)
                        links.push_back({{edge_at(int(i),level),x[j].first,x[j+1].first},x[j].second,x[j+1].second});
            }
            for (int end=0;end<2;++end) {
                const double at=end?hi:lo;
                const int v=vertex_at(r,at),place=int(c)+end;
                std::vector<std::pair<double,Node>> x{{0,{3,v,k,place,0}}};
                P n[2];
                for (int s=0;s<2;++s) {
                    const int a=body.corner(v,r.side[s].face);
                    n[s]=body.corners[std::size_t(a)].n;
                    const auto& e=events[std::size_t(a)];
                    for (std::size_t j=0;j<e.size();++j) if (t0<e[j] && e[j]<t1) x.push_back({(e[j]-t0)/(t1-t0),{1,a,int(j),place,0}});
                }
                x.push_back({1,{3,v,k+1,place,0}});
                std::stable_sort(x.begin(),x.end(),[](const auto& a,const auto& b) { return a.first<b.first; });
                const P q=body.vertices[std::size_t(v)];
                for (std::size_t j=0;j+1<x.size();++j) {
                    const P V=motion(t0+.5*(x[j].first+x[j+1].first)*(t1-t0)).speed(q);
                    if (dot(n[0],V)*dot(n[1],V)<0) links.push_back({{path_at(v,k),x[j].first,x[j+1].first,at},x[j].second,x[j+1].second});
                }
            }
            for (int s=0;s<2;++s) for (int a:belts[i][std::size_t(s)].arcs[std::size_t(k)]) {
                const auto& w=stops[std::size_t(a)];
                const auto& q=arcs[std::size_t(a)].q;
                for (std::size_t j=0;j+1<w.size();++j) {
                    const auto middle=q(.5*(w[j].s+w[j+1].s));
                    if (middle[0]<lo || middle[0]>hi) continue;
                    // Where V runs along the edge two parts of the strip touch in a point: one with g of side 0 positive, one negative.
                    const double other=on_rim(r,1-s,middle[0],motion(middle[1]))[0];
                    const int part=(s==0?other<0:other>0)?0:1;
                    auto place=[&](const Stop& y) {
                        Node n=y.node;
                        if (n[0]==2) n[4]=part;
                        if (n[0]==1) { const double z=q(y.s)[0]; n[3]=int(c)+(instr::abs(z-lo)<instr::abs(z-hi)?0:1); }
                        return n;
                    };
                    links.push_back({{a,w[j].s,w[j+1].s},place(w[j]),place(w[j+1])});
                }
            }
            for (auto& loop:cycles(links,"envelope: strip of an edge does not close")) {
                // Counterclockwise in (rim parameter, t) where g of side 0 is positive, clockwise where it is negative.
                std::vector<Xy> outline;
                double sign=0;
                for (const ContactLink& l:loop) {
                    const ContactArc& a=arcs[std::size_t(l.arc)];
                    auto at=[&](double s) -> Xy {
                        if (a.kind==ContactArc::belt) return a.q(s);
                        if (a.kind==ContactArc::edge) return {s,levels[std::size_t(a.level)]};
                        return {l.place,t0+s*(t1-t0)};
                    };
                    for (int j=0;j<16;++j) outline.push_back(at(l.s0+(l.s1-l.s0)*j/16));
                    const Xy m=at(.5*(l.s0+l.s1));
                    const auto moment=motion(m[1]);
                    const double here=a.kind==ContactArc::belt && a.side==0?-on_rim(r,1,m[0],moment)[0]:on_rim(r,0,m[0],moment)[0];
                    if (instr::abs(here)>instr::abs(sign)) sign=here;
                }
                if ((sign_area(outline)>0)!=(sign>0)) turn_round(loop);
                regions.push_back({ContactRegion::strip,-1,int(i),k,std::move(loop)});
            }
        }
    }
}

void ContactComplex::caps() {
    // 0: start of the motion, 1: its end, 2: the covered rest of the start.
    for (int part=0;part<3;++part) for (std::size_t i=0;i<body.panels.size();++i) {
        const bool end=part==1,positive=part>0;
        const Panel& p=body.panels[i];
        const FaceSurface& F=body.faces[std::size_t(p.face)];
        const int size=int(p.loop.size()),level=end?slab_count():0;
        const auto& m=moments[std::size_t(level)];
        std::vector<Link> links;
        for (int j=0;j<size;++j) {
            const HalfRim& h=p.loop[std::size_t(j)];
            const Rim& r=body.rims[std::size_t(h.rim)];
            const int s=r.smooth?0:h.side;
            std::vector<std::pair<double,Node>> x{{h.from,{3,0,level,j,0}}};
            if (!r.pole) {
                const auto& z=belts[std::size_t(h.rim)][std::size_t(s)].root[std::size_t(level)];
                for (std::size_t q=0;q<z.size();++q) if (std::min(h.from,h.to)<z[q] && z[q]<std::max(h.from,h.to)) x.push_back({z[q],{0,h.rim,s,level,int(q)}});
            }
            x.push_back({h.to,{3,0,level,(j+1)%size,0}});
            std::stable_sort(x.begin(),x.end(),[&](const auto& a,const auto& b) { return h.to>h.from?a.first<b.first:a.first>b.first; });
            for (std::size_t q=0;q+1<x.size();++q) {
                const double g=on_rim(r,s,.5*(x[q].first+x[q+1].first),m)[0];
                if (positive?g>0:g<0) links.push_back({{edge_at(h.rim,level),x[q].first,x[q+1].first,double(j)},x[q].second,x[q+1].second});
            }
        }
        for (const auto& a:level_arcs[i][std::size_t(level)]) links.push_back({{a.arc,0,1},a.a,a.b});
        for (auto& loop:cycles(links,"envelope: cap on a face does not close")) {
            std::vector<Xy> outline;
            for (const ContactLink& l:loop) {
                const ContactArc& a=arcs[std::size_t(l.arc)];
                for (int j=0;j<16;++j) {
                    const double s=l.s0+(l.s1-l.s0)*j/16;
                    if (a.kind==ContactArc::across) { outline.push_back(a.q(s)); continue; }
                    outline.push_back(body.rims[std::size_t(a.rim)].side[p.loop[std::size_t(l.place)].side].uv(s));
                }
            }
            if ((sign_area(outline)>0)!=(F.flip>0)) turn_round(loop);
            (part==2?covered:regions).push_back({end?ContactRegion::last:ContactRegion::first,int(i),-1,level,std::move(loop)});
        }
    }
}

ContactComplex::Check ContactComplex::check() const {
    Check c;
    std::vector<std::vector<ContactLink>> use(arcs.size());
    for (const auto& r:regions) for (const auto& l:r.loop) use[std::size_t(l.arc)].push_back(l);
    static const char* const names[]={"belt","across","edge","path","pole"};
    for (std::size_t i=0;i<arcs.size();++i) {
        if (arcs[i].kind==ContactArc::pole || use[i].empty()) continue;
        ++c.arcs;
        std::vector<double> s;
        for (const auto& l:use[i]) { s.push_back(l.s0); s.push_back(l.s1); }
        std::stable_sort(s.begin(),s.end());
        s.erase(std::unique(s.begin(),s.end()),s.end());
        for (std::size_t j=0;j+1<s.size();++j) {
            int ahead=0,back=0;
            for (const auto& l:use[i]) if (std::min(l.s0,l.s1)<=s[j] && s[j+1]<=std::max(l.s0,l.s1)) ++(l.s1>l.s0?ahead:back);
            if (ahead+back==0) continue;
            ++c.uses;
            const bool open=ahead+back!=2,wrong=!open && ahead!=back;
            c.open+=open; c.wrong_way+=wrong;
            if ((open || wrong) && c.first.empty())
                c.first=std::string(names[arcs[i].kind])+" rim "+std::to_string(arcs[i].rim)+" side "+std::to_string(arcs[i].side)+" panel "+std::to_string(arcs[i].panel)+" vertex "+std::to_string(arcs[i].vertex)+" level "+std::to_string(arcs[i].level)+": "+std::to_string(ahead)+" ahead, "+std::to_string(back)+" back";
        }
    }
    return c;
}
}
