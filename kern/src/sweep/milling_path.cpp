// Milling along a path: grooves, milling programs and contact lines of the tool.
#include "sweep/sweep_body.h"
#include <algorithm>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
constexpr V3 Z{0,0,1};

struct Frame {
    V3 p,x;
    double k;
    V3 y() const {return cross(Z,x);}
    V3 op(V3 q) const {return p+q[0]*x+q[1]*y()+q[2]*Z;}
};
using Track=std::function<Frame(double)>;
struct Segment {
    Track orientation;
    std::string type;
    V3 center{};
};

Frame frame(V3 p,V3 v,V3 a) {
    double l=norm(v);
    if(!(l>1e-10) || instr::abs(v[2])>1e-12*l) refuse("path with a standstill or a tangent that is not horizontal");
    return {p,unit(v),cross(v,a)[2]/(l*l*l)};
}

Track bezier(const Json& j) {
    if(j.size()!=4) refuse("only cubic Bezier arcs");
    V3 p=j[0].v3(),q=j[1].v3(),r=j[2].v3(),s=j[3].v3();
    return [=](double t) {
        double u=1-t;
        return frame(u*u*u*p+3*t*u*u*q+3*t*t*u*r+t*t*t*s,
                    3*u*u*(q-p)+6*t*u*(r-q)+3*t*t*(s-r),
                    6*u*(p-2*q+r)+6*t*(q-2*r+s));
    };
}

Segment arc(V3 p,V3 c,V3 axis,double a,double b,V3 d={}) {
    if(norm(unit(axis)-Z)>1e-12 || a==b) refuse("planar path requires a vertical rotation axis and an angle");
    c[2]=p[2];
    V3 x=p-c,y=cross(Z,x);
    return {[=](double t) {
        double h=a+t*(b-a);
        V3 e=on_circle(h,x,y);
        return frame(c+e+t*d,d+(b-a)*cross(Z,e),-((b-a)*(b-a))*e);
    },norm(d)>0?"free":"arc",c};
}

std::vector<Segment> path(const Json& j,V3 p) {
    if(is_kind(j,"bezier_tangent")) return {{bezier(j[1]),"free"}};
    if(is_kind(j,"simultaneous") && is_kind(j[1],"rotate") && is_kind(j[2],"translate"))
        return {arc(p,j[1][1][0].v3(),j[1][1][1].v3(),0,j[1][2].num()*PI/180,j[2][1].v3())};
    if(is_kind(j,"rotate")) {
        auto b=read_motion(j);
        return {arc(p,b.p,b.axis,b.from,b.until)};
    }
    if(!is_kind(j,"path") || j.size()<3) refuse("unknown path motion");
    p=j[1].v3();
    std::vector<Segment> out;
    for(size_t i=2;i<j.size();++i) {
        auto& m=j[i];
        if(is_kind(m,"translate")) {
            auto d=m[1].v3();
            out.push_back({[=](double t){return frame(p+t*d,d,{});},"line"});
        } else if(is_kind(m,"rotate"))
            out.push_back(arc(p,m[1][0].v3(),m[1][1].v3(),0,m[2].num()*PI/180));
        else refuse("unknown segment of a path");
        p=out.back().orientation(1).p;
    }
    return out;
}

void block(Shell& s,Box b,Loop opening) {
    auto h=b.angles();
    for(int k=0;k<3;++k) for(int z=0;z<2;++z) {
        int a=z<<k,i=1<<((k+1)%3),j=1<<((k+2)%3);
        if(!z) std::swap(i,j);
        auto l=poly({h[a],h[a|i],h[a|i|j],h[a|j]});
        if(k==2 && z) s.face(l,{around(opening)});
        else s.face(l);
    }
}

// At every horizontal level the section of the tool is a disk. The contact lines are the parallels left and right of
// the track. For a straight line or circular arc their envelopes are elementary too.
struct Side {
    std::function<V3(double,double)> bound; // parameter along the boundary, radius
    std::string type;
    V3 c{},axis{};
    double R=0;
    Surface surface(double kernel,double r,bool straight) const {
        if(type=="free") return {};
        if(type=="line") return straight?flat():cylinder(bound(0,kernel),axis,r);
        double large=norm(bound(0,kernel)-c);
        if(straight) return cylinder(c,Z,large);
        if(large<1e-11) return sphere(c,r);
        return torus(c,Z,large,r);
    }
};
std::vector<Side> contour(const std::vector<Segment>& path,bool closed=false) {
    std::vector<Side> out;
    for(int flank:{1,-1}) {
        for(size_t i=0;i<path.size();++i) {
            Segment b=path[flank>0?i:path.size()-1-i];
            out.push_back({[=](double t,double r) {
                Frame f=b.orientation(flank>0?t:1-t);
                return f.p-flank*r*f.y();
            },b.type,b.center,b.orientation(0).x});
        }
        if(closed) continue;
        Frame f=flank>0?path.back().orientation(1):path.front().orientation(0);
        out.push_back({[=](double t,double r){return f.p+flank*r*(dmath::sin(PI*t)*f.x-dmath::cos(PI*t)*f.y());},
                       "cap",f.p});
    }
    return out;
}

// A closed path joins with the same tangent, and two pieces more than half a cutter circumference apart along the path
// stay more than two cutter radii from each other: the band around the path does not overlap itself, not at a distance
// either (measured at the test points).
void closure(const std::vector<Frame>& test,double R) {
    const V3 a=test.front().p,b=test.back().p;
    if(norm(b-a)>1e-9*(1+norm(a)) || norm(test.front().x-test.back().x)>1e-10)
        refuse("closed path does not join with the same tangent");
    std::vector<double> s{0};
    for(size_t i=1;i<test.size();++i) s.push_back(s.back()+norm(test[i].p-test[i-1].p));
    const double L=s.back();
    for(size_t i=0;i<test.size();++i) for(size_t j=i+1;j<test.size();++j) {
        double d=s[j]-s[i];
        if(std::min(d,L-d)>=PI*R && norm(test[i].p-test[j].p)<=2*R*(1+1e-3))
            refuse("closed path comes within two cutter radii of itself");
    }
}

void trace(Shell& s,const std::vector<Segment>& path,double R,double r,double z,bool freeform,const Box& b,
           bool closed=false) {
    const double kernel=R-r;
    if(!(R>=r && r>0 && z<=0) || (!freeform && z-r<=b.lo[2])) refuse("path cuts through the floor or lies above the block");
    std::vector<Frame> test;
    for(auto& segment:path) {
        if(!test.empty() && norm(test.back().x-segment.orientation(0).x)>1e-10)
            refuse("transition in the path is not tangent");
        for(int i=0;i<=128;++i) {
            auto f=segment.orientation(i/128.);
            if(!(R*instr::abs(f.k)<1)) refuse("self-intersection on a folded parallel curve of the path");
            if(!closed) for(auto& g:test) if(dot(f.x,g.x)<-1e-12)
                refuse("overlap between distant pieces of the path not excluded");
            test.push_back(f);
            if(!freeform) {
                if(instr::abs(f.p[2]-b.hi[2])>1e-12) refuse("path does not lie on the top face");
                for(int k:{0,1}) if(f.p[k]-R<=b.lo[k] || f.p[k]+R>=b.hi[k])
                    refuse("path too close to the edge of the block");
            }
        }
    }
    if(closed) closure(test,R);
    Loop opening,floor;
    // For a closed path: the boundaries right (side 1, forward) and left (side -1, backward) separately.
    std::array<Loop,2> edge,floor_slab;
    auto sides=contour(path,closed);
    for(size_t i=0;i<sides.size();++i) {
        auto a=sides[i];
        const int k=i<path.size()?0:1;
        auto round=[=](double u,double v) {
            double h=(v-1)*PI/2;
            return a.bound(u,kernel+r*dmath::cos(h))+(z+r*dmath::sin(h))*Z;
        };
        auto d=a.surface(kernel,r,false);
        d.c=d.c+z*Z;
        s.piece(round,d,!freeform);
        if(freeform) {
            s.piece([=](double u,double v){return a.bound(u,r*dmath::cos(PI*v/2))+r*dmath::sin(PI*v/2)*Z;},d);
        } else {
            if(kernel>0) (closed?floor_slab[k]:floor).push_back([=](double u){return round(u,0);});
            if(z<0) s.piece([=](double u,double v){return a.bound(u,R)+(1-v)*z*Z;},a.surface(R,r,true),true);
            (closed?edge[k]:opening).push_back([=](double t){return a.bound(t,R);});
        }
    }
    if(!freeform && closed) {
        // The outer boundary runs counter-clockwise (seen from above). The workpiece gets a hole, the island inside
        // the groove its own top face, the floor is a ring.
        double area=0;
        for(auto& f:edge[0]) for(int i=0;i<64;++i) {
            V3 p=f(i/64.),q=f((i+1)/64.);
            area+=p[0]*q[1]-q[0]*p[1];
        }
        const int outer=area>0?0:1;
        if(kernel>0) s.face(floor_slab[outer],{floor_slab[1-outer]});
        s.face(around(edge[1-outer]));
        block(s,b,edge[outer]);
        return;
    }
    if(!freeform) {
        if(!floor.empty()) s.face(floor);
        block(s,b,opening);
    }
}

// A cutter with its axis leaning forward in the tangent plane. In the moving frame the velocity per arc length is
// (1-k*y,k*x,0). On the lateral n.v=0 determines the azimuth, on the fillet the angle of the profile arc.
void leaning_forward(Shell& s,Track path,const Box& b,V3 p,V3 q,double R,double r) {
    auto axis=unit(q-p);
    double c=axis[2],d=axis[0],foot=R-r,z=p[2];
    if(!(c>0 && d>0 && instr::abs(axis[1])<1e-12 && foot>0 && r>0 && norm(q-p)>r &&
         z+d*foot<0 && z+c*r+d*R>0 && q[2]>d*R && b.lo[2]<z-d*foot-r*(1-c)))
        refuse("tilted cutter: end face or section of the fillet lies outside the range");
    auto rad=[=](double a){return V3{c*dmath::cos(a),dmath::sin(a),-d*dmath::cos(a)};};
    auto lateral=[=](double a,double v){return p+v*axis+R*rad(a);};
    auto round=[=](double a,double h){return p+(r*(1-dmath::sin(h)))*axis+(foot+r*dmath::cos(h))*rad(a);};
    auto touch=[=](double k,double a){
        return dmath::atan2(c*dmath::cos(a)+k*d*r*dmath::sin(a),d*(1-k*foot*dmath::sin(a)));
    };
    double bound=dmath::acos((z+c*r)/(d*R));
    auto cutoff=[=](double a) {
        double x=d*dmath::cos(a);
        return dmath::asin((z+c*r-foot*x)/(r*dmath::hypot(c,x)))-dmath::atan(x/c);
    };
    auto top=[=](double a){return (d*R*dmath::cos(a)-z)/c;};
    auto angle=[=](double k,double u,int flank) {
        double l=0,h=bound;
        for(int i=0;i<52;++i) {
            double m=(l+h)/2;
            if(m<PI/2+flank*dmath::atan(k*d*(r+u*(top(m)-r))/c)) l=m; else h=m;
        }
        return flank*(l+h)/2;
    };
    auto interval=[=](double k,int flank,double v) {
        return V2{flank<0?-bound:angle(k,v,flank?1:-1),flank>0?bound:angle(k,v,flank?-1:1)};
    };
    auto roll=[=](double t,double u) {
        auto f=path(t);
        auto h=interval(f.k,0,0);
        double a=h[0]+u*(h[1]-h[0]);
        return f.op(round(a,touch(f.k,a)));
    };
    // The three contact arcs must start entirely below the top face. Exclude a double passage of the cutter by
    // limiting the local curvature and requiring a monotone track.
    double X=(R+d*std::max(d*foot+r*(1-c),-z))/c;
    for(int i=0;i<=128;++i) {
        auto f=path(i/128.);
        double k=instr::abs(f.k);
        if(f.x[0]<-1e-12 || f.x[1]<-1e-12 || k*instr::sqrt(2.)*X>=1 ||
           k*d*d*R>=c*c || z+c*r+k*d*d*R*r/c>=0 || f.p[2]!=b.hi[2])
            refuse("tilted cutter: possible multiple passage or contact above the section");
        for(int j:{0,1}) if(f.p[j]-X<=b.lo[j] || f.p[j]+X>=b.hi[j])
            refuse("tilted cutter: side edge of the plate within reach");
    }
    s.piece(roll);
    Loop hole(6),floor;
    for(int flank:{-1,1}) {
        auto wall=[=](double t,double u) {
            auto f=path(t);
            double a=angle(f.k,u,flank);
            return f.op(lateral(a,r+u*(top(a)-r)));
        };
        s.piece(wall,{},flank<0);
        hole[flank<0?0:2]=[=](double t){return wall(flank<0?t:1-t,1);};
    }
    for(bool begin:{true,false}) {
        auto f=path(begin?0:1);
        V3 n=d*f.x+c*Z;
        auto tor=torus(f.op(p+r*axis),n,foot,r);
        for(int flank:{-1,0,1}) {
            if(!begin && flank) continue;
            auto arc_face=[=](double u,double v) {
                auto h=interval(f.k,flank,0);
                double a=h[0]+u*(h[1]-h[0]),x=flank?0:touch(f.k,a);
                return f.op(round(a,begin?x+v*(PI/2-x):v*x));
            };
            s.piece(arc_face,tor);
            if(begin) floor.push_back([=](double u){return arc_face(u,1);});
            if(begin==(flank!=0)) {
                auto side_ix=[=](double u,double v) {
                    auto h=interval(f.k,flank,v);
                    double a=h[0]+u*(h[1]-h[0]);
                    return f.op(lateral(a,r+v*(top(a)-r)));
                };
                s.piece(side_ix,cylinder(f.op(p),n,R),true);
                hole[flank==0?1:flank>0?3:5]=[=](double u){return side_ix(u,1);};
            }
        }
        if(begin) {
            auto spine=[=](double u,double v) {
                double a=bound+u*(2*PI-2*bound),x=cutoff(a);
                return f.op(round(a,x+v*(PI/2-x)));
            };
            s.piece(spine,tor);
            floor.push_back([=](double u){return spine(u,1);});
            hole[4]=[=](double u){return spine(u,0);};
            s.face(floor);
        }
    }
    block(s,b,hole);
}
}

// A milling program as path: rounds at fixed height along the same path, connected by vertical plunges at a point of
// that path. An upright cylinder with root fillet does not get narrower upward. So what a higher round or a plunge
// down to at most the deepest round removes lies inside the trace of that deepest round, as long as the cutter reaches
// above the workpiece there: the program removes exactly what the deepest round removes. Without plunges: only a
// closed round (otherwise unchanged).
static bool mill_program(const Json& j,double top,double length,std::vector<Segment>& rounded,double& height,
                           bool& closed) {
    if(!is_kind(j,"path") || j.size()<3) return false;
    auto vertical=[](const Json& m){
        if(!is_kind(m,"translate")) return false;
        V3 d=m[1].v3();
        return d[0]==0 && d[1]==0 && d[2]!=0;
    };
    auto face=[](const Json& m){return is_kind(m,"rotate") || (is_kind(m,"translate") && m[1].v3()[2]==0);};
    bool dive=false;
    for(size_t i=2;i<j.size();++i) {
        dive=dive || vertical(j[i]);
        if(!vertical(j[i]) && !face(j[i])) {
            if(dive) refuse(is_kind(j[i],"translate")?
                "milling program with slanted translations: the union of overlapping slanted tracks "
                "(intersection curves between their slanted cylinders and spheres) is missing":
                "milling program: only planar rounds and vertical plunges");
            return false;
        }
    }
    struct Rounded {V3 begin,end; std::vector<size_t> pieces; std::vector<Segment> path;};
    std::vector<Rounded> rounds;
    std::vector<std::pair<V3,V3>> dives;
    V3 p=j[1].v3();
    bool created=true;
    for(size_t i=2;i<j.size();++i) {
        auto& m=j[i];
        if(vertical(m)) {
            dives.push_back({p,p+m[1].v3()});
            p=p+m[1].v3();
            created=true;
            continue;
        }
        if(created) rounds.push_back({p,p,{},{}});
        created=false;
        auto& r=rounds.back();
        if(is_kind(m,"translate")) {
            V3 d=m[1].v3(),a=p;
            r.path.push_back({[=](double t){return frame(a+t*d,d,{});},"line"});
        } else r.path.push_back(arc(p,m[1][0].v3(),m[1][1].v3(),0,m[2].num()*PI/180));
        r.pieces.push_back(i);
        p=r.path.back().orientation(1).p;
        r.end=p;
    }
    if(rounds.empty()) refuse("milling program without a round");
    const auto& first=rounds.front();
    const double tol=1e-9*(1+norm(first.begin));
    auto face_off=[&](V3 a,V3 b){return dmath::hypot(a[0]-b[0],a[1]-b[1]);};
    closed=face_off(first.end,first.begin)<=tol;
    if(!dive && !closed) return false;
    size_t deepest=0;
    for(size_t k=0;k<rounds.size();++k) {
        auto& r=rounds[k];
        bool equal=r.pieces.size()==first.pieces.size() && face_off(r.begin,first.begin)<=tol;
        for(size_t i=0;equal && i<r.pieces.size();++i) {
            auto& x=j[r.pieces[i]];
            auto& y=j[first.pieces[i]];
            if(is_kind(x,"translate")) equal=is_kind(y,"translate") && x[1].v3()==y[1].v3();
            else equal=is_kind(y,"rotate") && x[2].num()==y[2].num() &&
                        face_off(x[1][0].v3(),y[1][0].v3())==0 && x[1][1].v3()==y[1][1].v3();
        }
        if(!equal) refuse("milling program: rounds along different paths");
        if(r.begin[2]<rounds[deepest].begin[2]) deepest=k;
    }
    height=rounds[deepest].begin[2];
    for(auto& d:dives) {
        bool on_path=false;
        for(auto& r:rounds) on_path=on_path || face_off(d.first,r.begin)<=tol || face_off(d.first,r.end)<=tol;
        if(!on_path || std::min(d.first[2],d.second[2])<height-tol)
            refuse("milling program: plunge outside the path or deeper than the deepest round");
    }
    if(!(height+length>top)) refuse("milling program: cutter does not reach above the workpiece in the deepest round");
    rounded.clear();
    for(auto& g:rounds[deepest].path) {
        auto f=g.orientation;
        V3 c=g.center;
        c[2]=top;
        rounded.push_back({[=](double t){Frame q=f(t); q.p[2]=top; return q;},g.type,c});
    }
    return true;
}

void wheel_path(Shell&,const Json&);

void along_path(Shell& s,const Json& o) {
    auto& j=*o.field("tool");
    auto& m=*o.field("motion");
    auto work=o.field("workpiece");
    Box b;
    if(work) {
        if(!is_kind(*work,"cuboid") || work->size()!=3) refuse("planar path requires a horizontal box");
        b=read_box(*work);
    }
    if(is_kind(j,"sphere")) {
        double r=j[2].num();
        auto track=path(m,j[1].v3());
        if(is_kind(m,"bezier_tangent") && norm(j[1].v3())>0) refuse("sphere off the origin of the path frame");
        trace(s,track,r,r,0,!work,b);
    } else if(work && is_kind(j,"cylinder_with_root_fillet")) {
        auto p=j[1].v3(),q=j[2].v3();
        if(p[0]!=0 || p[1]!=0 || q[2]<=0) refuse("rounded cylinder must stick out above the path");
        if(norm(unit(q-p)-Z)>1e-12) {
            if(!is_kind(m,"bezier_tangent")) refuse("tilted cutter requires a tangent frame");
            return leaning_forward(s,bezier(m[1]),b,p,q,j[3].num(),j[4].num());
        }
        if(is_kind(m,"bezier_tangent")) {
            auto f=bezier(m[1]);
            for(int i=0;i<64;++i) {
                if(j[3].num()*instr::abs(f(i/64.).k)>=1) {
                    return loop_path(s,o);
                }
            }
        }
        // Only translations, at least one of them slanted: union of the tracks.
        if(is_kind(m,"path") && m.size()>2) {
            bool shift=true,slanted=false;
            for(size_t i=2;i<m.size();++i) {
                if(!is_kind(m[i],"translate")) {shift=false;break;}
                V3 d=m[i][1].v3();
                if(d[2]!=0 && (d[0]!=0 || d[1]!=0)) slanted=true;
            }
            if(shift && slanted) return tracks(s,o);
        }
        std::vector<Segment> rounded;
        double height=0;
        bool closed=false;
        if(mill_program(m,b.hi[2],q[2],rounded,height,closed))
            return trace(s,rounded,j[3].num(),j[4].num(),height-b.hi[2]+p[2]+j[4].num(),false,b,closed);
        trace(s,path(m,{}),j[3].num(),j[4].num(),p[2]+j[4].num(),false,b);
    } else if(is_kind(j,"torus")) wheel_path(s,o);
    else refuse("path requires a ball or an upright rounded cylinder");
}
}
