// Sheet metal: read sketch extrusions and bends, pair seams and unite them into one solid.
#include "features/sheet_metal.h"
#include <cmath>
#include "core/libm.h"

namespace wkern::sheet_metal {
namespace {
using namespace feat;
using parameters::W;

void require(bool ok,const std::string& what) {
    if (!ok) throw Unsupported("sheet_metal: "+what);
}

// A decimal number from the recipe, exact as a fraction.
R number(const W& w) {
    require(w.kind=='#',"number expected");
    std::string s=w.s;
    const auto e=s.find_first_of("eE");
    long long power=e==std::string::npos?0:std::stoll(s.substr(e+1));
    if (e!=std::string::npos) s.resize(e);
    if (const auto point=s.find('.'); point!=std::string::npos) {
        power-=static_cast<long long>(s.size()-point-1);
        s.erase(point,1);
    }
    require(power>-40 && power<40,"number out of range");
    if (power>=0) return R(Q(Z::read(s+std::string(std::size_t(power),'0'))));
    return R(Q(Z::read(s),Z::read("1"+std::string(std::size_t(-power),'0'))));
}
const std::vector<W>& list(const W& w,std::size_t n=0) {
    require(w.kind=='[' && (!n || w.a.size()==n),"list expected");
    return w.a;
}
const W& field(const W& w,const char* name) {
    const W* v=w.field(name);
    require(v!=nullptr,std::string("field ")+name+" missing");
    return *v;
}
P vector3(const W& w) {
    auto& a=list(w,3);
    return {number(a[0]),number(a[1]),number(a[2])};
}
P direction(const W& w) {
    P d=vector3(w);
    require(d!=P{},"direction zero");
    return one(d);
}
P point(const W& w) {
    if (w.kind=='[') return vector3(w);
    require(w.kind=='{',"point expected");
    P p=vector3(field(w,"p"));
    if (auto* l=w.field("along"))
        for (auto& step:list(*l)) {
            auto& s=list(step,2);
            p=p+direction(s[1])*number(s[0]);
        }
    return p;
}
double ben3(const P& p,int j) { return ben(p[j]); }

// Start of a sketch edge. Positive radius counterclockwise, negative clockwise.
struct Node { R x,y,r=0; bool seam=false; };
using Sketch=std::vector<Node>;
struct Opening { R x,y,r,stroke=0; };

// The seam as four vertices in mm, to find its counterpart.
using Seam=std::array<std::array<double,3>,4>;

// A hole lies inside the outer outline and touches no other hole. The outline is checked here only as a polygon
// of the nodes, with a margin for the arcs.
void check_holes(const Sketch& s,const std::vector<Opening>& holes) {
    std::vector<std::array<double,2>> v;
    for (auto& k:s) v.push_back({ben(k.x),ben(k.y)});
    auto inner=[&](double x,double y) {
        bool in=false;
        for (std::size_t i=0,j=v.size()-1;i<v.size();j=i++)
            if ((v[i][1]>y)!=(v[j][1]>y) &&
                x<(v[j][0]-v[i][0])*(y-v[i][1])/(v[j][1]-v[i][1])+v[i][0]) in=!in;
        return in;
    };
    for (auto& g:holes) {
        require(g.r>0 && g.stroke>=0,"invalid hole");
        const double x=ben(g.x),y=ben(g.y),r=ben(g.r),l=ben(g.stroke);
        for (int i=0;i<64;++i) {
            const double t=2*3.141592653589793*i/64;
            require(inner(x+1.05*r*dmath::cos(t),y+1.05*r*dmath::sin(t)+(dmath::sin(t)>0?l:0)),
                "hole outside the sketch");
        }
        for (auto& h:holes) {
            if (&h==&g) break;
            R dx=g.x-h.x,dy=std::max({R(0),g.y-h.y-h.stroke,h.y-g.y-g.stroke});
            require(dx*dx+dy*dy>(g.r+h.r)*(g.r+h.r),"holes overlap");
        }
    }
}

struct Builder {
    Model m;
    std::vector<Seam> seams;
    std::vector<P> knots;

    // A point computed along two ways (e.g. the end of a bend and the start of the next flange) gets the same
    // value everywhere, so that the pieces share edges.
    P fixed(const P& p) {
        for (auto& q:knots) {
            bool same=true;
            for (int k=0;k<3 && same;++k)
                same=std::abs(ben(p[k])-ben(q[k]))<=1e-9*(1+std::abs(ben(p[k])));
            if (same) return q;
        }
        knots.push_back(p);
        return p;
    }

    void extrusion(P o,P u,P v,R thickness,const Sketch& outer,const std::vector<Opening>& holes) {
        require(thickness>0,"depth must be positive");
        require(outer.size()>=2,"sketch too short");
        check_holes(outer,holes);
        const P n=cross(u,v),h=n*thickness;
        R area,perimeter;
        std::vector<feat::Loop> low,high;
        auto loop=[&](const Sketch& s,bool perimeter_counts) {
            feat::Loop a,b;
            auto spot=[&](R x,R y){return fixed(o+u*x+v*y);};
            for (std::size_t j=0;j<s.size();++j) {
                const auto& p=s[j];
                const auto& q=s[(j+1)%s.size()];
                const R x=q.x-p.x,y=q.y-p.y,d=root(x*x+y*y);
                const P A=spot(p.x,p.y),B=spot(q.x,q.y);
                require(d>0,"coincident nodes");
                area=area+(p.x*q.y-q.x*p.y)/2;
                if (p.r==0) {
                    a.emplace_back(A);
                    b.emplace_back(fixed(A+h));
                    if (p.seam) {
                        require(perimeter_counts,"seam in a hole");
                        Seam z;
                        const P angles[4]={A,B,fixed(B+h),fixed(A+h)};
                        for (int i=0;i<4;++i) for (int k=0;k<3;++k) z[i][k]=ben3(angles[i],k);
                        seams.push_back(z);
                    } else {
                        perimeter=perimeter+d;
                        m.face({A,B,fixed(B+h),fixed(A+h)});
                    }
                } else {
                    require(!p.seam,"seam on an arc");
                    // Circle cap on the left or right side of the chord, shorter than pi.
                    const R r=abs(p.r),z=root(r*r-d*d/4),k=sign(p.r);
                    require(z>0,"arc of a half circle or more");
                    const R angle=2*atan(d/(2*z));
                    const P c=spot((p.x+q.x)/2-k*y*z/d,(p.y+q.y)/2+k*x*z/d);
                    area=area+k*(angle*r*r-d*z)/2;
                    perimeter=perimeter+r*angle;
                    const P Ah=fixed(A+h),Bh=fixed(B+h),ch=fixed(c+h);
                    a.push_back(arc(A,c));
                    b.push_back(arc(Ah,ch));
                    m.cylinder({arc(A,c),B,arc(Bh,ch),Ah},c,n,r);
                }
            }
            low.push_back(times(std::move(a)));
            high.push_back(std::move(b));
        };
        loop(outer,true);
        require(area>0,"sketch does not run counterclockwise");
        for (auto& g:holes) {
            const auto x=g.x,y=g.y,r=g.r,t=y+g.stroke;
            Sketch s{{x,y-r,-r}};
            if (t>y) s.push_back({x-r,y});
            s.push_back({x-r,t,-r});
            s.push_back({x,t+r,-r});
            if (t>y) s.push_back({x+r,t});
            s.push_back({x+r,y,-r});
            loop(s,false);
        }
        require(area>0,"holes larger than the sketch");
        auto close=[&](std::vector<feat::Loop>& l){
            feat::Loop before=std::move(l.front());
            l.erase(l.begin());
            m.face(std::move(before),std::move(l));
        };
        close(low);
        close(high);
        m.area=m.area+2*area+thickness*perimeter;
        m.volume=m.volume+thickness*area;
    }

    // Every seam has exactly one counterpart with the same vertices.
    void check_seams() const {
        auto same=[](const std::array<double,3>& a,const std::array<double,3>& b) {
            for (int k=0;k<3;++k) if (std::abs(a[k]-b[k])>1e-7*(1+std::abs(a[k]))) return false;
            return true;
        };
        auto past=[&](const Seam& a,const Seam& b) {
            for (auto& p:a) {
                bool found=false;
                for (auto& q:b) found=found || same(p,q);
                if (!found) return false;
            }
            return true;
        };
        for (std::size_t i=0;i<seams.size();++i) {
            int n=0;
            for (std::size_t j=0;j<seams.size();++j)
                if (j!=i && past(seams[i],seams[j])) ++n;
            require(n==1,"seam without exactly one counterpart");
        }
    }
};

Sketch sketch(const W& w) {
    Sketch s;
    for (auto& k:list(w)) {
        auto& a=list(k);
        if (!a.empty() && a[0].kind=='"') {
            require(a[0].s=="seam" && a.size()==3,"unknown node");
            s.push_back({number(a[1]),number(a[2]),0,true});
        } else {
            require(a.size()==2 || a.size()==3,"node with two or three numbers expected");
            s.push_back({number(a[0]),number(a[1]),a.size()==3?number(a[2]):R(0)});
        }
    }
    return s;
}
}

Model build(const W& command) {
    require(command.kind=='{',"command expected");
    const R t=number(field(command,"thickness"));
    require(t>0,"thickness must be positive");
    Builder b;
    for (auto& piece:list(field(command,"pieces"))) {
        require(piece.kind=='{',"piece expected");
        const P o=point(field(piece,"o")),u=direction(field(piece,"u")),v=direction(field(piece,"v"));
        require(std::abs(ben(dot(u,v)))<1e-12,"u and v are not perpendicular");
        const R depth=piece.field("depth")?number(*piece.field("depth")):t;
        if (auto* z=piece.field("bend")) {
            require(!piece.field("sketch") && !piece.field("holes"),"bend with sketch");
            const R r=number(field(*z,"radius")),outer=r+t;
            auto& e=list(field(*z,"end"),2);
            const R a=number(e[0]),c=number(e[1]),l=root(a*a+c*c);
            require(r>0 && c>0,"invalid bend");
            b.extrusion(o,u,v,depth,{{r,0,0,true},{outer,0,outer},
                       {a/l*outer,c/l*outer,0,true},{a/l*r,c/l*r,-r}},{});
            continue;
        }
        std::vector<Opening> holes;
        if (auto* g=piece.field("holes"))
            for (auto& w:list(*g)) {
                auto& a=list(w);
                require(a.size()==3 || a.size()==4,"hole with three or four numbers expected");
                holes.push_back({number(a[0]),number(a[1]),number(a[2]),a.size()==4?number(a[3]):R(0)});
            }
        b.extrusion(o,u,v,depth,sketch(field(piece,"sketch")),holes);
    }
    b.check_seams();
    return std::move(b.m);
}
}
