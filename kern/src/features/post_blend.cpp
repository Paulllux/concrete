// Rolling ball transition from a vertical post to a curved base (x cylinder or spherical cap) in the loop
// model.
#include "features/post_blend.h"
#include "core/libm.h"

namespace wkern::feat {
namespace {
struct Contact {
    P c,a,b,top;
};
P op(P p,int k,R x){p[k]=x;return p;}
Vec coord(P p){return {ben(p[0]),ben(p[1]),ben(p[2])};}
Contact touch(const Roll& g,P x,P n){
    auto c=x+n*(g.s+g.r);
    auto v=c-g.c;
    if(!g.sphere) v[0]=0;
    v[2]=0;
    R d=g.radius+g.r;
    v[2]=root(d*d-dot(v,v));
    c[2]=g.c[2]+v[2];
    P b=c-n*g.r;
    return {c,c-v*(g.r/d),b,op(b,2,g.top)};
}

// The measuring route integrates over the whole arc. In the output we divide the post into short pieces for the
// parameter curves.
void paal(const Roll& g,Model& m,Loop& foot){
    Loop top;
    auto strip=[&](P x,P y,P n,P u,bool straight){
        auto a=touch(g,x,n),b=touch(g,y,u);
        Vec p=coord(x),q=coord(y),z=coord(n),o=coord(g.c);
        double r=ben(g.r),s=ben(g.s),d=ben(g.radius)+r;
        bool sphere=g.sphere;
        auto track=[=](double t,int j){
            double h=straight?0.:t*0.1963495408493620774;
            double vx=z[0]*dmath::cos(h)-z[1]*dmath::sin(h),vy=z[1]*dmath::cos(h)+z[0]*dmath::sin(h);
            double cx=p[0]+t*(q[0]-p[0])+(s+r)*vx,cy=p[1]+(s+r)*vy;
            double dx=sphere?cx-o[0]:0.,dy=cy-o[1];
            double dz=std::sqrt(d*d-dx*dx-dy*dy);
            if(j==0) return Vec{cx,cy,o[2]+dz};
            if(j==1) return Vec{cx-r*dx/d,cy-r*dy/d,o[2]+dz-r*dz/d};
            return Vec{cx-r*vx,cy-r*vy,o[2]+dz};
        };
        LoopEdge low(a.a),high(a.b),back(b.b);
        low.kind=high.kind=back.kind="touch";
        low.track=[track](double t){return track(t,1);};
        high.track=[track](double t){return track(t,2);};
        back.track=[track](double t){return track(1-t,2);};
        foot.push_back(low);
        m.pieces.push_back({"roll_edge",{},{},g.r,0,{{low,arc(b.a,b.c),back,arc(a.b,a.c)}},
                             m.part,[track](double t){return track(t,0);}});
        if(straight){
            top.push_back(a.top);
            m.face({high,b.b,b.top,a.top});
        } else {
            auto k=op(x,2,g.top);
            top.push_back(arc(a.top,k));
            m.cylinder({high,b.b,arc(b.top,k),a.top},x,axis(2),g.s);
        }
    };
    auto direction=[](int j)->P{
        if(!(j%8)) return axis(j%16?0:1)*((j==0 || j==32 || j==24)?-1:1);
        auto h=pi()*(j>24?j-40:j-8)/16;
        return {cos(h),sin(h),0};
    };
    auto line=[&](P x,P y,P n){
        if(g.a!=g.b) for(int j=0;j<4;++j)
            strip(x+(y-x)*j/4,x+(y-x)*(j+1)/4,n,n,true);
    };
    P l{g.a,g.y,0},b{g.b,g.y,0};
    line(l,b,-axis(1));
    for(int j=0;j<32;++j){
        if(j==16) line(b,l,axis(1));
        auto x=j<16?b:l;
        strip(x,x,direction(j),direction(j+1),false);
    }
    m.face(top);
}
void substructure(const Roll& g,Model& m,Loop hole){
    P a,b,n;
    R r=g.radius;
    std::array<P,4> radial;
    if(g.sphere){
        r=g.outer;
        n=axis(2);
        a=op(g.c,2,g.foot);
        b=op(g.c,2,g.c[2]+root(g.radius*g.radius-r*r));
        radial={axis(0),axis(1),-axis(0),-axis(1)};
    } else {
        n=axis(0);
        a=op(g.c,0,g.left); b=op(g.c,0,g.right);
        auto u=(axis(1)+axis(2))/root(2),v=(axis(2)-axis(1))/root(2);
        radial={u,v,-u,-v};
    }
    Loop begin,end;
    for(int j=0;j<4;++j){
        auto x=radial[j]*r,y=radial[(j+1)%4]*r;
        begin.push_back(arc(a+x,a));
        end.push_back(arc(b+x,b));
        Loop l{arc(a+x,a),a+y,arc(b+y,b),b+x};
        if(!g.sphere && j==0)
            m.pieces.push_back({"roof_cylinder",a,n,r,0,{l,hole},m.part});
        else m.cylinder(l,a,n,r);
    }
    m.face(times(begin));
    if(g.sphere) m.pieces.push_back({"roof_sphere",g.c,axis(0),g.radius,0,{end,hole},m.part});
    else m.face(end);
}
}
bool roll9(const Ops& ops,Model& m){
    Roll g{};
    if(!roll_base9(ops,m,g)) return false;
    roll_size9(g,m);
    Loop foot;
    paal(g,m,foot);
    substructure(g,m,times(foot));
    return true;
}
}
