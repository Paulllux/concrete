// Loop model: numbers R (exact fraction or interval), adding pieces and the choice between the building blocks.
#include "features/feature_model.h"
#include "features/post_blend.h"

namespace wkern::feat {
namespace vol=algebra::volume;
namespace {
const I base{192,{{0,0}}};
bool zero(const R& a){return a.q && !a.q->sign();}
}
R::R(long long n):i(base.constant(Z(n))),q(Q(n)){}
R::R(Q x):i(base.constant(vol::bounds(x))),q(std::move(x)){}
R::R(I x):i(std::move(x)){}
R operator+(const R&a,const R&b){return a.q&&b.q?R(*a.q + *b.q):R(a.i+b.i);}
R operator-(const R&a,const R&b){return a.q&&b.q?R(*a.q - *b.q):R(a.i-b.i);}
R operator-(const R&a){return a.q?R(-*a.q):R(-a.i);}
R operator*(const R&a,const R&b){
    if(zero(a)||zero(b)) return 0;
    return a.q&&b.q?R(*a.q * *b.q):R(a.i*b.i);
}
R operator/(const R&a,const R&b){
    if(!sign(b)) throw Unsupported("zero as divisor");
    if(zero(a)) return 0;
    return a.q&&b.q?R(*a.q / *b.q):R(a.i/b.i);
}
int sign(const R& a){
    if(a.q) return a.q->sign();
    const auto& v=a.i.c[0];
    if(v.l.sign()>0 || v.h.sign()<0) return v.l.sign();
    if(!v.l.sign()&&!v.h.sign()) return 0;
    throw Unsupported("undecided sign in operation");
}
double ben(const R&a){
    if(a.q) return a.q->value();
    const auto& v=a.i.c[0];
    return round_off(v.h+v.l,Z(1).shift(a.i.bits+1));
}
double filleted(const R& a){
    if(a.q) return a.q->value();
    const auto& v=a.i.c[0];
    auto n=Z(1).shift(a.i.bits);
    auto h=round_off(v.h,n);
    if(h!=round_off(v.l,n)) throw Unsupported("undecided rounding in operation");
    return h;
}
R abs(const R&a){return sign(a)<0?-a:a;}
R root(const R&a){
    if(sign(a)<0) throw Unsupported("negative argument of root");
    if(a.q){
        auto t=a.q->t.root_floor(),n=a.q->n.root_floor();
        if(!compare(t*t,a.q->t)&&!compare(n*n,a.q->n)) return R(Q(t,n));
    }
    return R(vol::root(a.i));
}
R pi(){static const R p(vol::atan(R(1).i)*Z(4)); return p;}
R atan(const R&a){return zero(a)?R(0):R(vol::atan(a.i));}
R atan2(const R&y,const R&x){
    if(x>0) return atan(y/x);
    if(x<0) return atan(y/x)+(y<0?-pi():pi());
    if(y==0) throw Unsupported("angle of zero vector");
    return sign(y)*pi()/2;
}
namespace {
// Taylor up to degree 95. The remainder is at most 4^96/96! on [-4,4].
R series(const R& x,int start) {
    if(zero(x)) return 1-start;
    if(x*x>16) throw Unsupported("angle outside series range");
    I t=start?x.i:R(1).i, s=t, u=-x.i*x.i;
    for(int k=start+2;k<96;k+=2){
        t=(t*u)/Z(k*(k-1));
        s=s+t;
    }
    Z f(1),w=Z(1).shift(192);
    for(int k=2;k<=96;++k) f=f*k;
    return R(s+base.constant(vol::Bounds{-w,w,f}));
}
}
R sin(const R&x){return series(x,1);}
R cos(const R&x){return series(x,0);}
R tan(const R&x){return sin(x)/cos(x);}
P operator+(const P&a,const P&b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
P operator-(const P&a,const P&b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
P operator-(const P&a){return {-a[0],-a[1],-a[2]};}
P operator*(const P&a,const R&k){return {a[0]*k,a[1]*k,a[2]*k};}
P operator*(const R&k,const P&a){return a*k;}
P operator/(const P&a,const R&k){return {a[0]/k,a[1]/k,a[2]/k};}
R dot(const P&a,const P&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
P cross(const P&a,const P&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
R norm(const P&a){return root(dot(a,a));}
P one(const P&a){return a/norm(a);}
P axis(int j){P a{};a.at(j)=1;return a;}

Loop times(Loop l){
    Loop v;
    for(auto i=l.size();i>0;--i){
        auto r=l[i-1];
        r.p=l[i%l.size()].p;
        if(r.track) r.track=[track=r.track](double t){return track(1-t);};
        v.push_back(std::move(r));
    }
    return v;
}
Loop polygon(const std::vector<P>& p){return {p.begin(),p.end()};}
void Model::face(Loop l,std::vector<Loop> holes){
    holes.insert(holes.begin(),std::move(l));
    pieces.push_back({"plane",{},{},0,0,std::move(holes),part});
}
void Model::cylinder(Loop l,P c,P n,R r){pieces.push_back({"cylinder",c,n,r,0,{std::move(l)},part});}
void Model::cone(Loop l,P c,P n,R r,R angle){pieces.push_back({"cone",c,n,r,angle,{std::move(l)},part});}
void Model::torus(Loop l,P c,P n,R large,R small){pieces.push_back({"torus",c,n,large,small,{std::move(l)},part});}
void Model::sphere(Loop l,P c,R r){pieces.push_back({"sphere",c,{},r,0,{std::move(l)},part});}
void Model::roll(Loop l,P c,P n,R r,R d){pieces.push_back({"roll",c,n,r,d,{std::move(l)},part});}

std::optional<Model> build_operation(const Ops& ops){
    if(ops.empty()) return {};
    const auto& shape=ops.front().shape;
    for(auto& o:ops) if(o.kind=="delete_faces" || o.kind=="move_faces" || o.kind=="offset_faces"){
        if(&o!=&ops.back() || ops.size()<2 || o.points.empty())
            throw Unsupported("one closing face operation with a face choice expected");
        for(auto& g:ops) if(g.rotate || g.kind=="intersection")
            throw Unsupported("face operation on a rotated or composite operand");
        for(auto building_block:{edit_profile9,edit_box9,edit_bore9,edit_axis9}){
            Model m;
            if(building_block(ops,m)) return m;
        }
        throw Unsupported("face operation or face choice not supported on this boundary");
    }
    // A revolution this model does not handle goes to another route.
    if(shape!="box" && shape.compare(0,6,"prism_")!=0 &&
       !(shape=="cyl" && ops.size()>1 && (ops[1].shape=="box" || ops.back().kind=="fillet")) &&
       !(shape=="torus" && ops.front().end-ops.front().begin==180)) return {};
    for(auto& o:ops) if(o.kind=="intersection")
        throw Unsupported("composite min or plus operand in operation");
    for(auto building_block:{box9,course9,prism9,angle9,bore9,slant9,half9,roll9}){
        Model m;
        if(building_block(ops,m)) return m;
    }
    return {};
}
}
