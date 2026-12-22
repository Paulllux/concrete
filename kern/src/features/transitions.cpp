// Transitions in the loop model: variable profiles, chamfer and arc surfaces and half cylinders.
#include "features/feature_model.h"
#include "solids/boundary_integral.h"

namespace wkern::feat {
namespace {
namespace ri=freeform::boundary;
using ri::S;
S disk(const R& x){
    const auto& b=x.i.c.front();
    return ri::from({b.l,b.h,Z(1).shift(x.i.bits)});
}
R interval(S s){return R(R(0).i.constant(ri::range(s)));}

// The four vertices determine a bilinear piece. The two distances are perpendicular to each other. For the
// error we use twice the Gauss bound of solids/boundary_integral.h (both norms 2).
R chamfer_area(R h,R a,R b,R c,R d){
    S x=disk(a),y=disk(b),dx=disk(c-a),dy=disk(d-b),z=disk(h);
    auto f=[&](S u,S v){
        S p=x+dx*u,q=y+dy*u,k=q*dx*(1-v)+p*dy*v;
        return ri::root((p*p+q*q)*z*z+k*k);
    };
    auto cell=[&](auto& self_index,S u,S v,double t,int n)->S{
        try {
            double m=f(u.ample(2*t),v.ample(2*t)).norm();
            S sum;
            for(auto& p:ri::gauss_rule) for(auto& q:ri::gauss_rule){
                S i=p[0]*t,j=q[0]*t;
                sum=sum+(f(u-i,v-j)+f(u-i,v+j)+f(u+i,v-j)+f(u+i,v+j))*(p[1]*q[1]);
            }
            return sum.ample(m*0x1p-80)*(t*t);
        } catch(const ri::Split&){
            if(n>=8) throw Unsupported("undecided area of variable chamfer");
            S s;
            for(int i:{-1,1}) for(int j:{-1,1}) s=s+self_index(self_index,u+i*t/2,v+j*t/2,t/2,n+1);
            return s;
        }
    };
    return interval(cell(cell,.5,.5,.5,0));
}
}
R arc_area(R r,R s,R length,R beta){
    // The centers shift r/cos(beta) along the bisector. With t=tan(theta/2) the Jacobian is rational except for
    // one root.
    auto k=disk((s-r)/length),c=disk(cos(beta)),t=disk(tan(beta/2));
    auto f=[&](S u){
        S v=t*u,w=v*v;
        S slope=k*(1-(1-w)/((1+w)*c));
        return ri::root(1+slope*slope)*t*2/(1+w);
    };
    return (r+s)*length*interval(ri::integral(f,false));
}
void Model::course(Loop l){pieces.push_back({"verloop",{},{},0,0,{std::move(l)},part});}

namespace {
struct Slice {
    R a,b,r;
    P begin,end,middle;
};
}
// A half standing cylinder, parting line in the yz plane. The touch point on the cylinder follows a helix, that
// on the cap a spiral.
void half_skin(Model& m,P base,R r,R h,R d1,R d2,bool round){
    P z=axis(2),c=base+h*z;
    constexpr int n=8;
    std::array<P,n+1> foot,wall,top,core;
    for(int i=0;i<=n;++i){
        R a=(i-n/2)*pi()/n;
        P u=i==0?-axis(1):i==n?axis(1):i==n/2?axis(0):P{cos(a),sin(a),0};
        R d=d1+(d2-d1)*i/n;
        foot[i]=base+u*r;
        wall[i]=c+u*r-z*d;
        top[i]=c+u*(r-d);
        core[i]=top[i]-z*d;
    }
    auto curved=[&](P p){
        LoopEdge v(p);
        v.kind="spiraal"; v.c=c;
        return v;
    };
    auto bend=[&](P p,int j){return round?arc(p,core[j]):LoopEdge(p);};
    Loop upper,lower;
    for(int i=0;i<n;++i){
        int j=i+1;
        lower.push_back(arc(foot[i],base));
        upper.push_back(curved(top[i]));
        m.cylinder({arc(foot[i],base),foot[j],curved(wall[j]),wall[i]},base,z,r);
        Loop l{curved(wall[i]),bend(wall[j],j),curved(top[j]),bend(top[i],i)};
        m.pieces.push_back({round?"spiraal":"schroefvlak",c,z,r,0,{std::move(l)},m.part});
    }
    lower.push_back(foot[n]); upper.push_back(top[n]);
    m.face(times(lower));
    m.face(upper);
    m.face({foot[0],bend(wall[0],0),top[0],bend(top[n],n),wall[n],foot[n]});
}

bool course9(const Ops& ops,Model& m){
    if(ops.size()!=2 || ops[0].rotate) return false;
    auto& base=ops[0];
    auto& o=ops[1];
    if(o.course.empty() && !o.with_angle) return false;
    if(o.edges.size()!=1) return false;
    auto p=o.edges[0][0],q=o.edges[0][1];
    int k=-1;
    for(int j=0;j<3;++j) if(p[j]!=q[j]){
        if(k!=-1) return false;
        k=j;
    }
    if(k<0) return false;
    if(p[k]>q[k]) std::swap(p,q);
    auto e=axis(k);
    std::vector<P> v;
    R h=q[k]-p[k];
    if(base.shape=="box"){
        if(base.angle[k]!=p[k] || base.sizes[k]!=h) return false;
        v.push_back(base.angle);
        int x=(k+1)%3,y=(k+2)%3;
        for(int j:{x,y,x}) v.push_back(v.back()+axis(j)*(j==x && v.size()==3?-base.sizes[j]:base.sizes[j]));
    } else if(base.shape.compare(0,6,"prism_")==0 && base.axis==k){
        if(base.angle[k]!=p[k] || base.length!=h) return false;
        for(auto& point:base.profile){
            P a=base.angle;
            int n=0;
            for(int j=0;j<3;++j) if(j!=k) a[j]=point[n++];
            v.push_back(a);
        }
    } else return false;
    auto it=std::find(v.begin(),v.end(),p);
    if(it==v.end()) return false;
    std::rotate(v.begin(),it,v.end());
    R ground,perimeter;
    for(std::size_t j=0;j<v.size();++j){
        auto a=v[j],b=v[(j+1)%v.size()];
        ground=ground+dot(cross(a,b),e)/2;
        perimeter=perimeter+norm(a-b);
    }
    if(ground<0){ground=-ground;std::reverse(v.begin()+1,v.end());}
    require(ground>0,"empty base face");
    // Proves that the base profile is simple and that the operation stays inside an empty disk around the
    // chosen corner.
    auto left=[&](P a,P b,P c){return sign(dot(cross(b-a,c-a),e));};
    auto n=v.size();
    for(std::size_t i=0;i<n;++i){
        auto a=v[i],b=v[(i+1)%n];
        require(left(a,b,v[(i+2)%n])!=0,"degenerate profile corner");
        for(std::size_t j=i+2;j<n;++j){
            if(i==0 && j+1==n) continue;
            auto c=v[j],d=v[(j+1)%n];
            require(left(a,b,c)*left(a,b,d)>0 || left(c,d,a)*left(c,d,b)>0,"crossing prism profile");
        }
    }
    const auto u=one(v.back()-p),w=one(v[1]-p);
    const int sense=left(v.back(),p,v[1]);
    const bool round=o.kind=="afrond";
    auto cos_angle=dot(u,w),sin_angle=norm(cross(u,w));
    if(o.with_angle && cos_angle!=0) return false;
    R tangent=(1+cos_angle)/sin_angle,angle=atan(tangent);
    int ref=0;
    for(auto& a:o.points){
        require(p[k]<a[k] && a[k]<q[k],"reference outside prism");
        for(int j:{1,-1}){
            auto b=j>0?v.back():v[1];
            R t=dot(a-p,b-p);
            if(!left(p,b,a) && t>0 && t<dot(b-p,b-p)){
                require(!ref || ref==j,"double reference face");
                ref=j;
            }
        }
    }
    require(o.points.empty() || ref,"reference face not found");
    auto row=o.course;
    if(o.with_angle){
        require(o.angle_degrees<90,"invalid chamfer angle on right-angled edge");
        R d=o.d*(o.angle_degrees==45?R(1):tan(pi()*o.angle_degrees/180));
        row={{p,o.d,d},{q,o.d,d}};
    }
    std::stable_sort(row.begin(),row.end(),[&](const Node& a,const Node& b){return a.p[k]<b.p[k];});
    require(row.front().p==p && row.back().p==q,"variable transition lacks an end point");
    std::vector<Slice> slices;
    R bound=0;
    for(auto& t:row){
        require(t.p-p==e*(t.p[k]-p[k]),"transition point off the edge");
        R r=round?t.d1:R(0),a=round?r*tangent:ref<0?t.d2:t.d1,b=round?a:ref<0?t.d1:t.d2;
        require(round || (a>0 && b>0 && cos_angle==0),"variable chamfer outside orthogonal profile");
        if(!o.with_angle || slices.empty()) bound=std::max(bound,round?r:std::max(a,b));
        slices.push_back({a,b,r,t.p+u*a,t.p+w*b,t.p+(u+w)*(r/sin_angle)});
    }
    if(round) bound=bound*tangent;
    for(std::size_t j=1;j+1<n;++j){
        P a=v[j],b=v[j+1],d=b-a;
        R t=std::max(R(0),std::min(R(1),dot(p-a,d)/dot(d,d)));
        require(norm(a+d*t-p)>bound,"variable transition reaches another edge");
    }
    auto delta=[&](const Slice& a)->R{return round?a.r*a.r*(tangent-angle):a.a*a.b/2;};
    auto cap=[&](const Slice& a,bool upper){
        Loop l;
        if(a.a>0) l.push_back(round?arc(a.begin,a.middle):LoopEdge(a.begin));
        l.push_back(a.end);
        for(std::size_t j=1;j<n;++j) l.emplace_back(v[j]+e*(upper?h:R(0)));
        m.face(upper?l:times(l));
        m.area=m.area+ground-sense*delta(a);
    };
    cap(slices.front(),false);
    cap(slices.back(),true);
    m.volume=ground*h;
    m.area=m.area+perimeter*h;
    for(std::size_t i=1;i<slices.size();++i){
        auto& a=slices[i-1]; auto& b=slices[i];
        R z=row[i-1].p[k]-p[k],l=row[i].p[k]-row[i-1].p[k];
        require(l>0,"double transition level");
        for(std::size_t j=0;j<n;++j){
            P x=v[j]+e*z,y=v[(j+1)%n]+e*z;
            m.face({j?x:a.end,j+1<n?y:a.begin,j+1<n?y+e*l:b.begin,j?x+e*l:b.end});
        }
        m.area=m.area-l*(a.a+a.b+b.a+b.b)/2;
        if(round){
            m.volume=m.volume-sense*l*(tangent-angle)*(a.r*a.r+a.r*b.r+b.r*b.r)/3;
            if(a.r+b.r==0) continue;
            m.area=m.area+arc_area(a.r,b.r,l,angle);
            if(a.r==0) m.course({arc(b.end,b.middle),b.begin,a.end});
            else if(b.r==0) m.course({arc(a.begin,a.middle),a.end,b.begin});
            else m.course({arc(a.begin,a.middle),a.end,arc(b.end,b.middle),b.begin});
        } else {
            m.volume=m.volume-sense*l*(2*a.a*a.b+a.a*b.b+b.a*a.b+2*b.a*b.b)/12;
            if(o.with_angle || (a.a==b.a && a.b==b.b)){
                m.area=m.area+l*root(a.a*a.a+a.b*a.b);
                m.face({a.begin,a.end,b.end,b.begin});
            } else {
                m.area=m.area+chamfer_area(l,a.a,a.b,b.a,b.b);
                m.pieces.push_back({"bilineair",{},{},0,0,{{a.begin,a.end,b.end,b.begin}},m.part});
            }
        }
    }
    return true;
}
}
