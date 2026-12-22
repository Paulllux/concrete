// United blocks with draft and rounded outer and inner corners, as a NURBS shell.
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using Blocks=std::vector<std::pair<P,P>>;
using GridCell=std::pair<int,int>;
const P ez{0,0,1};

// Unite the feet on a grid through all side planes. If the displacements of two different grid lines do not
// reach each other, the order of the edges stays fixed through the operations.
std::vector<P> perimeter(const Blocks& blocks,double range) {
    Row x,y;
    for (auto [a,b]:blocks) {
        require(a.x<b.x && a.y<b.y && a.z==blocks.front().first.z && b.z==blocks.front().second.z,
            "drafted blocks need positive widths and the same floor and top");
        for (auto [p,q]:blocks) {
            double dx=std::min(q.x,b.x)-std::max(p.x,a.x),dy=std::min(q.y,b.y)-std::max(p.y,a.y);
            require(dx<0 || dy<0 || (dx>0 && dy>0),"blocks touch loosely before the fillet");
        }
        x.insert(x.end(),{a.x,b.x});
        y.insert(y.end(),{a.y,b.y});
    }
    for (auto r:{&x,&y}) {
        std::stable_sort(r->begin(),r->end());
        r->erase(std::unique(r->begin(),r->end()),r->end());
        for (std::size_t i=1;i<r->size();++i)
            require((*r)[i]-(*r)[i-1]>2*range,"not enough room for separate fillets");
    }
    int m=int(x.size()),n=int(y.size());
    std::vector<std::vector<bool>> full(m+1,std::vector<bool>(n+1,false));
    for (int i=1;i<m;++i) for (int j=1;j<n;++j)
        for (auto [a,b]:blocks)
            if (a.x<=x[i-1] && b.x>=x[i] && a.y<=y[j-1] && b.y>=y[j]) full[i][j]=true;
    std::map<GridCell,GridCell> edge;
    auto flank=[&](GridCell a,GridCell b) {
        require(edge.emplace(a,b).second,"several edges through a single vertex");
    };
    for (int i=1;i<m;++i) for (int j=1;j<n;++j) if (full[i][j]) {
        GridCell a{i-1,j-1},b{i,j-1},c{i,j},d{i-1,j};
        if (!full[i][j-1]) flank(a,b);
        if (!full[i+1][j]) flank(b,c);
        if (!full[i][j+1]) flank(c,d);
        if (!full[i-1][j]) flank(d,a);
    }
    require(!edge.empty(),"no perimeter of drafted blocks");
    GridCell begin=edge.begin()->first,k=begin;
    std::vector<P> loop,angle;
    do {
        loop.push_back({x[k.first],y[k.second],blocks.front().first.z});
        auto it=edge.find(k);
        require(it!=edge.end(),"open foot of drafted blocks");
        k=it->second;
        edge.erase(it);
    } while (k!=begin);
    require(edge.empty(),"several loops in the foot of drafted blocks");
    for (std::size_t i=0;i<loop.size();++i) {
        P p=loop[i],a=loop[(i+loop.size()-1)%loop.size()],b=loop[(i+1)%loop.size()];
        if (cross(p-a,b-p).z!=0) angle.push_back(p);
    }
    return angle;
}

// Homogeneous coordinates of the section. The center on the shrunken upright lies at height z/w above the foot.
// The outward unit normal is (x*n+y*ez)/w for a horizontal side direction n.
struct Position { double x,y,z,w; };
using Trajectory=std::vector<Position>;
Trajectory rotation(double a,double b,double z) {
    const double w=dmath::cos((b-a)/2);
    return {{dmath::cos(a),dmath::sin(a),z,1},
            {dmath::cos((a+b)/2),dmath::sin((a+b)/2),z*w,w},
            {dmath::cos(b),dmath::sin(b),z,1}};
}
struct Coupling { Curve in,out,center; Patch round; double radius; };

// Round the outer corners by growing with r. For an inner corner the center of the closing ball is the
// intersection line of the two planes set out from the shrunken block over r+R. Here every normal has the same
// vertical component. The two horizontal components are perpendicular, so the center shifts by (r+R)*x/w in
// both directions.
Coupling couple(P p,P a,P b,double angle,double r,double R,const Trajectory& track) {
    const bool inner=cross(a,b).z<0;
    const double d=inner?-R:r;
    std::vector<P> c,f,h,A,B,C;
    Row w;
    for (auto s:track) {
        P m=p*s.w+ez*s.z-(a+b)*(r*s.w/dmath::cos(angle)+s.z*dmath::tan(angle));
        if (inner) m=m+((a+b)*s.x+ez*s.y)*(r+R);
        c.push_back(m);
        f.push_back(a*s.x+ez*s.y);
        h.push_back(b*s.x+ez*s.y);
        A.push_back((m+f.back()*d)/s.w);
        B.push_back((m+h.back()*d)/s.w);
        C.push_back(m/s.w);
        w.push_back(s.w);
    }

    // Arc between the two unit normals F and H. Take as weights (1,J,J) with J=(1+F.H)/2. This is the usual
    // circular arc (1,sqrt(J),1) with a change of parameter. The middle control point of the unit arc is
    // (F+H)/(2J). So the weights also stay rational when the angle varies in the transition to the ends. Expand
    // the products with common denominator w^3 in the Bernstein basis, with J*w^2 = (w^2+y^2)/2.
    int g=int(track.size())-1,n=3*g;
    Row knots(n+1,0);
    knots.resize(2*n+2,1);
    Patch l{n,2,knots,{0,0,0,1,1,1},std::vector<std::vector<P>>(n+1,std::vector<P>(3)),
          std::vector<Row>(n+1,Row(3))};
    auto choose=[](int degree,int i) {
        double v=1;
        for (int j=1;j<=i;++j) v=v*(degree+1-j)/j;
        return v;
    };
    for (int i=0;i<=g;++i) for (int j=0;j<=g;++j) for (int k=0;k<=g;++k) {
        int t=i+j+k;
        double z=choose(g,i)*choose(g,j)*choose(g,k)/choose(n,t);
        double u=z*w[j]*w[k],v=z*(w[j]*w[k]+track[j].y*track[k].y)/2;
        auto& q=l.p[t];
        auto& weight=l.w[t];
        q[0]=q[0]+(c[i]+f[i]*d)*u;
        q[1]=q[1]+c[i]*v+(f[i]+h[i])*(u*d/2);
        q[2]=q[2]+(c[i]+h[i]*d)*v;
        weight[0]+=w[i]*u;
        weight[1]+=w[i]*v;
        weight[2]+=w[i]*v;
    }
    for (int i=0;i<=n;++i) for (int j=0;j<3;++j) l.p[i][j]=l.p[i][j]/l.w[i][j];
    return {bezier(A,w),bezier(B,w),bezier(C,w),std::move(l),d};
}

// Measure whether the point and the local normal give the same rolling ball as the intersection line of the
// parallel planes. Avoid the collapsed side.
double roll_error(const Coupling& k) {
    double error=0;
    for (int i=0;i<11;++i) {
        double u=(i+.5)/11;
        P c=k.center(u);
        for (int j=0;j<=10;++j) {
            Jet s=k.round(u,j/10.);
            P n=cross(s.dv,s.du);
            require(norm(n)>0,"singular rolling track in corner");
            error=std::max(error,norm(s.p-c-n*(k.radius/norm(n))));
        }
    }
    return error;
}
}

void close_prisms(Solid& g,const Blocks& blocks,double degrees,double outer,double inner) {
    require(!blocks.empty() && blocks.size()<=128,"expected one to 128 blocks");
    const double height=blocks.front().second.z-blocks.front().first.z;
    const double a=degrees*pi/180,r=outer,R=inner;
    require(a>=0 && a<pi/2 && r>0 && height>2*r && R>0,"invalid draft, wall height or fillet");
    // The track in an inner corner is an ellipse with semi-axes sqrt(2)*(r+R) and r+R. The innermost envelope
    // may not fold over.
    require(R<(r+R)/std::sqrt(2.),"closing ball larger than the smallest radius of curvature of the track");
    const double z0=r,z1=height-r;
    double range=std::max(r/dmath::cos(a)+z1*dmath::tan(a),r+R-r/dmath::cos(a)-z0*dmath::tan(a));
    auto angles=perimeter(blocks,range);
    std::size_t m=angles.size();
    std::vector<P> normal;
    for (std::size_t i=0;i<m;++i) {
        auto v=angles[(i+1)%m]-angles[i];
        normal.push_back(cross(v,ez)/norm(v));
    }
    const double x=dmath::cos(a),y=dmath::sin(a);
    const Trajectory tracks[]={rotation(-pi/2,a,z0),{{x,y,z0,1},{x,y,z1,1}},rotation(a,pi/2,z1)};
    for (int part=0;part<3;++part) {
        std::vector<Coupling> angle_row;
        for (std::size_t i=0;i<m;++i)
            angle_row.push_back(couple(angles[i],normal[(i+m-1)%m],normal[i],a,r,R,tracks[part]));
        Loop end;
        for (std::size_t i=0;i<m;++i) {
            auto& s=angle_row[i].out;
            auto& t=angle_row[(i+1)%m].in;
            auto lower=line(s.p.front(),t.p.front()),upper=line(s.p.back(),t.p.back());
            if (part==1) g.face({lower,t,times(upper),times(s)});
            else {
                g.append(ruled(s,t),true);
                end.push_back(part==0?lower:upper);
            }
        }
        if (part!=1) g.face(part==0?times(end):end);
        for (auto& k:angle_row) {
            g.append(k.round,true);
            double error=roll_error(k);
            require(error<height*1e-8,"error on the normal of the rolling track too large");
            g.deviation=std::max(g.deviation,error);
        }
    }
}

bool drafting(Solid& g,const parameters::W& recipe) {
    using parameters::W;
    auto& o=recipe.a;
    if (o.size()<2 || o[1].a.empty() || o[1].a.front().s!="blokken") return false;
    auto number=[](const W& w) {
        require(w.kind=='#',"number expected for drafted blocks");
        double x=std::stod(w.s);
        require(std::isfinite(x),"non-finite block size");
        return x;
    };
    auto point=[&](const W& w) {
        require(w.a.size()==3,"position and sizes of a block need three numbers");
        return P{number(w.a[0]),number(w.a[1]),number(w.a[2])};
    };
    Blocks blocks;
    for (std::size_t i=1;i<o[1].a.size();++i) {
        auto& b=o[1].a[i].a;
        require(b.size()==2,"block needs position and sizes");
        P p=point(b[0]);
        blocks.push_back({p,p+point(b[1])});
    }
    require(o.size()==6 && o[2].a.size()==2 && o[2].a[0].s=="lossing" &&
        o[3].a.size()==3 && o[3].a[0].s=="afrond" && o[3].a[1].s=="alle" &&
        o[4].a.size()==1 && o[4].a[0].s=="verenig" &&
        o[5].a.size()==3 && o[5].a[0].s=="afrond" && o[5].a[1].s=="binnen",
        "expected draft, fillet of all edges, union and fillet of inner corners");
    close_prisms(g,blocks,number(o[2].a[1]),number(o[3].a[2]),number(o[5].a[2]));
    return true;
}
}
