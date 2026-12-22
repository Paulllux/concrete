// Unions as a NURBS shell: polygon with disks, cylinder on disk, revolution with cylinders.
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using parameters::W;

bool is(const W& w,const char* name,std::size_t n) {
    return w.a.size()==n && w.a.front().s==name;
}
double number(const W& w) {
    require(w.kind=='#',"size missing in union");
    const double x=std::stod(w.s);
    require(std::isfinite(x),"invalid size in union");
    return x;
}
P point(const W& w,int n=3) {
    require(w.a.size()==std::size_t(n),"wrong number of coordinates");
    return {number(w.a[0]),number(w.a[1]),n==3?number(w.a[2]):0};
}

// Rational circular arc in the basis x,y, also for arcs larger than π.
Curve circle(P c,P x,P y,double angle) {
    const int n=int(std::ceil(std::abs(angle)/(pi/2)));
    require(n>0,"circular arc with coincident ends");
    const double step=angle/n,w=dmath::cos(step/2);
    auto radius=[&](double t){return x*dmath::cos(t)+y*dmath::sin(t);};
    Loop arcs;
    for (int i=0;i<n;++i)
        arcs.push_back(bezier({c+radius(i*step),c+radius((i+.5)*step)/w,
                                c+radius((i+1)*step)},{1,w,1}));
    return chain(arcs);
}
Curve arc(P c,P a,P b,bool left) {
    const P x=a-c,y={-x.y,x.x,0};
    double angle=dmath::atan2(dot(y,b-c),dot(x,b-c));
    if (left && angle<0) angle+=2*pi;
    if (!left && angle>0) angle-=2*pi;
    return circle(c,x,y,angle);
}

// Unite a convex polygon with mutually separated disks. Every disk may cover a contiguous series of vertices.
// The two crossings with the perimeter give the concave corners.
struct Contact {
    P line,arc,middle;
    bool found=false;
};
struct Disk {
    P c;
    double r,top;
    Contact in,out;
};
struct EdgePart {
    Curve k;
    const Disk* disk=nullptr;
};
std::vector<EdgePart> unite(const std::vector<P>& p,std::vector<Disk>& disks,double fillet) {
    require(p.size()>=3 && fillet>=0,"invalid sketch or fillet");
    for (auto& s:disks) {
        require(s.r>0,"non-positive disk radius");
        for (auto& t:disks) if (&s!=&t)
            require(norm(s.c-t.c)>s.r+t.r+4*fillet,"disks or their fillets can touch each other");
    }
    struct Slice { double place; Disk* disk; bool in; };
    std::vector<std::vector<Slice>> slices(p.size());
    for (std::size_t i=0;i<p.size();++i) {
        const P a=p[i],b=p[(i+1)%p.size()];
        const double l=norm(b-a);
        require(l>0,"coincident vertices in sketch");
        const P d=(b-a)/l,n={d.y,-d.x,0};
        for (std::size_t j=2;j<p.size();++j)
            require(dot(p[(i+j)%p.size()]-a,n)<0,"expected strictly convex counterclockwise polygon");
        for (auto& s:disks) {
            double h=dot(a-s.c,n),t=dot(s.c-a,d);
            require(h>=-1e-12*s.r,"disk center outside the polygon");
            h=std::max(0.,h);
            require(std::abs(norm(a-s.c)-s.r)>1e-9,"disk cuts the sketch in a vertex");
            require(h!=s.r || t<=0 || t>=l,"disk touches the sketch tangentially");
            if (h>=s.r) continue;
            const double half=std::sqrt((s.r-h)*(s.r+h));
            // Tangent circles have their center on the outward shifted line and on the circle enlarged by the
            // same radius.
            const double wide=std::sqrt((s.r-h)*(s.r+h+2*fillet));
            for (int sense:{-1,1}) {
                if (t+sense*half<=0 || t+sense*half>=l) continue;
                const double u=t+sense*wide;
                require(u>0 && u<l,"fillet runs past a vertex");
                Contact& k=sense<0?s.in:s.out;
                require(!k.found,"disk cuts the perimeter more than twice");
                k.line=a+d*u;
                k.middle=k.line+n*fillet;
                k.arc=s.c+(k.middle-s.c)*(s.r/(s.r+fillet));
                k.found=true;
                slices[i].push_back({u,&s,sense<0});
            }
        }
    }
    for (auto& s:disks)
        require(s.in.found && s.out.found,"disk must cut two sides or a part of one side");
    std::vector<EdgePart> edge;
    for (std::size_t i=0;i<p.size();++i) {
        auto& row=slices[i];
        std::stable_sort(row.begin(),row.end(),[](auto& a,auto& b){return a.place<b.place;});
        P a=p[i];
        bool freeform=true;
        for (auto& s:disks) if (norm(a-s.c)<s.r) freeform=false;
        for (auto& k:row) {
            auto& s=*k.disk;
            require(freeform==k.in,"overlapping fillets in the sketch");
            if (freeform) {
                edge.push_back({line(a,s.in.line)});
                if (fillet>0) edge.push_back({arc(s.in.middle,s.in.line,s.in.arc,false)});
                edge.push_back({arc(s.c,s.in.arc,s.out.arc,true),&s});
                if (fillet>0) edge.push_back({arc(s.out.middle,s.out.arc,s.out.line,false)});
            } else a=s.out.line;
            freeform=!freeform;
        }
        if (freeform) edge.push_back({line(a,p[(i+1)%p.size()])});
    }
    return edge;
}

Curve on_height(Curve k,double z) {
    for (auto& p:k.p) p.z=z;
    return k;
}
// A coaxial cylinder on a disk extends the common lateral without a seam at the level of the extrusion. The
// complementary arc bounds both the top face and the added lateral piece.
void extrude(Solid& g,const std::vector<EdgePart>& edge,double low,double high) {
    Loop lower,upper;
    for (auto& part:edge) {
        auto a=on_height(part.k,low),b=on_height(part.k,high);
        lower.push_back(a);
        if (!part.disk || part.disk->top==high) {
            upper.push_back(b);
            if (a.g==1)
                g.face({a,line(a.p.back(),b.p.back()),times(b),line(b.p.front(),a.p.front())});
            else g.append(ruled(a,b));
            continue;
        }
        auto& s=*part.disk;
        auto c=on_height(part.k,s.top);
        auto inner=arc(s.c,s.out.arc,s.in.arc,true);
        auto d=on_height(inner,high),e=on_height(inner,s.top);
        upper.push_back(times(d));
        g.cylinder(s.c,{0,0,1},s.r,
                   {a,line(a.p.back(),b.p.back()),line(b.p.back(),c.p.back()),times(c),
                    line(c.p.front(),b.p.front()),line(b.p.front(),a.p.front())});
        g.append(ruled(d,e));
        g.face({c,e});
    }
    g.face(times(lower));
    g.face(upper);
}

void sketch(Solid& g,const std::vector<W>& ops) {
    std::vector<P> p;
    for (auto& w:ops[1].a[1].a[1].a) p.push_back(point(w,2));
    std::vector<Disk> disks;
    std::size_t i=2;
    while (i<ops.size() && is(ops[i],"plus",2) && is(ops[i].a[1],"schijf",3)) {
        auto& w=ops[i++].a[1].a;
        disks.push_back({point(w[1],2),number(w[2]),0,{},{}});
    }
    double r=0;
    if (i<ops.size() && is(ops[i],"afrond",3) && ops[i].a[1].s=="hol") {
        r=number(ops[i++].a[2]);
        require(r>0 && !disks.empty(),"no concave corners or invalid radius");
    }
    require(i<ops.size() && is(ops[i],"extrusie_z",3),"sketch expects extrusie_z with levels");
    const double low=number(ops[i].a[1]),high=number(ops[i].a[2]);
    require(high>low,"invalid levels for extrusie_z");
    for (auto& s:disks) s.top=high;
    for (++i;i<ops.size();++i) {
        require(is(ops[i],"plus",2) && is(ops[i].a[1],"cilinder",6),"expected union with cylinder");
        auto& w=ops[i].a[1].a;
        const P c={number(w[1]),number(w[2]),0};
        const double radius=number(w[3]),from=number(w[4]),until=number(w[5]);
        auto s=std::find_if(disks.begin(),disks.end(),[&](auto& t){return t.c==c && t.r==radius;});
        require(s!=disks.end() && from>=low && from<=s->top && from<until,
            "cylinder must connect to a circular arc with the same axis and radius");
        s->top=std::max(until,s->top);
    }
    extrude(g,unite(p,disks,r),low,high);
}

// Unite a revolution of a circular disk with straight cylinders that connect at the end positions of the disk.
// In the local frame the xz disk rotates over a positive angle about z.
void rotate_disk(Solid& g,const std::vector<W>& ops) {
    auto& w=ops[1].a[1].a;
    const P middle=point(w[1]),o=point(w[3]),axis=point(w[4]);
    const double R=norm(middle-o),r=number(w[2]),angle=number(w[5])*pi/180;
    require(R>0 && r>0 && norm(axis)>0 && angle>0 && angle<pi,"rotation needs positive radii and an angle below 180 degrees");
    const P x=(middle-o)/R,z=axis/norm(axis),y=cross(z,x);
    require(std::abs(dot(x,z))<1e-13,"disk center must lie in the normal plane through the axis origin");
    const P end=x*dmath::cos(angle)+y*dmath::sin(angle),touch=cross(z,end);
    const P support[]={middle,o+end*R},direction[]={y*(-1),touch};
    double length[2]={};
    for (std::size_t i=2;i<ops.size();++i) {
        require(is(ops[i],"plus",2) && is(ops[i].a[1],"cilinder_tussen",4),"expected connecting cylinder");
        auto& c=ops[i].a[1].a;
        P a=point(c[1]),b=point(c[2]);
        require(number(c[3])==r,"radius of the cylinder differs from the disk");
        bool past=false;
        for (int j:{0,1}) {
            double u=dot(a-support[j],direction[j]),v=dot(b-support[j],direction[j]);
            if (norm(a-support[j]-direction[j]*u)>1e-9 || norm(b-support[j]-direction[j]*v)>1e-9) continue;
            if (u>v) std::swap(u,v);
            if (u<-1e-9 || u>length[j]+1e-9 || v<=u) continue;
            length[j]=std::max(length[j],v);
            past=true;
            break;
        }
        require(past,"cylinder does not connect tangentially to an end disk");
    }
    // Clip the meridian at the axis. At a negative radial coordinate the co-rotated part falls inside the two
    // cylinders. Their laterals intersect in the bisector plane. At radius u the section has the same
    // projection u on x and on end.
    if (R<r) {
        double needed=(r-R)*std::max(1.,dmath::tan(angle/2));
        require(std::min(length[0],length[1])>needed,"the overlap reaches past a cylinder end");
    }
    const double bound=R<r?dmath::acos(-R/r):pi;
    Loop cap[2];
    auto piece=[&](double a,double b,bool inner) {
        const P start={dmath::cos(a)*r,0,dmath::sin(a)*r};
        auto k=circle({R,0,0},start,{-start.z,0,start.x},b-a);
        if (R<=r) {
            if (a!=0) k.p.front().x=0;
            if (b!=0) k.p.back().x=0;
        }
        if (!inner) {
            auto patch=rotate(k,0,angle);
            for (auto& row:patch.p) for (auto& p:row) p=o+x*p.x+y*p.y+z*p.z;
            g.append(patch);
        }
        for (int j:{0,1}) {
            const P d=j?end:x;
            auto begin=k,slot=k;
            for (auto& p:begin.p)
                p=o+(inner?(x+end)/(1+dot(x,end)):d)*p.x+z*p.z;
            for (auto& p:slot.p) p=o+d*p.x+z*p.z+direction[j]*length[j];
            if (length[j]>0) g.append(j?ruled(slot,begin):ruled(begin,slot));
            cap[j].push_back(slot);
        }
    };
    if (R==r) {
        piece(-bound,0,false);
        piece(0,bound,false);
    } else piece(-bound,bound,false);
    if (R<r) piece(bound,2*pi-bound,true);
    g.face(cap[0]);
    g.face(times(cap[1]));
}
}

bool connecting(Solid& g,const parameters::W& recipe) {
    const auto& ops=recipe.a;
    if (ops.size()<2) return false;
    if (is(ops[1],"schets",2) && is(ops[1].a[1],"veelhoek",2)) sketch(g,ops);
    else if (is(ops[1],"basis",2) && is(ops[1].a[1],"draai_schijf",6)) rotate_disk(g,ops);
    else return false;
    return true;
}
}
