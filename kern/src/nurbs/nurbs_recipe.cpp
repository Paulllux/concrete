// NURBS solids from the recipe: periodic splines, extrusions, free patches and their cuts.
//
//   ["blend", ["block_edge", axis, side, side], {"x": [c0, c1, ...], "y": [...]}]
//
// rounds an edge of a block with a polynomial curve in the plane across it (region_body.h; x and y stand for the two axes that
// follow the axis of the edge, cyclically). The curve is moved so that it runs from one face to the other.
#include "nurbs/region_body.h"

namespace wkern::nurbs {
namespace {
// Uniform periodic spline. Clamp the individual intervals by knot insertion, with the poles counted cyclically.
Loop periodic(const std::vector<P>& p,int g,bool around_z=false) {
    require((g==2 || g==3) && p.size()>std::size_t(g),"expected periodic profile of degree 2 or 3");
    require(p.size()*g<128,"too many poles for periodic patch");
    std::vector<spline11::V> face;
    for (auto q:p) {
        require(around_z ? q.y==0 && q.x>0 : q.z==p[0].z,"profile not planar or not on the axis of revolution");
        face.push_back({q.x,around_z?q.z:q.y,0});
    }
    if (g==3) spline11::check_profile(face);
    else {
        // For a strictly convex control polygon the tangent of the quadratic pieces runs through all directions
        // exactly once.
        for (std::size_t i=0;i<face.size();++i) {
            auto a=face[i],d=face[(i+1)%face.size()]-a;
            for (std::size_t j=2;j<face.size();++j)
                require(cross(d,face[(i+j)%face.size()]-a).z>0,"non-convex or wrongly directed profile");
        }
    }
    Loop l;
    for (std::size_t i=0;i<p.size();++i) {
        P a=p[i],b=p[(i+1)%p.size()],c=p[(i+2)%p.size()],d=p[(i+3)%p.size()];
        if (g==2) l.push_back(bezier({(a+b)/2,b,(b+c)/2}));
        else l.push_back(bezier({(a+b*4+c)/6,(b*2+c)/3,(b+c*2)/3,(b+c*4+d)/6}));
    }
    return {chain(l)};
}
void pull(Solid& g,const Loop& profile,P d) {
    Loop upper;
    for (auto k:profile) {
        auto q=k;
        for (auto& p:q.p) p=p+d;
        g.append(ruled(k,q));
        upper.push_back(q);
    }
    g.face(times(profile));
    g.face(upper);
}
void close_lateral(Solid& g,const Patch& l) {
    g.append(l);
    auto side=g.fields.back().side;
    for (int i:{0,2}) if (side[i]) {
        auto k=edge(l,i);
        require(norm(k.p.front()-k.p.back())<1e-9,"lateral does not close around");
        g.face({times(k)});
    }
}
}
Solid make(const spline11::Command& o) {
    Solid g;
    const auto& r=o.sizes;
    if (o.kind=="loft" || o.kind=="normal") guides(g,o);
    else if (o.kind=="prism") {
        require(r.size()==2 && r.count("periodic3") && r.count("height"),"periodic profile and height expected");
        auto& a=r.at("periodic3");
        auto& h=r.at("height");
        require(a.size()%2==0 && h.size()==1 && h[0]>0,"invalid profile or height");
        std::vector<P> p;
        for (std::size_t i=0;i<a.size();i+=2) p.push_back({a[i],a[i+1],0});
        pull(g,periodic(p,3),{0,0,h[0]});
    } else {
        bool b=r.count("bezier_xz")!=0;
        require(o.kind=="revolve_z" && (b || (r.count("bspline2_xz") && r.count("knots"))) &&
            r.size()==(b?1u:2u)+r.count("weights"),"unknown profile of revolution");
        auto& a=r.at(b?"bezier_xz":"bspline2_xz");
        require(a.size()%2==0 && a.size()>=4,"incomplete meridian profile");
        std::vector<P> p;
        for (std::size_t i=0;i<a.size();i+=2) p.push_back({a[i],0,a[i+1]});
        auto w=r.count("weights")?r.at("weights"):Row(p.size(),1);
        auto k=b?bezier(p,w):Curve{2,r.at("knots"),p,w};
        close_lateral(g,rotate(k,0,2*pi));
    }
    return g;
}

namespace {
using W=parameters::W;
double number(const W& w) {
    require(w.kind=='#',"size missing");
    const double x=std::stod(w.s);
    require(std::isfinite(x),"invalid size");
    return x;
}
P point(const W& w) {
    require(w.a.size()==3,"three sizes expected");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}
Patch surface_area(const W& w,bool fill=false) {
    std::string s;
    parameters::write(w,s);
    return read_surface(s,fill);
}
bool is(const W& w,const char* name,std::size_t n) {
    return w.a.size()==n && w.a.front().s==name;
}
Transition transition(const W& op) {
    auto& a=op.a;
    double r=number(a[2]);
    Transition o{r,r};
    if (is(op,"chamfer",3)) o.kind=Transition::segment;
    else if (is(op,"fillet",4)) o.height=number(a[3]);
    else if (is(op,"conic",4)) {o.kind=Transition::conical; o.rho=number(a[3]);}
    else if (is(op,"g2",3)) o.kind=Transition::g2;
    else require(is(op,"fillet",3),"unknown edge transition");
    return o;
}

// A given section curve for the edge at the sides s and t: from one face to the other in one of the two directions,
// and nowhere back, so that it stays inside the corner it replaces and never meets itself.
Transition transition(const W& w,int s,int t) {
    using exact::Q;
    auto k=plane_curve(w);
    auto from=k.at(Q()),to=k.at(Q(1));
    Q width=(to[0]-from[0])*Q(s),height=(from[1]-to[1])*Q(t); // from the end on the face across the second axis
    if (width.sign()<0 && height.sign()<0) {
        k=k.part(Q(1),Q()); std::swap(from,to);
        width=-width; height=-height;
    }
    require(width.sign()>0 && height.sign()>0,"blend: the curve does not go from one face of the edge to the other");
    require(exact::trend(k.c[0])==s && exact::trend(k.c[1])==-t,"blend: the curve turns back");
    Transition o{width.value(),height.value(),Transition::given};
    // Section curves run the other way, from the end on the face across the first axis.
    auto p=k.part(Q(1),Q()).poles();
    for (auto& q:p) o.poles.push_back({((from[1]-q[1])*Q(t)/height).value(),((to[0]-q[0])*Q(s)/width).value()});
    return o;
}

bool operation(Solid& g,const W& recipe) {
    const auto& ops=recipe.a;
    if (ops.size()<3) return false;
    auto& first=ops[1];
    auto& op=ops.back();
    if (is(first,"plate",2) && ops.size()==3 && is(op,"thicken",2)) {
        thicken(g,surface_area(first.a[1]),number(op.a[1]));
        return true;
    }
    if (op.a.size()>=3 && (op.a[0].s=="fillet" || op.a[0].s=="chamfer" ||
                           op.a[0].s=="conic" || op.a[0].s=="g2" || op.a[0].s=="blend")) {
        auto& choice=op.a[1];
        const bool given=is(op,"blend",3);
        require(!given || is(choice,"block_edge",4),"blend: the edge of a block expected");
        Transition o;
        if (!given) o=transition(op);
        if (is(choice,"block_edge",4)) {
            require(ops.size()==3 && is(first,"base",2) && is(first.a[1],"box",3),"block expected");
            auto p=point(first.a[1].a[1]),q=p+point(first.a[1].a[2]);
            const auto& axis=choice.a[1].s;
            double s=number(choice.a[2]),t=number(choice.a[3]);
            require(std::abs(s)==1 && std::abs(t)==1,"invalid edge signs");
            if (given) o=transition(op.a[2],int(s),int(t));
            edit_angle(g,p,q,axis=="x"?0:axis=="y"?1:axis=="z"?2:-1,int(s),int(t),o);
        } else {
            W before=recipe;
            before.a.pop_back();
            edit_edge(g,make(before),choice.s,o);
        }
        return true;
    }
    if (!is(op,"offset",2) && !is(op,"shell",2)) return false;
    const bool shell=is(op,"shell",2);
    double d=number(op.a[1]);
    require(shell?d>0:d!=0,"invalid wall thickness or offset distance");
    W before=recipe;
    before.a.pop_back();
    auto base=make(before);
    auto spheroid=[&] { // inward, an ellipsoid of revolution: also past its curvature
        if (!(shell || d<0) || ops.size()!=3 || !is(first,"base",2) || !is(first.a[1],"ellipsoid",3)) return false;
        const auto& axes=first.a[1].a[2].a;
        const auto a=fraction(axes[0]),b=fraction(axes[2]),t=fraction(op.a[1]);
        return !compare(a,fraction(axes[1])) && shrink_spheroid(g,a,b,point(first.a[1].a[1]),shell?t:-t,shell);
    };
    if (shell) {
        g=base;
        if (!spheroid()) offset_revolution(g,base,-d,true);
    } else if (spheroid()) {
    } else if (base.fields.size()==1) offset_revolution(g,base,d);
    else offset_prism(g,base,d);
    return true;
}
// The signs of the homogeneous distances to the plane bound the whole patch. When in doubt halve per row with
// de Casteljau.
bool not_negative(Row a,int depth) {
    constexpr double eps=1e-12;
    if (*std::min_element(a.begin(),a.end())>=-eps) return true;
    if (a.front()<-eps || a.back()<-eps || !depth) return false;
    Row b{a.front()};
    for (int n=int(a.size())-1;n>0;--n) {
        for (int i=0;i<n;++i) a[i]=(a[i]+a[i+1])*.5;
        b.push_back(a.front());
    }
    return not_negative(a,depth-1) && not_negative(b,depth-1);
}
bool lower(const Patch& l,P face) {
    for (std::size_t i=0;i<l.p.size();++i) {
        Row h;
        for (std::size_t j=0;j<l.p[i].size();++j) {
            P p=l.p[i][j];
            h.push_back(l.w[i][j]*(face.x+face.y*p.x+face.z*p.y-p.z));
        }
        if (!not_negative(h,h.size()==std::size_t(l.gv+1)?24:0)) return false;
    }
    return true;
}
void until_floor(Solid& g,const Patch& l,double z) {
    // Separated, increasing coordinates and product weights make the projection onto the ground plane
    // bijective.
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<l.p[i].size();++j) {
        P p=l.p[i][j];
        require(p.z>z && std::abs(p.x-l.p[i][0].x)<1e-11 && std::abs(p.y-l.p[0][j].y)<1e-11 &&
            (!i || p.x>l.p[i-1][j].x) && (!j || p.y>l.p[i][j-1].y) &&
            std::abs(l.w[i][j]*l.w[0][0]-l.w[i][0]*l.w[0][j])<1e-11,
            "roof needs an increasing rectangular projection above the floor");
    }
    g.append(l);
    Loop floor_slab;
    for (int i=0;i<4;++i) {
        auto k=edge(l,i);
        P a=k.p.front(),b=k.p.back(),p{a.x,a.y,z},q{b.x,b.y,z};
        floor_slab.push_back(line(p,q));
        g.face({floor_slab.back(),line(q,b),times(k),line(a,p)});
    }
    g.face(times(floor_slab));
}
void roof_recipe(Solid& g,const std::vector<W>& ops) {
    auto l=surface_area(ops[1].a[1]);
    double z=number(ops[1].a[2]);
    std::size_t i=2;
    if (ops.size()>i && is(ops[i],"trim_from",3)) {
        l=part(l,number(ops[i].a[1]),number(ops[i].a[2]));
        ++i;
    }
    if (ops.size()==i) {
        until_floor(g,l,z);
        return;
    }
    if (ops.size()==i+1 && is(ops[i],"fillet",3)) {
        double edge=number(ops[i].a[1]);
        require(edge>=0 && edge<4 && int(edge)==edge,"edge index from 0 to 3 expected");
        roll_roof(g,l,z,int(edge),number(ops[i].a[2]));
        return;
    }
    require(ops[i].a.size()==2,"incomplete operation on roof");
    const auto& op=ops[i].a[0].s;
    const auto& w=ops[i].a[1];
    auto x=[&](int j){return number(w.a.at(j));};
    if (op=="intersect" && is(w,"inside_circle",4)) {
        require(ops.size()<=i+2 && x(3)>0,"expected outer cylinder and optionally a hole");
        double hole=0;
        if (ops.size()==i+2) {
            auto& o=ops.back();
            if (is(o,"intersect",2) && is(o.a[1],"below_plane",4)) {
                auto& h=o.a[1].a;
                cut_radial_lower(g,l,{x(1),x(2),z},x(3),{number(h[1]),number(h[2]),number(h[3])});
                return;
            }
            require(is(o,"subtract",2) && is(o.a[1],"inside_circle",4),"only a cylindrical bore");
            auto& a=o.a[1].a;
            hole=number(a[3]);
            require(hole>0 && number(a[1])==x(1) && number(a[2])==x(2),"bore must be concentric");
        }
        limit_radial(g,l,{x(1),x(2),z},x(3),hole);
        return;
    }
    require(ops.size()==i+1,"extra operation after roof trim");
    if (op=="intersect" && is(w,"below_plane",4)) {
        if (lower(l,{x(1),x(2),x(3)})) until_floor(g,l,z);
        else {
            require(z==0,"planar cut requires the floor at z=0");
            cut_lower_face(g,l,{x(1),x(2),x(3)});
        }
    } else if (op=="subtract" && is(w,"block",3) && z==0)
        subtract_block(g,l,point(w.a[1]),point(w.a[2]));
    else if (op=="subtract" && is(w,"cylinder",6) && z==0)
        subtract_cylinder(g,l,{x(1),x(2),x(4)},x(3),x(5));
    else if (op=="intersect" && is(w,"copy_rotate_z",2)) cross_roofs(g,l,x(1),z);
    else if (op=="add" && is(w,"floor",3)) unite_plates(g,l,surface_area(w.a[1]),z,x(2));
    else throw Unsupported("unknown cut or union of roof faces");
}
}
Solid make(const W& recipe) {
    auto& ops=recipe.a;
    require(ops.size()>=2 && is(ops[0],"nurbs",1),"NURBS operation missing");
    auto& first=ops[1];
    Solid g;
    if (ops.size()>2 && (is(ops.back(),"scale",2) || is(ops.back(),"scale",3))) {
        W before=recipe;
        before.a.pop_back();
        g=make(before);
        const auto& s=ops.back().a;
        g.scale(number(s[1]),s.size()==3?point(s[2]):P{});
        return g;
    }
    if (is(first,"base",2) && is(first.a[1],"box",3) && is(ops.back(),"offset",2)) {
        const auto& b=first.a[1].a;
        const P p=point(b[1]),q=p+point(b[2]);
        const double d=number(ops.back().a[1]);
        require(p.x<q.x && p.y<q.y && p.z<q.z,"invalid block");
        if (ops.size()==3) offset_block(g,p,q,d);
        else if (ops.size()==4 && is(ops[2],"subtract",2) && is(ops[2].a[1],"cylinder",6)) {
            const auto& c=ops[2].a[1].a;
            require(number(c[3])>0 && number(c[4])<=p.z && number(c[5])>=q.z,"through bore expected");
            offset_block(g,p,q,d,{number(c[1]),number(c[2]),0},number(c[3]));
        } else if (ops.size()==4 && is(ops[2],"subtract",2) && is(ops[2].a[1],"ellipsoid",3)) {
            auto& e=ops[2].a[1].a;
            P c=point(e[1]),r=point(e[2]);
            double margin=std::min({c.x-p.x-r.x,c.y-p.y-r.y,c.z-p.z-r.z,
                                   q.x-c.x-r.x,q.y-c.y-r.y,q.z-c.z-r.z});
            require(margin>std::max(0.,-2*d),"closed cavity reaches block edge");
            W hole=recipe;
            hole.a.resize(2);
            hole.a[1].a[1]=ops[2].a[1];
            offset_block(g,p,q,d);
            offset_revolution(g,make(hole),-d,true);
        } else throw Unsupported("unknown block offset");
        return g;
    }
    if (connecting(g,recipe) || drafting(g,recipe) || region_body(g,recipe) || formula_body(g,recipe)) return g;
    if (is(first,"roof",3)) roof_recipe(g,ops);
    else if (operation(g,recipe) || quadric(g,recipe)) return g;
    else if (ops.size()==3 && is(first,"coons",2) && is(ops[2],"close_to",2))
        until_floor(g,surface_area(first.a[1],true),number(ops[2].a[1]));
    else if (ops.size()==3 && is(first,"periodic",2)) {
        const auto& a=first.a[1].a;
        require(a.size()==3,"degree, uniform knots and poles expected");
        std::vector<P> p;
        for (auto& t:a[2].a) p.push_back(point(t));
        auto& k=a[1].a;
        double degree=number(a[0]);
        require((degree==2 || degree==3) && k.size()==p.size()+2*int(degree)+1,"invalid periodic knots");
        double step=number(k[1])-number(k[0]);
        for (std::size_t i=1;i<k.size();++i)
            require(step>0 && number(k[i])-number(k[i-1])==step,"unequal periodic knot distances");
        auto l=periodic(p,int(degree),is(ops[2],"revolve_z",2));
        if (is(ops[2],"extrude_z",2) && number(ops[2].a[1])>0) pull(g,l,{0,0,number(ops[2].a[1])});
        else if (is(ops[2],"revolve_z",2) && number(ops[2].a[1])==360) g.append(rotate(l.front(),0,2*pi));
        else throw Unsupported("positive extrusion or full revolution expected");
    } else if (is(first,"close",2) && ops.size()==2) close_lateral(g,surface_area(first.a[1]));
    else if (is(first,"close",2) && ops.size()==3 && is(ops[2],"intersect",2) &&
             is(ops[2].a[1],"copy_translate",4)) {
        auto& d=ops[2].a[1].a;
        cut_rounded_patches(g,surface_area(first.a[1]),{number(d[1]),number(d[2]),number(d[3])});
    } else if (is(first,"base",2) && is(first.a[1],"cylinder",6) &&
               ops.size()==3 && is(ops[2],"add",2) && is(ops[2].a[1],"between_laterals",3)) {
        auto& ring=ops[2].a[1].a;
        require(is(ring[2],"cylinder",6),"cylindrical outer lateral expected");
        auto& a=first.a[1].a;
        auto& b=ring[2].a;
        auto base=[](const std::vector<W>& k){return P{number(k[1]),number(k[2]),number(k[4])};};
        unite_coaxial(g,base(a),number(a[3]),number(a[5]),surface_area(ring[1]),
                        base(b),number(b[3]),number(b[5]));
    } else throw Unsupported("unknown NURBS operation");
    return g;
}
}
