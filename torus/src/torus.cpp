// Intersection curves of a torus with a partner surface: critical fibers, branches and arcs in the azimuth
// charts.
#include "flux.h"
#include "vezel.h"
#include <algorithm>
#include <stdexcept>

namespace revolution {
namespace {
using namespace detail;
using algebra::volume::Three;
using algebra::Kind;
using algebra::sign;
using algebra::compare;
using algebra::isolate;

Three three(Vector a) { return {a[0],a[1],a[2]}; }
Three around(const Three& a) { return {-a[0],-a[1],-a[2]}; }
BigInt in(const Three& a,const Three& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Three difference(Vector a,Vector b) {
    return {BigInt(a[0])-b[0],BigInt(a[1])-b[1],BigInt(a[2])-b[2]};
}
Three cross(const Three& a,const Three& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Three simplify(const Three& a) {
    BigInt g=gcd(a[0],gcd(a[1],a[2]));
    return {a[0]/g,a[1]/g,a[2]/g};
}
Three base(const Three& n) {
    if (!n[0].sign()) return {1,0,0};
    if (!n[1].sign()) return {0,1,0};
    if (!n[2].sign()) return {0,0,1};
    return simplify({-n[1],n[0],0});
}
int sum(const Poly& a,const Poly& b,const Poly& y,const Real& x) {
    int i=sign(a,x),j=sign(b,x);
    return !i ? j : (!j || i==j) ? i : i*sign(a*a-y*b*b,x);
}
void normalize(std::vector<Poly>& row,const Real& x) {
    // The same positive scale for the whole row, so signs are preserved too.
    int n=-1;
    for (auto& f:row) n=std::max(n,f.degree());
    const auto& p=x.poly();
    for (;n>=p.degree();--n) {
        std::vector<BigInt> c(n-p.degree());
        c.insert(c.end(),p.terms().begin(),p.terms().end());
        Poly g(std::move(c));
        for (auto& f:row) f=f*p[p.degree()]-g*f[n];
    }
    BigInt d;
    for (auto& f:row) for (auto& a:f.terms()) {
        d=gcd(d,a);
        if (d.bits()==1) return;
    }
    if (d.sign()) for (auto& f:row) f=part_exact(f,d);
}

struct Chart {
    Torus a;
    Three n,u,v;
    BigInt N,U,V;
    int sector;
    bool behind;
    Poly D,Z,P; // X = p + (Z n + P (u+s v)/√Y)/D
    Biv A,B,Y,f; // original test A + B √Y, Y = U+V s²
    Biv norm_s,norm_t;
    Chart(const Torus& ring,bool spine,int i,Three e,Three g)
      : a(ring),n(three(a.axis)),u(e),v(g),N(in(n,n)),U(in(u,u)),V(in(v,v)),sector(i),behind(spine) {
        const auto t=Poly::x();
        const auto d=behind ? N+t*t : 1+N*t*t;
        const auto c=behind ? t*t-N : 1-N*t*t;
        D=d*(a.R.n*a.r.n);
        Z=t*(a.r.t*a.R.n*(behind ? -2 : 2));
        P=d*(a.R.t*a.r.n)+c*(a.r.t*a.R.n);
        Y={U,0,V};
    }
    void equation(const Surface& b) {
        auto m=b.kind==Kind::sphere ? Three{} : three(b.axis);
        if (b.kind==Kind::plane) {
            A={P*in(m,u),P*in(m,v)};
            B={D*(in(m,three(a.p))-b.d)+Z*in(m,n)};
        } else {
            auto h=difference(a.p,b.p);
            auto K=b.kind==Kind::sphere ? BigInt(1) : in(m,m);
            Poly l=D*(in(h,h)-BigInt(b.r)*b.r)*D+2*D*Z*in(h,n)+Z*Z*N+P*P;
            auto w=D*in(h,m)+Z*in(n,m);
            Biv j{in(u,m),in(v,m)};
            A=detail::min(mul(Y,{l*K-w*w}),mul(mul(j,j),{P*P}));
            B=mul({2*P},detail::min({D*in(u,h)*K,D*in(v,h)*K},mul(j,{w})));
            if (j[0].degree()<0 && j[1].degree()<0) {
                A=B;
                B={l*K-w*w};
            }
        }
        short_len(A); short_len(B);
        if (A.empty() || B.empty()) f=reduce(A.empty() ? B : A);
        else {
            auto norm=detail::min(mul(A,A),mul(mul(B,B),Y));
            norm_s=ds(norm); norm_t=dt(norm);
            f=reduce(std::move(norm));
        }
        if (f.empty()) throw std::logic_error("no azimuth equation");
    }
    // Both terms of the root form on one positive scale.
    std::pair<Poly,Poly> shape(const Pair& p,const Biv& a0,const Biv& b0) const {
        int n0=0,m=std::max(int(a0.size())-1,int(b0.size()));
        for (auto l:{&a0,&b0}) for (auto& z:*l) n0=std::max(n0,z.degree());
        auto value=[&](const Biv& q,int degree) {
            Poly y,d=1;
            for (int j=degree;j>=0;--j) {
                y=y*p.S;
                if (j<int(q.size())) y=y+fill(q[j],p.T,p.D,n0)*d;
                d=d*p.E;
            }
            return y;
        };
        return {value(a0,m),value(b0,m-1)};
    }
    Poly rad(const Pair& p) const { return p.E*p.E*U+p.S*p.S*V; }
    bool valid(const Pair& p) const {
        return sign_at(f,A,p)*sign_at(f,B,p)<=0;
    }
    int derived(const Pair& p,bool along_s) const {
        if (!A.empty() && !B.empty()) {
            int i=sign_at(f,A,p);
            if (i) return i*sign_at(f,along_s ? norm_s : norm_t,p);
        }
        auto h=along_s ? mul({2},mul(Y,ds(A))) : dt(A);
        auto j=along_s ? detail::min(mul({2},mul(Y,ds(B))),mul({-1},mul(ds(Y),B))) : dt(B);
        int i=sign_at(f,h,p),l=sign_at(f,j,p);
        if (!i || !l || i==l) return i ? i : l;
        return i*sign_at(f,detail::min(mul(h,h),mul(mul(j,j),Y)),p);
    }
    Cell range(const Pair& p,int bits) const {
        using namespace algebra::volume;
        if (bits<0) throw std::invalid_argument("negative precision");
        for (size_t prec=size_t(bits)+48;;prec*=2) {
            Series row{prec,{{}}};
            auto t=row.constant(bounds(p.t,prec)),s=row.constant(bounds(p.s,prec));
            auto d=behind ? N+t*t : 1+N*(t*t);
            auto c=behind ? t*t-N : 1-N*(t*t);
            auto small=row.constant(bounds(a.r));
            auto z=small*t*(behind ? -2 : 2)/d;
            auto r=(row.constant(bounds(a.R))+small*c/d)/root(U+V*(s*s));
            Cell cell;
            auto den=BigInt(1).shift(prec);
            bool done=true;
            for (int i=0;i<3;i++) {
                auto b=(a.p[i]+n[i]*z+r*(u[i]+s*v[i])).c[0];
                if (compare((b.h-b.l).shift(bits),den)>0) done=false;
                cell[i]={Fraction(b.l,den),Fraction(b.h,den)};
            }
            if (done) return cell;
        }
    }
    Point point(const Pair& p) const {
        auto d=fill(D,p.T,p.D,2),z=fill(Z,p.T,p.D,2),r=fill(P,p.T,p.D,2);
        std::vector<Poly> h{d,z,r*p.E,r*p.S};
        auto [aa,bb]=shape(p,A,B);
        Real x=p.x;
        Poly w,g;
        if (sign(bb,x)) {
            w=-aa; g=bb;
        } else {
            auto ext=extend(x,rad(p));
            int degree=0;
            for (auto& c:h) degree=std::max(degree,c.degree());
            for (auto& c:h) c=fill(c,ext.t,ext.d,degree);
            x=ext.y; w=ext.w; g=ext.d;
        }
        std::vector<Poly> xyz;
        for (int i=0;i<3;i++)
            xyz.push_back((h[0]*a.p[i]+h[1]*n[i])*w+(h[2]*u[i]+h[3]*v[i])*g);
        xyz.push_back(h[0]*w);
        normalize(xyz,x);
        return Point(x,{xyz[0],xyz[1],xyz[2]},xyz[3]);
    }
    Point is_explicit(const Pair& p) const {
        // Where both root signs satisfy the equation, a linear term often gives s directly in Q(t). That avoids
        // an extension by the much larger elimination polynomial in s with all its side solutions.
        if (!p.t.exact_rational() && !p.s.exact_rational()) {
            for (auto g:{&B,&A}) if (g->size()==2) {
                int sense=sign((*g)[1],p.t);
                if (sense && !sign_at(f,*g,p)) {
                    Pair r{p.t,p.s,p.t,Poly::x(),1,-(*g)[0]*sense,(*g)[1]*sense};
                    return point(r);
                }
            }
        }
        return point(unite(f,p));
    }
    std::shared_ptr<TorusEdge> edge(Real t0,Real t1,Real s0,Real s1,int rank) const {
        return std::make_shared<TorusEdge>(TorusEdge{u,v,sector,behind,t0,t1,s0,s1,f,rank,a});
    }
};

// Rational separators between the distinct roots on one critical fiber. Choose the trial fiber so close that no
// root can pass such a separator.
std::vector<size_t> connections(const Biv& f,const std::vector<Pair>& row,
                                  const Real& bound,const Fraction& middle,size_t count) {
    if (!count) return {};
    if (row.empty()) throw std::logic_error("branch without end point");
    if (row.size()==1) return std::vector<size_t>(count,0);
    std::vector<Fraction> slices;
    auto left=compare(bound,Real(middle))<0;
    Real limit(middle);
    for (size_t j=1;j<row.size();++j) {
        auto s=between(row[j-1].s,row[j].s);
        slices.push_back(s);
        for (auto& x:isolate(fill_s(f,s))) {
            if (left ? compare(bound,x)<0 && compare(x,limit)<0 :
                        compare(x,bound)<0 && compare(limit,x)<0) limit=x;
        }
    }
    auto q=left ? between(bound,limit) : between(limit,bound);
    auto test=fiber(f,q);
    if (test.size()!=count) throw std::logic_error("incomplete projection");
    std::vector<size_t> out;
    size_t i=0;
    for (auto& p:test) {
        while (i<slices.size() && compare(p.s,Real(slices[i]))>0) ++i;
        out.push_back(i);
    }
    return out;
}

void append(std::vector<Real>& list,const Poly& p) {
    if (p.degree()<1) return;
    for (auto& x:isolate(p)) {
        if (compare(x,-1)<=0 || compare(x,1)>=0) continue;
        auto it=std::lower_bound(list.begin(),list.end(),x,
            [](auto& a,const Real& b) {return compare(a,b)<0;});
        if (it==list.end() || compare(*it,x)) list.insert(it,x);
    }
}
std::vector<Real> projection(const Biv& f) {
    std::vector<Real> list{-1,0,1};
    append(list,f.back());
    append(list,fill_s(f,-1));
    append(list,fill_s(f,1));
    auto d=resultant(f,ds(f));
    // Separate factors of different multiplicity. This limits the degree of the end point definitions under
    // symmetry and on degree loss.
    auto p=squarefree(d);
    while (p.degree()>0) {
        d=part_exact(d,p);
        auto h=gcd(d,p);
        auto factor=part_exact(p,h);
        // The roots of the leading coefficient have already been handled separately.
        append(list,part_exact(factor,gcd(factor,f.back())));
        p=h;
    }
    return list;
}
struct Key {
    bool behind;
    int sector;
    Real t,s;
};
struct Projection {
    std::vector<Real> bounds;
    std::vector<std::vector<Pair>> rows,samples;
    std::vector<std::vector<size_t>> left,right;
    explicit Projection(const Biv& f) : bounds(projection(f)) {
        for (auto& t:bounds) rows.emplace_back(fiber(f,t));
        for (size_t i=1;i<bounds.size();++i) {
            auto q=between(bounds[i-1],bounds[i]);
            auto& m=samples.emplace_back(fiber(f,q));
            left.push_back(connections(f,rows[i-1],bounds[i-1],q,m.size()));
            right.push_back(connections(f,rows[i],bounds[i],q,m.size()));
        }
    }
};
struct Graph {
    Slice out;
    std::vector<Key> keys;
    size_t point(const std::shared_ptr<Chart>& chart,const Pair& p,bool singular=false,bool times=false,bool edge=false) {
        const auto& k=*chart;
        Key h{k.behind,k.sector,p.t,p.s};
        if (!compare(h.s,1)) { h.s=-1; h.sector=(h.sector+1)%4; }
        if (!compare(h.t,1)) { h.t=-1; h.behind=!h.behind; }
        for (size_t i=0;i<keys.size();++i) {
            const auto& q=keys[i];
            if (h.behind==q.behind && h.sector==q.sector &&
                !compare(h.t,q.t) && !compare(h.s,q.s)) {
                auto& kn=out.knots[i];
                kn.singular|=singular; kn.turning_point|=times; kn.edge|=edge;
                return i;
            }
        }
        keys.push_back(h);
        EndPoint end([chart,p]{ return chart->is_explicit(p); },
                       [chart,p](int bits){ return chart->range(p,bits); });
        end.torus=std::make_shared<TorusParameter>(TorusParameter{k.a,k.u,k.v,k.sector,k.behind,p.t,p.s});
        out.knots.push_back({std::move(end),singular,times,edge});
        return keys.size()-1;
    }
    void grid_cell(std::shared_ptr<Chart> k,const Projection& project) {
        const auto& bounds=project.bounds;
        const auto& rows=project.rows;
        const auto none=size_t(-1);
        std::vector<std::vector<size_t>> ids;
        for (auto& row:rows) {
            auto& column=ids.emplace_back();
            for (auto& p:row) {
                if (!k->valid(p)) { column.push_back(none); continue; }
                bool times=!k->derived(p,true);
                bool sing=times && !k->derived(p,false) && out.type!=Type::tangent_circle;
                column.push_back(point(k,p,sing,times));
            }
        }
        for (size_t i=1;i<bounds.size();++i) {
            auto lo=bounds[i-1],hi=bounds[i];
            auto& sample_point=project.samples[i-1];
            if (sample_point.empty()) continue;
            auto& l=project.left[i-1];
            auto& h=project.right[i-1];
            for (size_t j=0;j<sample_point.size();++j) {
                auto& p=sample_point[j];
                if (!k->valid(p) || compare(p.s,1)==0) continue;
                auto a=ids[i-1][l[j]],b=ids[i][h[j]];
                if (a==none || b==none) throw std::logic_error("spurious branch at a real piece");
                auto edge=k->edge(lo,hi,rows[i-1][l[j]].s,rows[i][h[j]].s,int(j));
                if (!compare(edge->s0,edge->s1) && !compare(p.s,edge->s0)) {
                    // A fixed direction is a factor of every coefficient in t.
                    bool fixed_s=true;
                    auto g=k->f;
                    while (!g.empty()) {
                        if (sign(fill_t(g,0),p.s)) { fixed_s=false; break; }
                        g=dt(g);
                    }
                    if (fixed_s) edge->f.clear();
                }
                auto make=[k,j,lo,hi](const Fraction& x) {
                    if (compare(Real(x),lo)<=0 || compare(Real(x),hi)>=0)
                        throw std::out_of_range("outside the torus arc");
                    return k->point(fiber(k->f,x).at(j));
                };
                int sense=k->derived(p,true);
                out.arcs.push_back({a,b,lo,hi,make,k->sector+4*k->behind,int(j),
                                    sense ? sense : 1,{},k->u,edge,!sense});
            }
        }
    }
    void circle(const std::shared_ptr<Chart>& k,const Real& t,int sense,bool on_edge) {
        auto a=point(k,fixed(t,-1),false,false,on_edge);
        auto b=point(k,fixed(t,1),false,false,on_edge);
        auto make=[k,t](const Fraction& s) {
            if (compare(s,-1)<=0 || compare(s,1)>=0)
                throw std::out_of_range("outside the circle arc");
            return k->point(fixed(t,s));
        };
        out.arcs.push_back({a,b,-1,1,make,k->sector+4*k->behind,0,
                             sense ? sense : 1,{},k->u,k->edge(t,t,-1,1,0),!sense});
    }
};

bool coaxial(const Torus& a,const Partner& b) {
    auto d=std::get_if<Surface>(&b);
    if (!d) return true; // other positions already rejected in classify()
    auto n=three(a.axis);
    if (d->kind!=Kind::sphere && in(cross(n,three(d->axis)),cross(n,three(d->axis))).sign())
        return false;
    auto h=cross(n,difference(a.p,d->p));
    return d->kind==Kind::plane || !in(h,h).sign();
}
void parallels(Graph& g,const std::shared_ptr<Chart>& k,const Partner& b) {
    const auto& a=k->a;
    const auto D=k->D,Z=k->Z,P=k->P;
    Poly f,j,axial;
    BigInt M=1,H=0;
    if (auto d=std::get_if<Surface>(&b)) {
        auto m=three(d->axis);
        if (d->kind==Kind::plane) f=D*(in(m,three(a.p))-d->d)+Z*in(k->n,m);
        else {
            auto h=difference(a.p,d->p);
            f=P*P-D*D*(BigInt(d->r)*d->r);
            if (d->kind==Kind::sphere) f=f+D*D*in(h,h)+2*Z*D*in(h,k->n)+Z*Z*k->N;
        }
    } else if (auto t=std::get_if<Torus>(&b)) {
        auto h=difference(a.p,t->p);
        auto q=P*t->R.n-D*t->R.t;
        f=(q*q+(D*D*in(h,h)+2*Z*D*in(h,k->n)+Z*Z*k->N)*(t->R.n*t->R.n))*
             (t->r.n*t->r.n)-D*D*(t->r.t*t->r.t*t->R.n*t->R.n);
    } else {
        const auto& c=std::get<Cone>(b);
        auto m=three(c.axis);
        M=in(m,m); H=c.height;
        axial=D*in(difference(a.p,c.p),m)+Z*in(k->n,m);
        f=-axial*(BigInt(c.upper)-c.lower);
        j=(P-D*c.lower)*H;
        auto w=M.root_floor();
        if (!compare(w*w,M)) { f=f+j*w; j=0; }
    }
    auto norm=j.degree()<0 ? f : f*f-j*j*M;
    if (norm.degree()<0) throw std::logic_error("coincident meridians");
    for (auto& t:isolate(norm)) {
        if (compare(t,-1)<0 || compare(t,1)>=0 || sum(f,j,M,t)) continue;
        bool edge=false;
        if (H.sign()) {
            int l=sign(axial,t),u=sum(axial,-D*H,M,t);
            if (l<0 || u>0) continue;
            edge=!l || !u;
        }
        int sense=-sum(derivative(f),derivative(j),M,t);
        auto chart=k;
        for (int i=0;i<4;i++) {
            g.circle(chart,t,sense,edge);
            if (i<3) chart=std::make_shared<Chart>(a,k->behind,i+1,chart->v,around(chart->u));
        }
    }
}
} // namespace

Slice cut(const Torus& a,const Partner& b) {
    if (auto d=std::get_if<Surface>(&b); d && d->kind==Kind::torus)
        return cut(a,Torus{d->p,d->axis,d->R,d->r});
    Graph g;
    g.out.type=category(a,b).type;
    if (g.out.type==Type::empty || g.out.type==Type::together || g.out.type==Type::unsupported)
        return g.out;
    auto n=three(a.axis),u=base(n),v=simplify(cross(n,u));
    bool coax=coaxial(a,b);
    for (int i=0;i<(coax?1:2);i++) {
        for (bool behind:{false,true}) {
            auto k=std::make_shared<Chart>(a,behind,i,u,v);
            if (coax) parallels(g,k,b);
            else {
                k->equation(std::get<Surface>(b));
                if (k->f.size()<=1) continue;
                // The opposite azimuth chart only flips the sign of one term in the root form and has the same
                // projection.
                Projection project(k->f);
                g.grid_cell(k,project);
                auto opposite=std::make_shared<Chart>(a,behind,i+2,around(u),around(v));
                opposite->equation(std::get<Surface>(b));
                g.grid_cell(opposite,project);
            }
        }
        auto w=around(u); u=v; v=w;
    }
    connect(g.out);
    if (g.out.knots.empty()) throw std::logic_error("empty graph for a non-empty class");
    return std::move(g.out);
}
} // namespace revolution
