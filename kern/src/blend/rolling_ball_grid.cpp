#include "blend/rolling_ball_chart.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <utility>
#include <vector>
#include "core/libm.h"

// A face of revolution laid on the cells of a grid of meridians and parallels. A face that goes round its surface in both ways (a
// ball or a ring with small openings, a pipe bend) is bounded by nothing in the plane of the parameters: it is what lies outside its
// edges. Every cell of a grid is bounded, so what the face has in it is too. The edges are cut where they cross the lines of the
// grid; inside a cell the pieces are joined along its rim (Weiler and Atherton 1977, Hidden surface removal using polygon area
// sorting): from where an edge leaves the cell, with the face to the left, on to where the next one comes in. See
// proeven/kern/literatuur/sewing.md, section "Faces that go all the way round".
namespace wkern::rolling_ball {
namespace {
constexpr int quarters=4; // meridians, and on a torus parallels
constexpr double quarter=pi/2;
constexpr double least_room=1e-6; // between a line of the grid and the nearest vertex, or the turning point of an edge

double cyclic(double a,double from,double period) { const double x=std::fmod(a-from,period); return x<0?x+period:x; }
// The middles between successive values, those with most room first.
std::vector<double> middles(std::vector<double> x) {
    std::stable_sort(x.begin(),x.end());
    std::vector<std::pair<double,double>> gap;
    for (std::size_t i=1;i<x.size();++i) gap.push_back({x[i-1]-x[i],(x[i-1]+x[i])/2});
    std::stable_sort(gap.begin(),gap.end(),[](auto& a,auto& b) { return a.first<b.first; });
    require(!gap.empty() && -gap.front().first>2*least_room,"the vertices of a round face leave no room for a seam between them");
    std::vector<double> r;
    for (auto& g:gap) r.push_back(g.second);
    return r;
}
// The same for lines a quarter turn apart: the angle of the first.
std::vector<double> quarter_middles(std::vector<double> x) {
    for (double& a:x) a=cyclic(a,0,quarter);
    x.push_back(*std::min_element(x.begin(),x.end())+quarter);
    return middles(std::move(x));
}

class Grid {
public:
    Grid(const Piece& s,const Avoid* avoid):d_(s.d),loops_(s.loops),side_(side_of_edges(s)),sense_(s.sense) {
        require(d_.kind!=Surface::torus || d_.R>d_.r,"a face that covers a torus that cuts its own axis");
        for (auto& l:loops_) for (auto& k:l) for (P p:{k.p.front(),k.p.back()}) require(!pole(d_,p),
            d_.kind==Surface::cone?"the apex of a cone lies on an edge of a face that goes all the way round it":
                                   "a pole of a sphere lies on an edge of a face that goes all the way round it");
        if (side_<0) for (auto& l:loops_) l=nurbs::times(std::move(l));
        meridians(avoid);
        parallels();
        cut();
    }
    std::vector<Piece> faces() {
        std::vector<std::vector<Event>> events;
        for (int c=0;c<quarters*rows();++c) events.push_back(events_of(c));
        spread();
        std::vector<Piece> r;
        for (int c=0;c<quarters*rows();++c) {
            auto loops=joined(c,events[std::size_t(c)]);
            if (loops.empty()) continue;
            for (auto& f:by_outer_loop(surface(c),sense_,loops,u_[std::size_t(column(c))]+quarter/2,1)) {
                if (side_<0) for (auto& l:f.loops) l=nurbs::times(std::move(l));
                r.push_back(std::move(f));
            }
        }
        return r;
    }

private:
    struct Crossing { P p; UV at; bool on_meridian; int line; };
    // A part of a loop inside one cell, from one crossing to another (-1: a whole loop that crosses nothing).
    struct Run { nurbs::Loop curves; int from=-1,to=-1,cell=0; };
    // Where a run comes into its cell or leaves it. at: along the rim, a side to every unit, counterclockwise from the lower left.
    struct Event { double at; int run; bool enters; };

    bool torus() const { return d_.kind==Surface::torus; }
    int rows() const { return torus()?quarters:int(v_.size())-1; }
    int column(int c) const { return c%quarters; }
    int row(int c) const { return c/quarters; }
    double top_of(int r) const { return torus()?v_[std::size_t(r)]+quarter:v_[std::size_t(r)+1]; }
    double value(UV q,int axis) const { return axis?q.v:q.u; }
    // With the seam of the tube angle opposite cell c.
    Surface surface(int c) const {
        Surface d=d_;
        if (torus()) d.v0=v_[std::size_t(row(c))]+quarter/2;
        return d;
    }

    // The values an edge takes at its ends, at its inner knots and where it turns back.
    void special(const Curve& k,int axis,std::vector<double>& out) const {
        P c,n;
        if (!circular_arc(k,c,n))
            for (double t:k.k) if (t>0 && t<1) out.push_back(value(param(d_,k(t)),axis));
        for (double x:turns(d_,k,axis,value(param(d_,k(0)),axis))) out.push_back(x);
    }
    // Along an edge, both parameters without jumps.
    std::vector<UV> samples(const Curve& k) const {
        int cells=0;
        for (std::size_t j=1;j<k.k.size();++j) cells+=k.k[j]>k.k[j-1];
        const int m=std::max(64,8*cells);
        std::vector<UV> r;
        for (int i=0;i<=m;++i) {
            UV q=param(d_,k(double(i)/m));
            if (i) { q.u=rotate_at(q.u,r.back().u); if (torus()) q.v=rotate_at(q.v,r.back().v); }
            r.push_back(q);
        }
        return r;
    }
    template<class F> void every_edge(F f) const { for (auto& l:loops_) for (auto& k:l) f(k); }

    void meridians(const Avoid* avoid) {
        std::vector<double> x;
        double v0=1e300,v1=-1e300;
        every_edge([&](const Curve& k) {
            special(k,0,x);
            for (auto& q:samples(k)) { v0=std::min(v0,q.v); v1=std::max(v1,q.v); }
        });
        const auto free=quarter_middles(std::move(x));
        double first=free.front();
        for (double a:free) {
            bool avoided=false;
            for (int i=0;i<quarters;++i) avoided=avoided || meridian_avoided(d_,a+i*quarter,v0,v1,avoid);
            if (!avoided) { first=a; break; }
        }
        for (int i=0;i<quarters;++i) u_.push_back(first+i*quarter);
    }
    // Also away from where the edges cross the meridians: no edge runs through a corner of the grid.
    void parallels() {
        std::vector<double> x;
        every_edge([&](const Curve& k) {
            special(k,1,x);
            for (auto& c:crossings(k,0)) x.push_back(param(d_,k(c.t)).v);
        });
        if (torus()) {
            const double first=quarter_middles(std::move(x)).front();
            for (int i=0;i<quarters;++i) v_.push_back(first+i*quarter);
            return;
        }
        const auto [lo,hi]=std::minmax_element(x.begin(),x.end());
        const double a=*lo,b=*hi,past=1+(b-a);
        // Round a pole or apex a row without edges: such a cell is a complete patch, and only that may have a vertex there.
        if (d_.kind==Surface::sphere) {
            const double low=(a-pi/2)/2,high=(b+pi/2)/2;
            v_={-pi/2,low,high,pi/2};
            if (high-low>2*pi/3) {
                const double third=(high-low)/3;
                std::vector<double> in{low+third,high-third};
                for (double y:x) if (y>in[0] && y<high-third) in.push_back(y);
                v_.insert(v_.begin()+2,middles(std::move(in)).front());
            }
        } else if (d_.kind==Surface::cone) {
            const double apex=-d_.r/dmath::tan(d_.angle);
            require(apex>b || apex<a,"a face on both sides of the apex of its cone");
            v_=apex>b?std::vector<double>{a-past,(b+apex)/2,apex}:std::vector<double>{apex,(a+apex)/2,b+past};
        } else v_={a-past,b+past};
    }

    struct At { double t; int line; };
    // Where edge k crosses the meridians (axis 0) or the parallels (1), in rising order.
    std::vector<At> crossings(const Curve& k,int axis) const {
        std::vector<At> r;
        const auto s=samples(k);
        const auto& lines=axis?v_:u_;
        const bool round=!axis || torus();
        const double m=double(s.size()-1);
        for (std::size_t i=1;i<s.size();++i) for (std::size_t j=0;j<lines.size();++j) {
            const double a=value(s[i-1],axis),b=value(s[i],axis),line=round?rotate_at(lines[j],(a+b)/2):lines[j];
            if ((a<line)==(b<line)) continue;
            double t0=double(i-1)/m,t1=double(i)/m;
            for (int it=0;it<80;++it) {
                const double t=(t0+t1)/2,x=value(param(d_,k(t)),axis);
                if (((round?rotate_at(x,line):x)<line)==(a<line)) t0=t; else t1=t;
            }
            r.push_back({(t0+t1)/2,int(j)});
        }
        std::stable_sort(r.begin(),r.end(),[](const At& a,const At& b) { return a.t<b.t; });
        return r;
    }
    // The loops cut into runs, each inside one cell.
    void cut() {
        std::vector<P> anchor;
        if (d_.kind==Surface::cylinder) for (double u:u_) anchor.push_back(at(d_,{u,0}));
        for (auto& l:loops_) {
            Run run;
            const std::size_t first=runs_.size();
            for (auto& k:l) {
                std::vector<At> c=crossings(k,0);
                const std::size_t meridians=c.size();
                for (auto& x:crossings(k,1)) c.push_back({x.t,x.line+quarters});
                std::inplace_merge(c.begin(),c.begin()+std::ptrdiff_t(meridians),c.end(),[](const At& a,const At& b) { return a.t<b.t; });
                std::vector<double> ts{0};
                std::vector<P> anchors;
                for (auto& x:c) { ts.push_back(x.t); if (!anchor.empty()) anchors.push_back(anchor[std::size_t(x.line)]); }
                ts.push_back(1);
                const auto parts=cut_at(d_,k,ts,anchors);
                for (std::size_t i=0;i<parts.size();++i) {
                    run.curves.push_back(parts[i]);
                    if (i==c.size()) break;
                    const bool on_meridian=c[i].line<quarters;
                    const int line=on_meridian?c[i].line:c[i].line-quarters;
                    const P p=parts[i].p.back();
                    UV q=param(d_,p);
                    (on_meridian?q.u:q.v)=(on_meridian?u_:v_)[std::size_t(line)];
                    crossing_.push_back({p,q,on_meridian,line});
                    run.to=int(crossing_.size())-1;
                    runs_.push_back(std::move(run));
                    run=Run{{},int(crossing_.size())-1};
                }
            }
            if (runs_.size()==first) runs_.push_back(std::move(run)); // crosses nothing
            else { // what is left runs on into the first
                auto& begin=runs_[first];
                run.curves.insert(run.curves.end(),begin.curves.begin(),begin.curves.end());
                run.to=begin.to;
                begin=std::move(run);
            }
        }
        for (auto& r:runs_) r.cell=cell_of(param(d_,r.curves.front()(.5)));
        inside_.assign(std::size_t(quarters)*(v_.size()),-1);
    }
    int cell_of(UV q) const {
        const int c=std::min(quarters-1,int(cyclic(q.u,u_[0],2*pi)/quarter));
        if (torus()) return c+quarters*std::min(quarters-1,int(cyclic(q.v,v_[0],2*pi)/quarter));
        const int r=int(std::upper_bound(v_.begin(),v_.end(),q.v)-v_.begin())-1;
        return c+quarters*std::clamp(r,0,rows()-1);
    }

    // The corners of the grid, as a number: the meridian and the parallel.
    int corner(int c,int i) const {
        const int u=(column(c)+(i==1 || i==2))%quarters,v=row(c)+(i>=2);
        return u+quarters*(torus()?v%quarters:v);
    }
    bool at_pole(int parallel) const {
        if (d_.kind==Surface::sphere) return parallel==0 || parallel==rows();
        return d_.kind==Surface::cone && std::abs(d_.r+v_[std::size_t(parallel)]*dmath::tan(d_.angle))<=1e-12*(1+std::abs(d_.r));
    }
    P point(int corner) const {
        const int line=corner/quarters;
        const double v=v_[std::size_t(line)];
        if (at_pole(line)) return d_.o+d_.z*(d_.kind==Surface::cone?v:line?d_.r:-d_.r);
        return at(d_,{u_[std::size_t(corner%quarters)],v});
    }
    double along_rim(int c,const Crossing& x) const {
        const double u=std::clamp(cyclic(x.at.u,u_[std::size_t(column(c))]-quarter,2*pi)/quarter-1,0.,1.);
        const double v0=v_[std::size_t(row(c))],height=top_of(row(c))-v0;
        const double v=std::clamp(torus()?cyclic(x.at.v,v0-quarter,2*pi)/quarter-1:(x.at.v-v0)/height,0.,1.);
        if (x.on_meridian) {
            if (x.line==(column(c)+1)%quarters) return 1+v;
            require(x.line==column(c),"an edge of a round face crosses a seam it does not reach");
            return 4-v;
        }
        if (x.line==row(c)) return u;
        require(x.line==(torus()?(row(c)+1)%quarters:row(c)+1),"an edge of a round face crosses a seam it does not reach");
        return 3-u;
    }
    // The runs through a cell in order along its rim, and which corners of the cell they leave inside the face.
    std::vector<Event> events_of(int c) {
        std::vector<Event> e;
        for (std::size_t r=0;r<runs_.size();++r) if (runs_[r].cell==c && runs_[r].from>=0) {
            e.push_back({along_rim(c,crossing_[std::size_t(runs_[r].to)]),int(r),false});
            e.push_back({along_rim(c,crossing_[std::size_t(runs_[r].from)]),int(r),true});
        }
        std::stable_sort(e.begin(),e.end(),[](const Event& a,const Event& b) { return a.at<b.at; });
        for (std::size_t i=0;i<e.size();++i) require(e[i].enters!=e[(i+1)%e.size()].enters,
            "the edges of a round face cross each other, or run the wrong way round");
        for (int i=0;i<4 && !e.empty();++i) {
            const auto next=std::find_if(e.begin(),e.end(),[&](const Event& x) { return x.at>i; });
            know(corner(c,i),(next==e.end()?e.front():*next).enters);
        }
        return e;
    }
    bool know(int corner,bool in) {
        auto& s=inside_[std::size_t(corner)];
        if (s==int(in)) return false;
        require(s<0,"the edges of a round face do not bound one side of it");
        s=in;
        return true;
    }
    // Along a line of the grid the face goes on until an edge crosses it.
    void spread() {
        std::vector<char> crossed_up(inside_.size()),crossed_on(inside_.size()); // the meridian above a corner, the parallel after it
        for (auto& x:crossing_) {
            const int c=cell_of(x.at);
            if (x.on_meridian) crossed_up[std::size_t(x.line+quarters*row(c))]=1;
            else crossed_on[std::size_t(column(c)+quarters*x.line)]=1;
        }
        // No edge crosses the grid: every loop lies in a cell. The face is outside them, unless one of them goes round it.
        if (crossing_.empty()) {
            bool all_round=true;
            for (auto& r:runs_) all_round=all_round && !goes_round(r);
            know(0,all_round);
        }
        for (bool more=true;more;) {
            more=false;
            for (int c=0;c<int(inside_.size());++c) {
                const int on=c%quarters+1<quarters?c+1:c+1-quarters,up=torus()?(c+quarters)%int(inside_.size()):c+quarters;
                auto same=[&](int a,int b) {
                    const int in=std::max(inside_[std::size_t(a)],inside_[std::size_t(b)]);
                    if (in<0) return;
                    const bool x=know(a,in>0),y=know(b,in>0);
                    more=more || x || y;
                };
                if (!crossed_on[std::size_t(c)]) same(c,on);
                if (up<int(inside_.size()) && !crossed_up[std::size_t(c)]) same(c,up);
            }
        }
        for (int c=0;c<int(inside_.size());++c) require(inside_[std::size_t(c)]>=0,"the edges of a round face do not bound one side of it");
        if (d_.kind==Surface::cylinder || d_.kind==Surface::cone) for (int line:{0,rows()})
            require(at_pole(line) || !inside_[std::size_t(line*quarters)],
                    d_.kind==Surface::cone?"a face without an end along its cone":"a face without an end along its cylinder");
    }
    bool goes_round(const Run& r) const {
        const double mid=u_[std::size_t(column(r.cell))]+quarter/2;
        const Surface d=surface(r.cell);
        double area=0;
        UV before{};
        bool first=true;
        for (auto& k:r.curves) for (int i=0;i<=16;++i) {
            UV q=param(d,k(i/16.));
            q.u=rotate_at(q.u,mid);
            if (!first) area+=before.u*q.v-q.u*before.v;
            before=q; first=false;
        }
        return area>0;
    }

    // The rim of cell c from one place on it to another, counterclockwise. p and q: the points there.
    void go(int c,double from,P p,double to,P q,nurbs::Loop& out) const {
        const Surface d=surface(c);
        auto side=[&](int i,P a,P b) {
            const int parallel=row(c)+(i==2);
            if (i%2) { out.push_back(meridian(d,a,b)); return; }
            if (!torus() && at_pole(parallel)) return;
            if (i) std::swap(a,b);
            Curve k=arc(d_.o+d_.z*dot(a-d_.o,d_.z),d_.z,a,b); // always with rising angle, like the meridians
            out.push_back(i?nurbs::times(std::move(k)):std::move(k));
        };
        int i=int(std::floor(from));
        for (;i+1<to;++i) { const P next=point(corner(c,(i+1)%4)); side(i%4,p,next); p=next; }
        side(i%4,p,q);
    }
    std::vector<nurbs::Loop> joined(int c,const std::vector<Event>& e) const {
        std::vector<nurbs::Loop> loops;
        std::vector<char> used(runs_.size());
        for (auto& start:e) {
            if (!start.enters || used[std::size_t(start.run)]) continue;
            nurbs::Loop loop;
            for (int r=start.run;!used[std::size_t(r)];) {
                used[std::size_t(r)]=1;
                const Run& run=runs_[std::size_t(r)];
                loop.insert(loop.end(),run.curves.begin(),run.curves.end());
                const auto out=std::find_if(e.begin(),e.end(),[&](const Event& x) { return x.run==r && !x.enters; });
                const auto in=out+1==e.end()?e.begin():out+1;
                r=in->run;
                go(c,out->at,crossing_[std::size_t(run.to)].p,in->at+(in->at<out->at?4:0),
                   crossing_[std::size_t(runs_[std::size_t(r)].from)].p,loop);
            }
            loops.push_back(std::move(loop));
        }
        if (e.empty() && inside_[std::size_t(corner(c,0))]) {
            const P p=point(corner(c,0));
            nurbs::Loop rim;
            go(c,0,p,4,p,rim);
            loops.push_back(std::move(rim));
        }
        for (auto& r:runs_) if (r.cell==c && r.from<0) loops.push_back(r.curves);
        return loops;
    }

    Surface d_;
    std::vector<nurbs::Loop> loops_; // with the face to the left in the plane of the parameters
    int side_;
    bool sense_;
    std::vector<double> u_,v_; // the meridians and parallels; the last parallels of a sphere and a cone may be poles
    std::vector<Crossing> crossing_;
    std::vector<Run> runs_;
    std::vector<int> inside_; // per corner of the grid: 1 inside the face, 0 outside, -1 not known yet
};
}

std::vector<Piece> part_grid(const Piece& s,const Avoid* avoid) { return Grid(s,avoid).faces(); }
}
