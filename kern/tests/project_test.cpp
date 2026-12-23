// Test of the project (project.h):
//   1. threads: the stress project (api/stress_project.h) with 1, 2 and 4 threads: all outcomes (meshes, masses, boxes,
//      names, clashes, also after changes) bit for bit equal;
//   2. instances: with and without instances bit for bit equal (without = every element built on its own);
//   3. an instance against a copy built in its place (the translation in the recipe): same volume, area and box and
//      the same verdicts on touching and overlapping (with and without chamfers);
//   4. an oblique row (30 degrees, shared frame): end to end is free (touching), half a mm inside overlaps;
//   5. threads::for_all: every task exactly once, an error comes back with the smallest index, tasks that ask for
//      parallel work themselves, never more threads than asked, and the pool starts again after stop().
//   wkern_project_proef        exits with code 1 on a deviation
#include "project.h"
#include "stress_project.h"
#include "core/threads.h"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

using namespace concrete;

namespace {
int errors=0;
void report(bool ok,const std::string& what) {
    std::printf("  %s %s\n",ok?"ok  ":"ERROR",what.c_str());
    if (!ok) ++errors;
}

struct Printout {
    std::uint64_t h=1469598103934665603ull;
    void bytes(const void* p,std::size_t n) {
        auto c=static_cast<const unsigned char*>(p);
        for (std::size_t i=0;i<n;++i) { h^=c[i]; h*=1099511628211ull; }
    }
    void text(const std::string& s) { bytes(s.data(),s.size()); bytes("\0",1); }
    template<class T> void row(const std::vector<T>& v) { const std::uint64_t n=v.size(); bytes(&n,sizeof n); if (n) bytes(v.data(),n*sizeof(T)); }
    void number(double x) { bytes(&x,sizeof x); }
    void point(P p) { number(p.x); number(p.y); number(p.z); }
};

void printout(Printout& a,const Project& p,const std::vector<Project::Pair>& pairs) {
    for (int i=0;i<p.count();++i) {
        a.text(p.name(i));
        const std::string f=p.error(i);
        a.text(f);
        if (!f.empty()) continue;
        const Display& w=p.display(i);
        a.row(w.points); a.row(w.normals); a.row(w.triangles);
        for (auto& r:w.edges) a.row(r.points);
        const Mass m=p.mass(i);
        a.number(m.volume); a.number(m.area); a.point(m.centroid);
        for (auto& row:m.inertia) for (double x:row) a.number(x);
        const Box d=p.box(i);
        a.point(d.low); a.point(d.high);
        for (auto& n:p.model(i).face_names()) a.text(n);
        for (auto& n:p.model(i).edge_names()) a.text(n);
    }
    for (auto& x:pairs) { a.bytes(&x.a,sizeof x.a); a.bytes(&x.b,sizeof x.b); const int o=int(x.verdict); a.bytes(&o,sizeof o); a.text(x.reason); }
}

// The stress project, three changes, and the fingerprint after every step.
std::uint64_t series(int threads,bool instances,int n,double distinct) {
    wkern::threads::set(threads);
    Project p;
    Project::Setting inst;
    inst.instances=instances;
    p.setting(inst);
    stress::Options o;
    o.n=n;
    o.distinct=distinct;
    stress::make(p,o);
    Printout a;
    printout(a,p,p.collisions());
    p.set_kind_parameter("culvert2","haunch",180);
    printout(a,p,p.collisions());
    p.set_parameter("k1","L",1500.5);
    p.set_parameter("w2","L",2999.999);
    printout(a,p,p.collisions());
    Placement pl=p.placement(p.index("k0"));
    pl.translation.y-=0.5; // k0 shifts half a mm away from k1: separate, still no overlap
    p.displace("k0",pl);
    printout(a,p,p.collisions());
    return a.h;
}

// A culvert with a translation (ox, oy, oz) in the recipe: the copy built in its place. With or without
// haunches and chamfer (without: primitive min opening, then the exact kernel decides an overlap too).
std::string culvert_on_place(double ox,double oy,double oz,bool slanted) {
    auto g=[](double x) { char b[40]; std::snprintf(b,sizeof b,"%.3f",x); return std::string(b); };
    return "{\"name\":\"culvert\",\"parameters\":{\"B\":2000,\"H\":1500,\"wall\":200,\"L\":1000,\"haunch\":150,"
           "\"ox\":"+g(ox)+",\"oy\":"+g(oy)+",\"oz\":"+g(oz)+"},\"ops\":["
           "[\"base\",[\"box\",[\"=ox\",\"=oy\",\"=oz\"],[\"=B+2*wall\",\"=L\",\"=H+2*wall\"]]],"
           "[\"subtract\",[\"box\",[\"=ox+wall\",\"=oy-10\",\"=oz+wall\"],[\"=B\",\"=L+20\",\"=H\"]]]"+
           std::string(slanted?",[\"chamfer\",{\"kind\":\"edges\",\"list\":[]},\"=haunch\"],"
                              "[\"chamfer\",{\"kind\":\"edges\",\"list\":[]},20]":"")+"],"
           "\"tree\":[{\"name\":\"culvert\"},{\"name\":\"opening\"}"+
           std::string(slanted?",{\"name\":\"haunches\",\"references\":[\"opening/*|opening/*\"]},"
                              "{\"name\":\"rim\",\"references\":[\"culvert/left|culvert/top\",\"culvert/right|culvert/top\"]}":"")+"]}";
}

const char* verdict(Project::Verdict o) {
    return o==Project::Verdict::loose?"free":o==Project::Verdict::overlap?"overlap":"undecided";
}
} // namespace

int main() {
    try {
        std::printf("1. threads (stress project, 150 elements, four steps)\n");
        const std::uint64_t one=series(1,true,150,0.3);
        const std::uint64_t two=series(2,true,150,0.3);
        const std::uint64_t four=series(4,true,150,0.3);
        report(one==two && one==four,"1, 2 and 4 threads bit for bit equal ("+std::to_string(one)+")");

        std::printf("2. instances\n");
        const std::uint64_t without=series(4,false,150,0.3);
        report(without==one,"with and without instances bit for bit equal");

        std::printf("3. instance against a copy in its place\n");
        wkern::threads::set(4);
        // y: 0 (a), 1000 (b, end to end with a), 1999.5 (c, half a mm inside b).
        const double ys[3]={0,1000,1999.5};
        for (int slanted=1;slanted>=0;--slanted) {
            Project inst,copy;
            inst.kind("culvert",Model::read(culvert_on_place(0,0,0,slanted)));
            for (int i=0;i<3;++i) {
                const std::string n=std::string(1,char('a'+i));
                inst.place(n,"culvert",{{0,ys[i],0}});
                copy.kind(n,Model::read(culvert_on_place(0,ys[i],0,slanted)));
                copy.place(n,n,{});
            }
            report(inst.num_shapes()==1 && copy.num_shapes()==3,"one shape for three instances, three for the copies");
            bool equal=true;
            for (int i=0;i<3;++i) {
                const Mass a=inst.mass(i),b=copy.mass(i);
                const Box x=inst.box(i),y=copy.box(i);
                equal=equal && a.volume==b.volume && a.area==b.area && x.low.x==y.low.x && x.low.y==y.low.y &&
                       x.low.z==y.low.z && x.high.x==y.high.x && x.high.y==y.high.y && x.high.z==y.high.z &&
                       inst.box_exact(i) && copy.box_exact(i);
            }
            report(equal,"volume, area and exact box bit for bit equal");
            const auto pi=inst.collisions(),pk=copy.collisions();
            std::string ti,tk;
            for (auto& p:pi) ti+=inst.name(p.a)+inst.name(p.b)+"="+verdict(p.verdict)+" ";
            for (auto& p:pk) tk+=copy.name(p.a)+copy.name(p.b)+"="+verdict(p.verdict)+" ";
            // With chamfers: the cores (raw shape minus the zones of the edge operations) overlap.
            report(ti==tk && ti=="ab=free bc=overlap ",
                 std::string(slanted?"with":"without")+" chamfers, verdicts equal: "+ti+"/ "+tk);
        }

        std::printf("4. oblique row (30 degrees about z, shared frame)\n");
        Project slanted;
        slanted.kind("culvert",Model::read(culvert_on_place(0,0,0,false)));
        for (int i=0;i<3;++i) {
            Placement p;
            p.translation={5000,ys[i],0};
            p.axis={0,0,1};
            p.degrees=30;
            slanted.place(std::string(1,char('a'+i)),"culvert",p);
        }
        Placement loose;
        loose.translation={0,0,0};
        slanted.place("straight","culvert",loose);
        std::string ts;
        for (auto& p:slanted.collisions()) ts+=slanted.name(p.a)+slanted.name(p.b)+"="+verdict(p.verdict)+" ";
        // The oblique boxes in world axes all three overlap; in the shared frame a and c are free.
        report(ts=="ab=free ac=free bc=overlap ","end to end free, half a mm inside overlap: "+ts);
        report(!slanted.box_exact(0) && slanted.box_exact(3),"oblique box generous (filter), straight box exact");

        std::printf("5. threads::for_all\n");
        wkern::threads::set(4);
        std::vector<std::atomic<int>> times(1000);
        for (auto& k:times) k=0;
        wkern::threads::before(times.size(),[&](std::size_t i) { ++times[i]; });
        bool once=true;
        for (auto& k:times) once=once && k==1;
        report(once,"1000 tasks, each exactly once");
        std::string caught;
        try {
            wkern::threads::before(100,[&](std::size_t i) {
                if (i==37 || i==91) throw std::runtime_error("task "+std::to_string(i));
            });
        } catch (const std::exception& e) { caught=e.what(); }
        report(caught=="task 37","error with the smallest index: "+caught);
        std::atomic<int> busy{0},most{0},done{0};
        for (int round=0;round<50;++round) {
            wkern::threads::for_all(6,[&](std::size_t) {
                wkern::threads::for_all(7,[&](std::size_t) {
                    const int k=++busy;
                    for (int m=most;k>m && !most.compare_exchange_weak(m,k);) {}
                    wkern::threads::for_all(5,[&](std::size_t) { ++done; });
                    --busy;
                });
            });
            if (round%10==0) wkern::threads::stop();
        }
        report(done==50*6*7*5 && most<=4,"three levels deep, five times stopped: "+std::to_string(done)+" tasks, at most 4 at once");
        caught.clear();
        try {
            wkern::threads::for_all(4,[&](std::size_t i) {
                wkern::threads::for_all(20,[&](std::size_t k) {
                    if (i>=1 && k>=3) throw std::runtime_error(std::to_string(i)+"/"+std::to_string(k));
                });
            });
        } catch (const std::exception& e) { caught=e.what(); }
        report(caught=="1/3","error out of nested work: "+caught);
    } catch (const std::exception& e) {
        std::printf("ERROR: %s\n",e.what());
        return 1;
    }
    std::printf(errors?"%d deviation(s)\n":"test passed\n",errors);
    return errors?1:0;
}
