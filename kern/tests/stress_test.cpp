// Stress test of the project: a synthetic precast project of n elements (api/stress_project.h).
//
//   wkern_zwaar [--n 1000] [--threads 8] [--unique 0.1] [--plain] [--no-instances] [--no-index]
//               [--no-clashes] [--check D] [--json path]
//
// Measures: the full build (with the times per step of the models), the memory (peak), the mesh per shape, the
// clashes (pairs, candidates, exact comparisons), hit() (200 rays), and three changes: a parameter of a kind
// (all instances follow), an own parameter of one element, and a displacement. --plain: without the three
// techniques (no instances, no index, one thread), for comparison. --check D: everything with one thread and
// with D threads, and a fingerprint of all outcomes (meshes, masses, boxes, clashes): must be bit for bit equal
// (otherwise code 1).
#include "project.h"
#include "stress_project.h"
#include "core/threads.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef PSAPI_VERSION
#define PSAPI_VERSION 2
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

using namespace concrete;
using Clock=std::chrono::steady_clock;

namespace {
double ms_since(Clock::time_point t0) { return std::chrono::duration<double,std::milli>(Clock::now()-t0).count(); }

// Peak of the working set of the process in MiB.
double peak_mib() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS m{};
    if (K32GetProcessMemoryInfo(GetCurrentProcess(),&m,sizeof m)) return double(m.PeakWorkingSetSize)/1048576.0;
    return 0;
#else
    rusage r{};
    getrusage(RUSAGE_SELF,&r);
#ifdef __APPLE__
    return double(r.ru_maxrss)/1048576.0;
#else
    return double(r.ru_maxrss)/1024.0;
#endif
#endif
}

struct Printout {
    std::uint64_t h=1469598103934665603ull;
    void bytes(const void* p,std::size_t n) {
        auto c=static_cast<const unsigned char*>(p);
        for (std::size_t i=0;i<n;++i) { h^=c[i]; h*=1099511628211ull; }
    }
    void text(const std::string& s) { bytes(s.data(),s.size()); bytes("\0",1); }
    template<class T> void row(const std::vector<T>& v) { const std::uint64_t n=v.size(); bytes(&n,sizeof n); if (n) bytes(v.data(),v.size()*sizeof(T)); }
    void number(double x) { bytes(&x,sizeof x); }
    void point(P p) { number(p.x); number(p.y); number(p.z); }
};

// Everything the project delivers, per element (so the meshes of instances several times).
std::uint64_t printout(const Project& p,const std::vector<Project::Pair>& pairs) {
    Printout a;
    for (int i=0;i<p.count();++i) {
        a.text(p.name(i));
        const std::string f=p.error(i);
        a.text(f);
        if (!f.empty()) continue;
        const Display& w=p.display(i);
        a.row(w.points); a.row(w.normals); a.row(w.triangles);
        for (auto& v:w.faces) { a.bytes(&v.id,sizeof v.id); a.bytes(&v.first,sizeof v.first); a.bytes(&v.count,sizeof v.count); a.point(v.inner); }
        for (auto& r:w.edges) { a.bytes(&r.id,sizeof r.id); a.row(r.points); }
        const Mass m=p.mass(i);
        a.number(m.volume); a.number(m.area); a.point(m.centroid);
        for (auto& row:m.inertia) for (double x:row) a.number(x);
        const Box d=p.box(i);
        a.point(d.low); a.point(d.high);
        for (auto& n:p.model(i).face_names()) a.text(n);
    }
    for (auto& x:pairs) { a.bytes(&x.a,sizeof x.a); a.bytes(&x.b,sizeof x.b); const int o=int(x.verdict); a.bytes(&o,sizeof o); a.text(x.reason); }
    return a.h;
}

struct FlatPattern {
    double ms_build=0,ms_collision=0,ms_touch=0,ms_kind=0,ms_element=0,ms_displace=0,ms_collision2=0,peak=0;
    int shapes=0,built_kind=0,built_element=0,triangles=0,touch_hits=0;
    Project::Measurement build,collision,collision2;
    double mesh_ms_per_shape=0,triangles_per_shape=0;
    std::uint64_t fingerprint=0;
    int errors=0;
    std::string first_error;
    std::string examples; // pairs that are not free
};

FlatPattern rotate(const stress::Options& z,const Project::Setting& inst,bool collisions) {
    FlatPattern u;
    Project p;
    p.setting(inst);
    stress::make(p,z);
    auto t0=Clock::now();
    p.compute();
    u.ms_build=ms_since(t0);
    u.build=p.measurement();
    u.shapes=p.num_shapes();
    u.peak=peak_mib();
    std::vector<std::uint64_t> seen;
    for (int i=0;i<p.count();++i) {
        const std::string f=p.error(i);
        if (!f.empty()) { if (!u.errors++) u.first_error=p.name(i)+": "+f; continue; }
        const std::uint64_t v=p.shape(i);
        if (std::find(seen.begin(),seen.end(),v)!=seen.end()) continue;
        seen.push_back(v);
        u.triangles+=int(p.display(i).triangles.size()/3);
    }
    if (!seen.empty()) {
        u.mesh_ms_per_shape=u.build.model.ms_mesh/double(u.build.model.named?u.build.model.named:1);
        u.triangles_per_shape=double(u.triangles)/double(seen.size());
    }
    std::vector<Project::Pair> pairs;
    if (collisions) {
        t0=Clock::now();
        pairs=p.collisions();
        u.ms_collision=ms_since(t0);
        u.collision=p.measurement();
        int shown=0;
        for (auto& x:pairs) if (x.verdict!=Project::Verdict::loose && shown<6) {
            ++shown;
            u.examples+="    "+p.name(x.a)+" / "+p.name(x.b)+": "+(x.verdict==Project::Verdict::overlap?"overlap":"undecided")+
                           (x.reason.empty()?"":" ("+x.reason+")")+"\n";
        }
    }
    // hit(): 200 rays from above, spread over the project.
    stress::Random t(7);
    t0=Clock::now();
    for (int i=0;i<200;++i) {
        const int e=int(t.next()%std::uint64_t(p.count()));
        if (!p.error(e).empty()) continue;
        const Box d=p.box(e);
        const P o{(d.low.x+d.high.x)/2,(d.low.y+d.high.y)/2,d.high.z+10000};
        if (p.touch(o,{0,0,-1}).element>=0) ++u.touch_hits;
    }
    u.ms_touch=ms_since(t0);
    u.fingerprint=printout(p,pairs);
    // Changes.
    t0=Clock::now();
    p.set_kind_parameter("culvert1","haunch",160);
    p.compute();
    u.ms_kind=ms_since(t0);
    u.built_kind=p.measurement().built;
    t0=Clock::now();
    p.set_parameter("k3","L",1234.5);
    p.compute();
    u.ms_element=ms_since(t0);
    u.built_element=p.measurement().built;
    t0=Clock::now();
    const int b0=p.index("beam0");
    if (b0>=0) {
        Placement pl=p.placement(b0);
        pl.translation.z+=1;
        p.displace("beam0",pl);
    }
    p.compute();
    u.ms_displace=ms_since(t0);
    if (collisions) {
        t0=Clock::now();
        pairs=p.collisions();
        u.ms_collision2=ms_since(t0);
        u.collision2=p.measurement();
    }
    u.fingerprint^=printout(p,pairs)*31;
    u.peak=std::max(u.peak,peak_mib());
    return u;
}

void show(const FlatPattern& u,const stress::Options& z,const Project::Setting& inst,int threads) {
    std::printf("stress n=%d threads=%d instances=%s index=%s unique=%.2f\n",z.n,threads,inst.instances?"yes":"no",
                inst.index?"yes":"no",z.distinct);
    const auto& b=u.build;
    std::printf("  build         %9.1f ms  shapes %d (built %d), elements %d, errors %d%s%s\n",u.ms_build,u.shapes,b.built,
                b.elements,u.errors,u.errors?": ":"",u.first_error.c_str());
    std::printf("    steps       keys %.1f, build %.1f, mesh+mass+box %.1f, boxes %.1f, index %.1f ms\n",b.ms_keys,
                b.ms_build,b.ms_mesh,b.ms_boxes,b.ms_index);
    std::printf("    models      (summed over the threads) kernel %.1f, conversion %.1f, mesh %.1f, names %.1f ms; %d steps built, %d named\n",
                b.model.ms_build,b.model.ms_shell,b.model.ms_mesh,b.model.ms_names,b.model.built,b.model.named);
    std::printf("    mesh        %.1f triangles per shape, %.2f ms per named solid, %d triangles in all shapes\n",
                u.triangles_per_shape,u.mesh_ms_per_shape,u.triangles);
    std::printf("  memory        peak %.0f MiB\n",u.peak);
    if (u.collision.candidates || u.ms_collision>0) {
        const auto& c=u.collision;
        std::printf("  clashes       %9.1f ms  pairs %lld, box tests %lld, candidates %d, unique %d, exact %d: free %d, overlap %d, undecided %d\n",
                    u.ms_collision,c.pairs,c.box_checks,c.candidates,c.distinct,c.exact,c.loose,c.overlap,c.undecided);
        std::printf("%s",u.examples.c_str());
        const auto& c2=u.collision2;
        std::printf("    after change %8.1f ms  candidates %d, unique %d, exact %d: free %d, overlap %d, undecided %d (k3 is longer: overlaps k4)\n",
                    u.ms_collision2,c2.candidates,c2.distinct,c2.exact,c2.loose,c2.overlap,c2.undecided);
    }
    std::printf("  hit (200)     %9.1f ms  %d hits\n",u.ms_touch,u.touch_hits);
    std::printf("  change kind   %9.1f ms  (culvert1.haunch: %d shapes built)\n",u.ms_kind,u.built_kind);
    std::printf("  change one    %9.1f ms  (k3.L: %d shapes built)\n",u.ms_element,u.built_element);
    std::printf("  displace      %9.1f ms\n",u.ms_displace);
    std::printf("  fingerprint   %016llx\n",(unsigned long long)u.fingerprint);
}

std::string json(const FlatPattern& u,const stress::Options& z,const Project::Setting& inst,int threads) {
    char b[2048];
    std::snprintf(b,sizeof b,
        "{\"n\":%d,\"threads\":%d,\"instances\":%s,\"index\":%s,\"unique\":%.3f,\"build_ms\":%.2f,\"shapes\":%d,\"errors\":%d,"
        "\"kernel_ms\":%.2f,\"conversion_ms\":%.2f,\"mesh_ms\":%.2f,\"names_ms\":%.2f,\"mesh_ms_per_shape\":%.3f,\"triangles_per_shape\":%.1f,"
        "\"peak_mib\":%.1f,\"clash_ms\":%.2f,\"pairs\":%lld,\"box_tests\":%lld,\"candidates\":%d,\"unique_pairs\":%d,\"exact\":%d,"
        "\"free\":%d,\"overlap\":%d,\"undecided\":%d,\"clash2_ms\":%.2f,\"hit_ms\":%.2f,\"kind_ms\":%.2f,\"kind_built\":%d,"
        "\"element_ms\":%.2f,\"element_built\":%d,\"displace_ms\":%.2f,\"fingerprint\":\"%016llx\"}",
        z.n,threads,inst.instances?"true":"false",inst.index?"true":"false",z.distinct,u.ms_build,u.shapes,u.errors,
        u.build.model.ms_build,u.build.model.ms_shell,u.build.model.ms_mesh,u.build.model.ms_names,u.mesh_ms_per_shape,u.triangles_per_shape,
        u.peak,u.ms_collision,u.collision.pairs,u.collision.box_checks,u.collision.candidates,u.collision.distinct,u.collision.exact,
        u.collision.loose,u.collision.overlap,u.collision.undecided,u.ms_collision2,u.ms_touch,u.ms_kind,u.built_kind,
        u.ms_element,u.built_element,u.ms_displace,(unsigned long long)u.fingerprint);
    return b;
}
} // namespace

int main(int argc,char** argv) {
    stress::Options z;
    Project::Setting inst;
    int threads=0,check=0;
    bool collisions=true;
    std::string out_path;
    for (int i=1;i<argc;++i) {
        const std::string a=argv[i];
        auto following=[&]() -> std::string { if (i+1>=argc) { std::fprintf(stderr,"%s: value missing\n",a.c_str()); std::exit(2); } return argv[++i]; };
        if (a=="--n") z.n=std::atoi(following().c_str());
        else if (a=="--threads") threads=std::atoi(following().c_str());
        else if (a=="--unique") z.distinct=std::atof(following().c_str());
        else if (a=="--plain") { inst.instances=false; inst.index=false; threads=1; }
        else if (a=="--no-instances") inst.instances=false;
        else if (a=="--no-index") inst.index=false;
        else if (a=="--no-clashes") collisions=false;
        else if (a=="--check") check=std::atoi(following().c_str());
        else if (a=="--json") out_path=following();
        else { std::fprintf(stderr,"unknown: %s\n",a.c_str()); return 2; }
    }
    try {
        if (check>1) {
            wkern::threads::set(1);
            const FlatPattern one=rotate(z,inst,collisions);
            wkern::threads::set(check);
            const FlatPattern many=rotate(z,inst,collisions);
            show(one,z,inst,1);
            show(many,z,inst,check);
            const bool equal=one.fingerprint==many.fingerprint;
            std::printf("1 against %d threads: %s (%016llx)\n",check,equal?"bit for bit equal":"DIFFERENT",
                        (unsigned long long)one.fingerprint);
            return equal?0:1;
        }
        wkern::threads::set(threads);
        const int d=wkern::threads::count();
        const FlatPattern u=rotate(z,inst,collisions);
        show(u,z,inst,d);
        const std::string j=json(u,z,inst,d);
        std::printf("%s\n",j.c_str());
        if (!out_path.empty()) { std::ofstream f(out_path,std::ios::app); f<<j<<"\n"; }
    } catch (const std::exception& e) {
        std::printf("ERROR: %s\n",e.what());
        return 1;
    }
    return 0;
}
