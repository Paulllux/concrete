#pragma once
// Counters and clocks for profiling the arithmetic layer. Only the separate
// profiling build (WK_PROFILE) collects this data.
#ifdef WK_PROFILE
#include <chrono>
#include <cstdint>
#include <ostream>
namespace wkprof {
enum Query { position,pairing,order,circle,surface,block,block_equal,polynomial,poly,radical,count };
enum Stage { is_double,integer_double,semi,horner,interval,integer,doubt,stairs };
enum Part { edges,roots,volume,check,mesh,parts };
using Clock=std::chrono::steady_clock;
struct Data {
    std::uint64_t counter[count][stairs]{};
    Clock::duration time[parts]{};
};
inline thread_local Data data;
inline thread_local Part active=parts;
inline thread_local Clock::time_point since;
inline void swap_ends(Part d) {
    auto t_now=Clock::now();
    if (active!=parts) data.time[active]+=t_now-since;
    active=d;
    since=t_now;
}
struct Timer {
    Part previous=active;
    explicit Timer(Part d) { swap_ends(d); }
    ~Timer() { swap_ends(previous); }
};
inline void write(std::ostream& out) {
    out<<",\"profiel\":{";
    const char* names[]={"position","pair","order","circle","surface","block","block_equal","polynomial","polynomial_node","radical"};
    for (int i=0;i<count;++i) {
        out<<'"'<<names[i]<<"\":[";
        for (int j=0;j<stairs;++j) out<<(j?",":"")<<data.counter[i][j];
        out<<"],";
    }
    out<<"\"ms\":[";
    for (int i=0;i<parts;++i) out<<(i?",":"")<<std::chrono::duration<double,std::milli>(data.time[i]).count();
    out<<"]}";
    data={};
}
}
#define WK_COUNT(v,t) (++::wkprof::data.counter[::wkprof::v][::wkprof::t])
#define WK_TIME(d) ::wkprof::Timer time_slot(::wkprof::d)
#define WK_SWAP(d) ::wkprof::swap_ends(::wkprof::d)
#define WK_WRITE(u) ::wkprof::write(u)
#else
#define WK_COUNT(v,t) ((void)0)
#define WK_TIME(d) ((void)0)
#define WK_SWAP(d) ((void)0)
#define WK_WRITE(u) ((void)0)
#endif
