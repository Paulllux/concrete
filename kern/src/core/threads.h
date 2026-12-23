#pragma once
// Deterministic parallel work on one persistent pool of threads.
//
// for_all(n, f) calls f(i) for i = 0 .. n-1 on at most count() threads: the calling thread and the workers of the
// pool, each of which takes the next index as soon as it is free. A task writes only its own slot (out[i], say) and
// reads nothing that another task writes; whoever combines the outcomes does so afterwards, in index order. So no
// number depends on the number of threads or on the order in which tasks finish. Apart from the pool the kernel keeps
// no shared mutable state: tables and counters are thread-local, caches compare the full content.
//
// An error of a task comes back after the last task: the one with the smallest index, as in an ordinary loop.
// A task may call for_all itself: workers without work help, and the calling thread does everything they leave. There
// are never more than count() threads at work for one caller, and nobody waits for a task that has not begun.
// Thread-local settings of the caller (detail::fine_mesh, for example) do not hold in the other threads.
#include <cstddef>
#include <functional>
#include <utility>

namespace wkern::threads {

// Number of threads. 0: automatic (the cores of the machine, at most 8). Without set(): the environment variable
// WKERN_THREADS, otherwise automatic. 1: everything in the calling thread.
void set(int n);
int count();

void for_all(std::size_t n,const std::function<void(std::size_t)>& f);
template<class F> void before(std::size_t n,F&& f) {
    for_all(n,std::function<void(std::size_t)>(std::forward<F>(f)));
}

// The same, but in the calling thread when there is too little work to wake other threads for.
template<class F> void for_all_when(bool worth_it,std::size_t n,const F& f) {
    if (worth_it) for_all(n,f);
    else for (std::size_t i=0;i<n;++i) f(i);
}

// End the workers; the next for_all starts new ones. For a host that unloads the library: call it first, not from a
// task. Without the call the library stays loaded (Windows) or ends its workers itself (elsewhere).
void stop();

} // namespace wkern::threads
