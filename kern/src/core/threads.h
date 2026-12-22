#pragma once
// Deterministic parallel work (see docs/EXACTNESS.md).
//
// before(n, f) calls f(i) for i = 0 .. n-1, spread over the configured threads with a fixed assignment: task i runs on
// thread i mod d. A task writes only its own slot (e.g. out[i]) and reads nothing another task writes; whoever merges
// the results does so afterwards in index order. So no number depends on the thread count or on the order in which
// tasks finish. The kernel keeps no shared mutable state: tables and counters are thread-local, caches compare the full
// content.
//
// An error of a task comes back afterwards: the one with the smallest index (as in a plain loop). Nested parallel work
// (a task that calls before() itself) runs in its own thread, in order. Thread-local settings of the caller (e.g.
// detail::fine_mesh) do not hold in the other threads: before() is for work that starts from the default settings
// (solids of a project, meshes per solid).
#include <cstddef>
#include <functional>
#include <utility>

namespace wkern::threads {

// Number of threads. 0: automatic (the machine's cores, at most 8). Without set(): the environment variable
// WKERN_DRADEN, otherwise automatic. 1: everything in the calling thread.
void set(int n);
int count();

void for_all(std::size_t n,const std::function<void(std::size_t)>& f);
template<class F> void before(std::size_t n,F&& f) {
    for_all(n,std::function<void(std::size_t)>(std::forward<F>(f)));
}

} // namespace wkern::threads
