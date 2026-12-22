// Deterministic parallel work: see core/threads.h.
//
// The threads get a large stack (16 MiB reserved, not committed): a solid that builds in the main thread must not run
// out of stack in a task (std::thread has 1 MiB on Windows).
#include "core/threads.h"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <exception>
#include <thread>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <process.h>
#else
#include <pthread.h>
#endif

namespace wkern::threads {
namespace {
std::atomic<int> configured{-1}; // -1: not yet determined
thread_local bool in_task=false;
constexpr std::size_t stack=std::size_t(16)<<20;

int automatic() {
    const unsigned h=std::thread::hardware_concurrency();
    return int(std::clamp(h,1u,8u));
}

// One worker thread with its own stack. start() returns false if the thread cannot be created.
struct Thread {
    std::function<void()> work;
#ifdef _WIN32
    void* h=nullptr;
    static unsigned __stdcall loop(void* p) { static_cast<Thread*>(p)->work(); return 0; }
    bool start() {
        h=reinterpret_cast<void*>(_beginthreadex(nullptr,unsigned(stack),&Thread::loop,this,
                                                 STACK_SIZE_PARAM_IS_A_RESERVATION,nullptr));
        return h!=nullptr;
    }
    void wait_done() { if (h) { WaitForSingleObject(h,INFINITE); CloseHandle(h); h=nullptr; } }
#else
    pthread_t t{};
    bool runs=false;
    static void* loop(void* p) { static_cast<Thread*>(p)->work(); return nullptr; }
    bool start() {
        pthread_attr_t a;
        if (pthread_attr_init(&a)!=0) return false;
        pthread_attr_setstacksize(&a,stack);
        runs=pthread_create(&t,&a,&Thread::loop,this)==0;
        pthread_attr_destroy(&a);
        return runs;
    }
    void wait_done() { if (runs) { pthread_join(t,nullptr); runs=false; } }
#endif
};
} // namespace

void set(int n) { configured.store(n<=0?automatic():n); }

int count() {
    int n=configured.load();
    if (n<0) {
        const char* e=std::getenv("WKERN_DRADEN");
        const int x=e?std::atoi(e):0;
        n=x>0?x:automatic();
        int expected=-1;
        if (!configured.compare_exchange_strong(expected,n)) n=expected;
    }
    return std::max(n,1);
}

void for_all(std::size_t n,const std::function<void(std::size_t)>& f) {
    const std::size_t d=in_task?1:std::min<std::size_t>(n,std::size_t(count()));
    if (d<=1) {
        for (std::size_t i=0;i<n;++i) f(i);
        return;
    }
    std::vector<std::exception_ptr> error(n);
    auto work=[&](std::size_t w) {
        const bool prior=in_task;
        in_task=true;
        for (std::size_t i=w;i<n;i+=d) {
            try { f(i); } catch (...) { error[i]=std::current_exception(); }
        }
        in_task=prior;
    };
    // Fixed assignment: thread w runs tasks w, w+d, w+2d, ... If a thread fails, the calling thread runs its tasks
    // (same results, only slower).
    std::vector<Thread> threads(d);
    std::vector<std::size_t> self_index;
    for (std::size_t w=1;w<d;++w) {
        threads[w].work=[&work,w] { work(w); };
        if (!threads[w].start()) self_index.push_back(w);
    }
    work(0);
    for (std::size_t w:self_index) work(w);
    for (std::size_t w=1;w<d;++w) threads[w].wait_done();
    for (auto& e:error) if (e) std::rethrow_exception(e);
}

} // namespace wkern::threads
