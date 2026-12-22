// Deterministic parallel work: see core/threads.h.
//
// The workers get a large stack (16 MiB reserved, not committed): a solid that builds in the main thread may not run
// out of stack in a task (std::thread has 1 MiB on Windows).
#include "core/threads.h"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <memory>
#include <mutex>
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
std::atomic<int> configured{-1}; // -1: not determined yet
constexpr std::size_t stack=std::size_t(16)<<20;

int automatic() {
    const unsigned h=std::thread::hardware_concurrency();
    return int(std::clamp(h,1u,8u));
}

// One thread with a stack of its own. start() gives false if the thread cannot be made.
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
    void join() { WaitForSingleObject(h,INFINITE); CloseHandle(h); }
#else
    pthread_t t{};
    static void* loop(void* p) { static_cast<Thread*>(p)->work(); return nullptr; }
    bool start() {
        pthread_attr_t a;
        if (pthread_attr_init(&a)!=0) return false;
        pthread_attr_setstacksize(&a,stack);
        const bool runs=pthread_create(&t,&a,&Thread::loop,this)==0;
        pthread_attr_destroy(&a);
        return runs;
    }
    void join() { pthread_join(t,nullptr); }
#endif
};

// One call of for_all. The indices go out in increasing order.
struct Job {
    const std::function<void(std::size_t)>& f;
    const std::size_t n;
    std::atomic<std::size_t> next{0};
    std::mutex slot;                 // guards failed and error
    std::size_t failed=n;            // smallest index with an error (n: none)
    std::exception_ptr error;
    int helpers=0;                   // workers in work(); guarded by the pool

    Job(const std::function<void(std::size_t)>& f_,std::size_t n_) : f(f_),n(n_) {}
    void work() {
        for (std::size_t i;(i=next.fetch_add(1))<n;) {
            try { f(i); } catch (...) {
                next=n; // an ordinary loop stops here too; every smaller index has already been taken
                std::lock_guard<std::mutex> l(slot);
                if (i<failed) { failed=i; error=std::current_exception(); }
            }
        }
    }
};

// The calling thread works on its own job until every index has been taken, and then waits only for workers that are
// inside a task of that job. Such a task can itself wait only for tasks of a job deeper in the nesting, so there is
// always a thread that continues: no deadlock, however few workers there are.
class Pool {
    std::mutex m;                                   // guards everything below and Job::helpers
    std::condition_variable call,ready;             // a job came in; a job has no helpers left
    std::vector<Job*> jobs;                         // the oldest (outermost) first
    std::vector<std::unique_ptr<Thread>> workers;
    int active=0;                                   // workers inside a job
    bool stopping=false;

    Job* open() const {
        if (active<count()-1) for (Job* j:jobs) if (j->next<j->n) return j;
        return nullptr;
    }
    void serve() {
        std::unique_lock<std::mutex> l(m);
        for (;;) {
            Job* j=nullptr;
            call.wait(l,[&] { return stopping || (j=open())!=nullptr; });
            if (stopping) return;
            ++active; ++j->helpers;
            l.unlock();
            j->work();
            l.lock();
            --active;
            if (--j->helpers==0) ready.notify_all();
        }
    }
public:
    void run(Job& j,std::size_t threads) {
        {
            std::lock_guard<std::mutex> l(m);
            // A thread that cannot be made is no error: the others do its share.
            while (!stopping && workers.size()+1<threads) {
                auto t=std::make_unique<Thread>();
                t->work=[this] { serve(); };
                if (!t->start()) break;
                workers.push_back(std::move(t));
            }
            jobs.push_back(&j);
        }
        for (std::size_t k=1;k<threads;++k) call.notify_one();
        j.work();
        std::unique_lock<std::mutex> l(m);
        jobs.erase(std::find(jobs.begin(),jobs.end(),&j));
        ready.wait(l,[&] { return j.helpers==0; });
    }
    void stop() {
        std::vector<std::unique_ptr<Thread>> old;
        {
            std::lock_guard<std::mutex> l(m);
            stopping=true;
            old.swap(workers);
        }
        call.notify_all();
        for (auto& t:old) t->join();
        std::lock_guard<std::mutex> l(m);
        stopping=false;
    }
};

// Never destroyed: at the end of the process the workers still wait for a job.
std::atomic<Pool*> current{nullptr};
Pool& pool() {
    static const bool made=[] {
        current=new Pool;
#ifndef _WIN32
        // A child process has only the thread that called fork: it starts with an empty pool.
        pthread_atfork(nullptr,nullptr,[] { current=new Pool; });
#endif
        return true;
    }();
    (void)made;
    return *current;
}
#ifndef _WIN32
// dlclose unmaps the code of the workers, so they end first. On Windows a thread of _beginthreadex holds a reference to
// its module, and this destructor would run under the loader lock, where waiting for a thread is a deadlock.
struct Unload { ~Unload() { stop(); } } unload;
#endif
} // namespace

void set(int n) { configured=n<=0?automatic():n; }

int count() {
    int n=configured;
    if (n<0) {
        const char* e=std::getenv("WKERN_THREADS");
        const int x=e?std::atoi(e):0;
        n=x>0?x:automatic();
        int expected=-1;
        if (!configured.compare_exchange_strong(expected,n)) n=expected;
    }
    return std::max(n,1);
}

void for_all(std::size_t n,const std::function<void(std::size_t)>& f) {
    const std::size_t threads=std::min(n,std::size_t(count()));
    if (threads<=1) {
        for (std::size_t i=0;i<n;++i) f(i);
        return;
    }
    Job j(f,n);
    pool().run(j,threads);
    if (j.error) std::rethrow_exception(j.error);
}

void stop() { if (Pool* p=current) p->stop(); }

} // namespace wkern::threads
