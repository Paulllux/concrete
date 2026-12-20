// Deterministisch parallel werk: zie draden.h.
//
// De draden krijgen een ruime stapel (16 MiB gereserveerd, niet vastgelegd): een lichaam dat in de hoofddraad
// bouwt, mag in een taak niet op de stapel stranden (std::thread heeft op Windows 1 MiB).
#include "draden.h"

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

namespace wkern::draden {
namespace {
std::atomic<int> ingesteld{-1}; // -1: nog niet bepaald
thread_local bool in_taak=false;
constexpr std::size_t stapel=std::size_t(16)<<20;

int automatisch() {
    const unsigned h=std::thread::hardware_concurrency();
    return int(std::clamp(h,1u,8u));
}

// Eén werkdraad met een eigen stapel. start() geeft false als de draad niet te maken is.
struct Draad {
    std::function<void()> werk;
#ifdef _WIN32
    void* h=nullptr;
    static unsigned __stdcall loop(void* p) { static_cast<Draad*>(p)->werk(); return 0; }
    bool start() {
        h=reinterpret_cast<void*>(_beginthreadex(nullptr,unsigned(stapel),&Draad::loop,this,
                                                 STACK_SIZE_PARAM_IS_A_RESERVATION,nullptr));
        return h!=nullptr;
    }
    void wacht() { if (h) { WaitForSingleObject(h,INFINITE); CloseHandle(h); h=nullptr; } }
#else
    pthread_t t{};
    bool loopt=false;
    static void* loop(void* p) { static_cast<Draad*>(p)->werk(); return nullptr; }
    bool start() {
        pthread_attr_t a;
        if (pthread_attr_init(&a)!=0) return false;
        pthread_attr_setstacksize(&a,stapel);
        loopt=pthread_create(&t,&a,&Draad::loop,this)==0;
        pthread_attr_destroy(&a);
        return loopt;
    }
    void wacht() { if (loopt) { pthread_join(t,nullptr); loopt=false; } }
#endif
};
} // namespace

void zet(int n) { ingesteld.store(n<=0?automatisch():n); }

int aantal() {
    int n=ingesteld.load();
    if (n<0) {
        const char* e=std::getenv("WKERN_DRADEN");
        const int x=e?std::atoi(e):0;
        n=x>0?x:automatisch();
        int verwacht=-1;
        if (!ingesteld.compare_exchange_strong(verwacht,n)) n=verwacht;
    }
    return std::max(n,1);
}

bool binnen() { return in_taak; }

void voor_alle(std::size_t n,const std::function<void(std::size_t)>& f) {
    const std::size_t d=in_taak?1:std::min<std::size_t>(n,std::size_t(aantal()));
    if (d<=1) {
        for (std::size_t i=0;i<n;++i) f(i);
        return;
    }
    std::vector<std::exception_ptr> fout(n);
    auto werk=[&](std::size_t w) {
        const bool vorig=in_taak;
        in_taak=true;
        for (std::size_t i=w;i<n;i+=d) {
            try { f(i); } catch (...) { fout[i]=std::current_exception(); }
        }
        in_taak=vorig;
    };
    // Vaste toewijzing: draad w doet de taken w, w+d, w+2d, ... Lukt een draad niet, dan doet de
    // aanroepende draad zijn taken (zelfde uitkomsten, alleen trager).
    std::vector<Draad> draden(d);
    std::vector<std::size_t> zelf;
    for (std::size_t w=1;w<d;++w) {
        draden[w].werk=[&werk,w] { werk(w); };
        if (!draden[w].start()) zelf.push_back(w);
    }
    werk(0);
    for (std::size_t w:zelf) werk(w);
    for (std::size_t w=1;w<d;++w) draden[w].wacht();
    for (auto& e:fout) if (e) std::rethrow_exception(e);
}

} // namespace wkern::draden
