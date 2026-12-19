#pragma once
// Tellers en klokken om de rekenlaag te profileren (alleen met WK_PROFIEL).

// Alleen de afzonderlijke profielbouw verzamelt deze gegevens.
#ifdef WK_PROFIEL
#include <chrono>
#include <cstdint>
#include <ostream>
namespace wkprof {
enum Vraag { positie,paar,volgorde,cirkel,drager,blok,blokgelijk,veelterm,polynoom,radicaal,aantal };
enum Trap { dubbel,geheeldouble,semi,horner,interval,geheel,twijfel,trappen };
enum Deel { randen,wortels,inhoud,toets,net,delen };
using Klok=std::chrono::steady_clock;
struct Data {
    std::uint64_t telling[aantal][trappen]{};
    Klok::duration tijd[delen]{};
};
inline thread_local Data data;
inline thread_local Deel actief=delen;
inline thread_local Klok::time_point sinds;
inline void wissel(Deel d) {
    auto nu=Klok::now();
    if (actief!=delen) data.tijd[actief]+=nu-sinds;
    actief=d;
    sinds=nu;
}
struct Timer {
    Deel vorige=actief;
    explicit Timer(Deel d) { wissel(d); }
    ~Timer() { wissel(vorige); }
};
inline void schrijf(std::ostream& uit) {
    uit<<",\"profiel\":{";
    const char* namen[]={"positie","paar","volgorde","cirkel","drager","blok","blokgelijk","veelterm","polynoom","radicaal"};
    for (int i=0;i<aantal;++i) {
        uit<<'"'<<namen[i]<<"\":[";
        for (int j=0;j<trappen;++j) uit<<(j?",":"")<<data.telling[i][j];
        uit<<"],";
    }
    uit<<"\"ms\":[";
    for (int i=0;i<delen;++i) uit<<(i?",":"")<<std::chrono::duration<double,std::milli>(data.tijd[i]).count();
    uit<<"]}";
    data={};
}
}
#define WK_TEL(v,t) (++::wkprof::data.telling[::wkprof::v][::wkprof::t])
#define WK_TIJD(d) ::wkprof::Timer tijdvak(::wkprof::d)
#define WK_WISSEL(d) ::wkprof::wissel(::wkprof::d)
#define WK_SCHRIJF(u) ::wkprof::schrijf(u)
#else
#define WK_TEL(v,t) ((void)0)
#define WK_TIJD(d) ((void)0)
#define WK_WISSEL(d) ((void)0)
#define WK_SCHRIJF(u) ((void)0)
#endif
