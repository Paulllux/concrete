// Stresstoets van het project (zie docs/SNELHEID.md): een synthetisch prefabproject van n elementen (zwaar.h).
//
//   wkern_zwaar [--n 1000] [--draden 8] [--uniek 0.1] [--oud] [--geen-instanties] [--geen-index]
//               [--geen-botsingen] [--toets D] [--json pad]
//
// Meet: de volledige bouw (met de tijden per stap van de modellen), het geheugen (piek), het net per vorm, de
// botsingen (paren, kandidaten, exacte vergelijkingen), raak() (200 stralen), en drie wijzigingen: een parameter
// van een soort (alle instanties volgen), een eigen parameter van één element, en een verplaatsing.
// --oud: zonder de drie technieken (geen instanties, geen index, één draad), ter vergelijking.
// --toets D: alles met één draad en met D draden, en een vingerafdruk van alle uitkomsten (netten, massa's, dozen,
// botsingen): moet bit voor bit gelijk zijn (code 1 anders).
#include "project.h"
#include "zwaar.h"
#include "../src/draden.h"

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
using Klok=std::chrono::steady_clock;

namespace {
double ms_sinds(Klok::time_point t0) { return std::chrono::duration<double,std::milli>(Klok::now()-t0).count(); }

// Piek van het werkgeheugen van het proces in MiB.
double piek_mib() {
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

struct Afdruk {
    std::uint64_t h=1469598103934665603ull;
    void bytes(const void* p,std::size_t n) {
        auto c=static_cast<const unsigned char*>(p);
        for (std::size_t i=0;i<n;++i) { h^=c[i]; h*=1099511628211ull; }
    }
    void tekst(const std::string& s) { bytes(s.data(),s.size()); bytes("\0",1); }
    template<class T> void rij(const std::vector<T>& v) { const std::uint64_t n=v.size(); bytes(&n,sizeof n); if (n) bytes(v.data(),v.size()*sizeof(T)); }
    void getal(double x) { bytes(&x,sizeof x); }
    void punt(P p) { getal(p.x); getal(p.y); getal(p.z); }
};

// Alles wat het project oplevert, per element (de netten van instanties dus meermaals).
std::uint64_t afdruk(const Project& p,const std::vector<Project::Paar>& paren) {
    Afdruk a;
    for (int i=0;i<p.aantal();++i) {
        a.tekst(p.naam(i));
        const std::string f=p.fout(i);
        a.tekst(f);
        if (!f.empty()) continue;
        const Weergave& w=p.weergave(i);
        a.rij(w.punten); a.rij(w.normalen); a.rij(w.driehoeken);
        for (auto& v:w.vlakken) { a.bytes(&v.id,sizeof v.id); a.bytes(&v.eerste,sizeof v.eerste); a.bytes(&v.aantal,sizeof v.aantal); a.punt(v.binnen); }
        for (auto& r:w.ribben) { a.bytes(&r.id,sizeof r.id); a.rij(r.punten); }
        const Massa m=p.massa(i);
        a.getal(m.volume); a.getal(m.oppervlakte); a.punt(m.zwaartepunt);
        for (auto& rij:m.traagheid) for (double x:rij) a.getal(x);
        const Doos d=p.doos(i);
        a.punt(d.laag); a.punt(d.hoog);
        for (auto& n:p.model(i).vlaknamen()) a.tekst(n);
    }
    for (auto& x:paren) { a.bytes(&x.a,sizeof x.a); a.bytes(&x.b,sizeof x.b); const int o=int(x.oordeel); a.bytes(&o,sizeof o); a.tekst(x.reden); }
    return a.h;
}

struct Uitslag {
    double ms_bouw=0,ms_botsing=0,ms_raak=0,ms_soort=0,ms_element=0,ms_verplaats=0,ms_botsing2=0,piek=0;
    int vormen=0,gebouwd_soort=0,gebouwd_element=0,driehoeken=0,raak_treffers=0;
    Project::Meting bouw,botsing,botsing2;
    double net_ms_per_vorm=0,driehoeken_per_vorm=0;
    std::uint64_t vingerafdruk=0;
    int fouten=0;
    std::string eerste_fout;
    std::string voorbeelden; // paren die niet los zijn
};

Uitslag draai(const zwaar::Opties& z,const Project::Instelling& inst,bool botsingen) {
    Uitslag u;
    Project p;
    p.instelling(inst);
    zwaar::maak(p,z);
    auto t0=Klok::now();
    p.bereken();
    u.ms_bouw=ms_sinds(t0);
    u.bouw=p.meting();
    u.vormen=p.aantal_vormen();
    u.piek=piek_mib();
    std::vector<std::uint64_t> gezien;
    for (int i=0;i<p.aantal();++i) {
        const std::string f=p.fout(i);
        if (!f.empty()) { if (!u.fouten++) u.eerste_fout=p.naam(i)+": "+f; continue; }
        const std::uint64_t v=p.vorm(i);
        if (std::find(gezien.begin(),gezien.end(),v)!=gezien.end()) continue;
        gezien.push_back(v);
        u.driehoeken+=int(p.weergave(i).driehoeken.size()/3);
    }
    if (!gezien.empty()) {
        u.net_ms_per_vorm=u.bouw.model.ms_net/double(u.bouw.model.benoemd?u.bouw.model.benoemd:1);
        u.driehoeken_per_vorm=double(u.driehoeken)/double(gezien.size());
    }
    std::vector<Project::Paar> paren;
    if (botsingen) {
        t0=Klok::now();
        paren=p.botsingen();
        u.ms_botsing=ms_sinds(t0);
        u.botsing=p.meting();
        int getoond=0;
        for (auto& x:paren) if (x.oordeel!=Project::Oordeel::los && getoond<6) {
            ++getoond;
            u.voorbeelden+="    "+p.naam(x.a)+" / "+p.naam(x.b)+": "+(x.oordeel==Project::Oordeel::overlap?"overlap":"onbeslist")+
                           (x.reden.empty()?"":" ("+x.reden+")")+"\n";
        }
    }
    // raak(): 200 stralen van boven, verspreid over het project.
    zwaar::Toeval t(7);
    t0=Klok::now();
    for (int i=0;i<200;++i) {
        const int e=int(t.volgende()%std::uint64_t(p.aantal()));
        if (!p.fout(e).empty()) continue;
        const Doos d=p.doos(e);
        const P o{(d.laag.x+d.hoog.x)/2,(d.laag.y+d.hoog.y)/2,d.hoog.z+10000};
        if (p.raak(o,{0,0,-1}).element>=0) ++u.raak_treffers;
    }
    u.ms_raak=ms_sinds(t0);
    u.vingerafdruk=afdruk(p,paren);
    // Wijzigingen.
    t0=Klok::now();
    p.zet_soort_parameter("koker1","vout",160);
    p.bereken();
    u.ms_soort=ms_sinds(t0);
    u.gebouwd_soort=p.meting().gebouwd;
    t0=Klok::now();
    p.zet_parameter("k3","L",1234.5);
    p.bereken();
    u.ms_element=ms_sinds(t0);
    u.gebouwd_element=p.meting().gebouwd;
    t0=Klok::now();
    const int b0=p.index("balk0");
    if (b0>=0) {
        Plaatsing pl=p.plaatsing(b0);
        pl.verschuiving.z+=1;
        p.verplaats("balk0",pl);
    }
    p.bereken();
    u.ms_verplaats=ms_sinds(t0);
    if (botsingen) {
        t0=Klok::now();
        paren=p.botsingen();
        u.ms_botsing2=ms_sinds(t0);
        u.botsing2=p.meting();
    }
    u.vingerafdruk^=afdruk(p,paren)*31;
    u.piek=std::max(u.piek,piek_mib());
    return u;
}

void toon(const Uitslag& u,const zwaar::Opties& z,const Project::Instelling& inst,int draden) {
    std::printf("zwaar n=%d draden=%d instanties=%s index=%s uniek=%.2f\n",z.n,draden,inst.instanties?"ja":"nee",
                inst.index?"ja":"nee",z.uniek);
    const auto& b=u.bouw;
    std::printf("  bouw          %9.1f ms  vormen %d (gebouwd %d), elementen %d, fouten %d%s%s\n",u.ms_bouw,u.vormen,b.gebouwd,
                b.elementen,u.fouten,u.fouten?": ":"",u.eerste_fout.c_str());
    std::printf("    stappen     sleutels %.1f, bouw %.1f, net+massa+doos %.1f, dozen %.1f, index %.1f ms\n",b.ms_sleutels,
                b.ms_bouw,b.ms_net,b.ms_dozen,b.ms_index);
    std::printf("    modellen    (opgeteld over de draden) kern %.1f, omzetting %.1f, net %.1f, namen %.1f ms; %d stappen gebouwd, %d benoemd\n",
                b.model.ms_bouw,b.model.ms_schil,b.model.ms_net,b.model.ms_namen,b.model.gebouwd,b.model.benoemd);
    std::printf("    net         %.1f driehoeken per vorm, %.2f ms per benoemd lichaam, %d driehoeken in alle vormen\n",
                u.driehoeken_per_vorm,u.net_ms_per_vorm,u.driehoeken);
    std::printf("  geheugen      piek %.0f MiB\n",u.piek);
    if (u.botsing.kandidaten || u.ms_botsing>0) {
        const auto& c=u.botsing;
        std::printf("  botsingen     %9.1f ms  paren %lld, dozentoetsen %lld, kandidaten %d, uniek %d, exact %d: los %d, overlap %d, onbeslist %d\n",
                    u.ms_botsing,c.paren,c.dozentoetsen,c.kandidaten,c.uniek,c.exact,c.los,c.overlap,c.onbeslist);
        std::printf("%s",u.voorbeelden.c_str());
        const auto& c2=u.botsing2;
        std::printf("    na wijziging %8.1f ms  kandidaten %d, uniek %d, exact %d: los %d, overlap %d, onbeslist %d (k3 is langer: overlapt k4)\n",
                    u.ms_botsing2,c2.kandidaten,c2.uniek,c2.exact,c2.los,c2.overlap,c2.onbeslist);
    }
    std::printf("  raak (200)    %9.1f ms  %d treffers\n",u.ms_raak,u.raak_treffers);
    std::printf("  wijzig soort  %9.1f ms  (koker1.vout: %d vormen gebouwd)\n",u.ms_soort,u.gebouwd_soort);
    std::printf("  wijzig één    %9.1f ms  (k3.L: %d vormen gebouwd)\n",u.ms_element,u.gebouwd_element);
    std::printf("  verplaats     %9.1f ms\n",u.ms_verplaats);
    std::printf("  vingerafdruk  %016llx\n",(unsigned long long)u.vingerafdruk);
}

std::string json(const Uitslag& u,const zwaar::Opties& z,const Project::Instelling& inst,int draden) {
    char b[2048];
    std::snprintf(b,sizeof b,
        "{\"n\":%d,\"draden\":%d,\"instanties\":%s,\"index\":%s,\"uniek\":%.3f,\"bouw_ms\":%.2f,\"vormen\":%d,\"fouten\":%d,"
        "\"kern_ms\":%.2f,\"omzetting_ms\":%.2f,\"net_ms\":%.2f,\"namen_ms\":%.2f,\"net_ms_per_vorm\":%.3f,\"driehoeken_per_vorm\":%.1f,"
        "\"piek_mib\":%.1f,\"botsing_ms\":%.2f,\"paren\":%lld,\"dozentoetsen\":%lld,\"kandidaten\":%d,\"uniek_paren\":%d,\"exact\":%d,"
        "\"los\":%d,\"overlap\":%d,\"onbeslist\":%d,\"botsing2_ms\":%.2f,\"raak_ms\":%.2f,\"soort_ms\":%.2f,\"soort_gebouwd\":%d,"
        "\"element_ms\":%.2f,\"element_gebouwd\":%d,\"verplaats_ms\":%.2f,\"vingerafdruk\":\"%016llx\"}",
        z.n,draden,inst.instanties?"true":"false",inst.index?"true":"false",z.uniek,u.ms_bouw,u.vormen,u.fouten,
        u.bouw.model.ms_bouw,u.bouw.model.ms_schil,u.bouw.model.ms_net,u.bouw.model.ms_namen,u.net_ms_per_vorm,u.driehoeken_per_vorm,
        u.piek,u.ms_botsing,u.botsing.paren,u.botsing.dozentoetsen,u.botsing.kandidaten,u.botsing.uniek,u.botsing.exact,
        u.botsing.los,u.botsing.overlap,u.botsing.onbeslist,u.ms_botsing2,u.ms_raak,u.ms_soort,u.gebouwd_soort,
        u.ms_element,u.gebouwd_element,u.ms_verplaats,(unsigned long long)u.vingerafdruk);
    return b;
}
} // namespace

int main(int argc,char** argv) {
    zwaar::Opties z;
    Project::Instelling inst;
    int draden=0,toets=0;
    bool botsingen=true;
    std::string uitpad;
    for (int i=1;i<argc;++i) {
        const std::string a=argv[i];
        auto volgend=[&]() -> std::string { if (i+1>=argc) { std::fprintf(stderr,"%s: waarde ontbreekt\n",a.c_str()); std::exit(2); } return argv[++i]; };
        if (a=="--n") z.n=std::atoi(volgend().c_str());
        else if (a=="--draden") draden=std::atoi(volgend().c_str());
        else if (a=="--uniek") z.uniek=std::atof(volgend().c_str());
        else if (a=="--oud") { inst.instanties=false; inst.index=false; draden=1; }
        else if (a=="--geen-instanties") inst.instanties=false;
        else if (a=="--geen-index") inst.index=false;
        else if (a=="--geen-botsingen") botsingen=false;
        else if (a=="--toets") toets=std::atoi(volgend().c_str());
        else if (a=="--json") uitpad=volgend();
        else { std::fprintf(stderr,"onbekend: %s\n",a.c_str()); return 2; }
    }
    try {
        if (toets>1) {
            wkern::draden::zet(1);
            const Uitslag een=draai(z,inst,botsingen);
            wkern::draden::zet(toets);
            const Uitslag veel=draai(z,inst,botsingen);
            toon(een,z,inst,1);
            toon(veel,z,inst,toets);
            const bool gelijk=een.vingerafdruk==veel.vingerafdruk;
            std::printf("1 tegen %d draden: %s (%016llx)\n",toets,gelijk?"bit voor bit gelijk":"VERSCHIL",
                        (unsigned long long)een.vingerafdruk);
            return gelijk?0:1;
        }
        wkern::draden::zet(draden);
        const int d=wkern::draden::aantal();
        const Uitslag u=draai(z,inst,botsingen);
        toon(u,z,inst,d);
        const std::string j=json(u,z,inst,d);
        std::printf("%s\n",j.c_str());
        if (!uitpad.empty()) { std::ofstream f(uitpad,std::ios::app); f<<j<<"\n"; }
    } catch (const std::exception& e) {
        std::printf("FOUT: %s\n",e.what());
        return 1;
    }
    return 0;
}
