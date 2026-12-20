#pragma once
// Het middelpunt van een boog in een schets: twee knopen a en b en een straal r. Exact waar het kan: is het
// middelpunt rationaal in de invoer (een kwart cirkel van (r, 0) naar (0, r), een boog door twee roosterpunten van
// een Pythagorees drietal), dan komt het als de dichtste double uit (één afronding, meestal exact). In double gaf
// het midden van de koorde min (dy / L) h een middelpunt 9e-16 naast (30, 0, 0): de drager van een extrusie lag dan
// niet meer exact op de as die de invoer bedoelt, en een exacte toets op raken (een bol op de mantel) faalde.
#include "exact_ligging.h"
#include "geheel.h"
#include "wis.h"
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <string>

namespace wkern::schetsboog {

// De getallen als gehele getallen op één gemeenschappelijke schaal: g[i] = x[i] * S. Decimaal (het kortste decimale
// getal dat terugleest als dezelfde double, als elk hoogstens 15 beduidende cijfers heeft: een maat uit een script of
// een recept; 5.1 en 3.1 geven dan precies een koorde 2), S = 10^-laag; anders de binaire waarde zelf, S = 2^-laag.
// Eén keer, deterministisch; daarna exact.
template<std::size_t N> struct Geschaald { std::array<algebra::Geheel,N> g; bool decimaal=true; int laag=0; };
template<std::size_t N> Geschaald<N> geschaald(const std::array<double,N>& xs) {
    Geschaald<N> s;
    std::int64_t dm[N];
    int de[N];
    for (std::size_t q=0;q<N && s.decimaal;++q) {
        char t[64];
        const auto rs=std::to_chars(t,t+sizeof t,xs[q]);
        std::string w(t,rs.ptr);
        int ex=0;
        if (const auto pe=w.find_first_of("eE");pe!=std::string::npos) { ex=std::stoi(w.substr(pe+1)); w=w.substr(0,pe); }
        const bool neg=!w.empty() && w[0]=='-';
        if (neg) w=w.substr(1);
        if (const auto pp=w.find('.');pp!=std::string::npos) { ex-=int(w.size()-pp-1); w.erase(pp,1); }
        while (w.size()>1 && w[0]=='0') w.erase(0,1);
        s.decimaal=w.size()<=15;
        if (s.decimaal) { dm[q]=std::stoll(w)*(neg?-1:1); de[q]=ex; }
    }
    if (s.decimaal) {
        s.laag=de[0];
        for (std::size_t q=1;q<N;++q) s.laag=std::min(s.laag,de[q]);
        for (std::size_t q=0;q<N;++q) {
            s.g[q]=algebra::Geheel(dm[q]);
            for (int z=s.laag;z<de[q];++z) s.g[q]=s.g[q]*algebra::Geheel(10);
        }
        return s;
    }
    std::int64_t m[N];
    int e[N];
    bool eerste=true;
    s.laag=0;
    for (std::size_t q=0;q<N;++q) {
        exact::detail::splits(xs[q],m[q],e[q]);
        if (m[q] && (eerste || e[q]<s.laag)) { s.laag=e[q]; eerste=false; }
    }
    for (std::size_t q=0;q<N;++q) s.g[q]=m[q]?algebra::Geheel(m[q]).schuif(std::size_t(e[q]-s.laag)):algebra::Geheel(0);
    return s;
}

// teller / (noemer S) als de dichtste double, met S de schaal van s.
template<std::size_t N> double terug(const Geschaald<N>& s,algebra::Geheel teller,algebra::Geheel noemer) {
    if (s.decimaal) {
        for (int z=0;z<-s.laag;++z) noemer=noemer*algebra::Geheel(10);
        for (int z=0;z<s.laag;++z) teller=teller*algebra::Geheel(10);
    } else if (s.laag<0) noemer=noemer.schuif(std::size_t(-s.laag));
    else if (s.laag>0) teller=teller.schuif(std::size_t(s.laag));
    return algebra::rond_af(teller,noemer);
}

struct Boog {
    double mx=0,my=0;
    double h=0;          // afstand van het middelpunt tot de koorde
    bool korter=false;   // de boog is korter dan zijn koorde (exact): geen boog
    bool exact=false;    // het middelpunt is rationaal en als dichtste double gegeven
};

// Boog van a naar b met straal r > 0; links = 1: het middelpunt links van de koorde a -> b, -1 rechts.
// D = 4 r² - |b - a|² exact; het middelpunt is m + links k (-dy, dx) met k = sqrt(D / |b - a|²) / 2: rationaal als
// D |b - a|² een kwadraat is. Anders in double zoals vroeger (h = sqrt(D) / 2 uit het exacte D).
inline Boog middelpunt(double ax,double ay,double bx,double by,double r,double links) {
    Boog uit;
    const auto s=geschaald<5>({ax,ay,bx,by,r});
    const auto& g=s.g;
    const algebra::Geheel ex=g[2]-g[0],ey=g[3]-g[1];
    const algebra::Geheel L2=ex*ex+ey*ey;
    const algebra::Geheel D=algebra::Geheel(4)*g[4]*g[4]-L2;
    if (D.teken()<0) { uit.korter=true; return uit; }
    const double dx=bx-ax,dy=by-ay,L=wis::hypot(dx,dy);
    if (D.teken()>0) {
        const double d=D.benadering();
        uit.h=std::sqrt(s.decimaal?d*wis::pow(10.,2*s.laag):std::ldexp(d,2*s.laag))/2;
    }
    if (!L2.teken()) return uit;
    const algebra::Geheel P=D*L2,w=P.wortel_vloer();
    if (vergelijk(w*w,P)==0) {
        // m + links (-dy, dx) w / (2 L2), alles op de schaal S: ((a + b) L2 -+ links e w) / (2 L2 S).
        const algebra::Geheel l(links>0?1:-1),n=algebra::Geheel(2)*L2;
        uit.mx=terug(s,(g[0]+g[2])*L2-l*ey*w,n);
        uit.my=terug(s,(g[1]+g[3])*L2+l*ex*w,n);
        uit.exact=true;
        return uit;
    }
    uit.mx=(ax+bx)/2-dy/L*uit.h*links;
    uit.my=(ay+by)/2+dx/L*uit.h*links;
    return uit;
}

}
