// Een romp als 2,5D-lichaam: de as, de hoogten van de kappen en per laag het vlakke gebied uit de
// doorsneden van de wanden.
#include "noffset_in.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
P eenheid(P a) { double l=vrij11::norm(a); eis(l>0,"offset: nulrichting"); return a/l; }
}

int laag_op(const Lagen& L,double z,int zijde,double tol) {
    for (std::size_t i=0;i<L.lagen.size();++i) {
        const auto& l=L.lagen[i];
        if (z>l.z0+tol && z<l.z1-tol) return int(i);
        if (std::abs(z-l.z0)<=tol && zijde>=0) return int(i);
        if (std::abs(z-l.z1)<=tol && zijde<0) return int(i);
    }
    return -1;
}

Lagen lagen_uit(const Romp& r,const P* as) {
    Lagen L;
    L.maat=std::max(1.,r.maat());
    const double tol=1e-9*L.maat;
    using vrij11::dot;
    // De as: de normaal van een vlak vlak waartegen elk vlak loodrecht of evenwijdig staat; bij meer
    // keuzes die met de minste kaphoogten (de minste lagen), bij gelijkheid de laatste coördinaatas.
    bool gevonden=false;
    std::size_t minst=0;
    auto hoogten=[&](P n) {
        std::vector<double> z;
        for (auto& v:r.vlakken) if (v.d.soort==Drager::vlak && std::abs(dot(eenheid(v.d.z),n))>.5) z.push_back(dot(v.d.o,n));
        std::stable_sort(z.begin(),z.end());
        std::size_t k=0;
        for (std::size_t i=0;i<z.size();++i) if (!i || z[i]-z[i-1]>tol) ++k;
        return k;
    };
    for (auto& v:r.vlakken) {
        if (v.d.soort!=Drager::vlak) continue;
        P n=eenheid(v.d.z);
        double m=std::max({std::abs(n.x),std::abs(n.y),std::abs(n.z)});
        if ((std::abs(n.x)==m && n.x<0) || (std::abs(n.y)==m && std::abs(n.x)<m && n.y<0) ||
            (std::abs(n.z)==m && std::abs(n.x)<m && std::abs(n.y)<m && n.z<0)) n=n*-1.;
        if (as && std::abs(dot(n,*as))<1-1e-12) continue;
        bool ok=true;
        for (auto& w:r.vlakken) {
            double c=std::abs(dot(eenheid(w.d.z),n));
            if (w.d.soort==Drager::vlak) ok=ok && (c>1-1e-12 || c<1e-12);
            else if (w.d.soort==Drager::cilinder) ok=ok && c>1-1e-12;
            else ok=false;
        }
        if (!ok) continue;
        std::size_t k=hoogten(n);
        if (!gevonden || k<minst || (k==minst && 4*std::abs(n.z)+2*std::abs(n.y)+std::abs(n.x)>4*std::abs(L.a.z)+2*std::abs(L.a.y)+std::abs(L.a.x)+1e-12)) {
            L.a=n; minst=k; gevonden=true;
        }
    }
    if (!gevonden)
        throw NietOndersteund("offset: lichaam niet 2,5D (elk vlak moet loodrecht op of evenwijdig aan één as staan, "
                              "met alleen vlakke en cilindrische wanden); offset van een algemene B-rep nog niet");
    P x{1,0,0};
    if (std::abs(L.a.x)>=std::abs(L.a.y) && std::abs(L.a.x)>=std::abs(L.a.z)) x={0,1,0};
    L.e1=eenheid(x-L.a*dot(x,L.a));
    L.e2=vrij11::kruis(L.a,L.e1);
    // Hoogten van de kappen.
    std::vector<double> z;
    for (auto& v:r.vlakken) if (v.d.soort==Drager::vlak && std::abs(dot(eenheid(v.d.z),L.a))>.5) z.push_back(L.hoogte(v.d.o));
    std::stable_sort(z.begin(),z.end());
    std::vector<double> h;
    for (double t:z) if (h.empty() || t-h.back()>tol) h.push_back(t);
    eis(h.size()>=2,"offset: lichaam zonder twee kappen");
    for (std::size_t i=0;i+1<h.size();++i) {
        const double mid=(h[i]+h[i+1])/2;
        std::vector<El> el;
        for (std::size_t f=0;f<r.vlakken.size();++f) {
            const auto& v=r.vlakken[f];
            if (v.d.soort==Drager::vlak && std::abs(dot(eenheid(v.d.z),L.a))>.5) continue;
            const bool cil=v.d.soort==Drager::cilinder;
            P nuit=eenheid(v.d.z)*(v.zin?1.:-1.);
            P tau=vrij11::kruis(L.a,nuit);
            Q c=L.twee(v.d.o);
            struct Kr { double t; bool op; Q q; };
            std::vector<Kr> kr;
            for (auto& lus:v.lussen) for (int id:lus) {
                const auto& e=r.randen.at(std::abs(id)-1);
                P A=r.punten[e.a],B=r.punten[e.b];
                if (id<0) std::swap(A,B);
                double za=L.hoogte(A),zb=L.hoogte(B);
                if (!((za-mid)*(zb-mid)<0)) continue;
                Q qa=L.twee(A),qb=L.twee(B);
                eis(lengte(qa-qb)<=tol && lengte(L.twee(e.k(.5))-qa)<=tol,"offset: wandrand schuin op de as");
                double t=cil?wis::atan2(qa.y-c.y,qa.x-c.x)*(v.zin?1.:-1.):dot(L.richting(qa),tau);
                kr.push_back({t,zb>za,qa});
            }
            if (kr.empty()) {
                // Een volle cilinder (twee omlopende randlussen, geen staande rand) over deze hoogte.
                if (!cil) continue;
                double lo=1e300,hi=-1e300;
                for (auto& lus:v.lussen) for (int id:lus) {
                    const auto& e=r.randen.at(std::abs(id)-1);
                    for (P y:{r.punten[e.a],r.punten[e.b]}) { lo=std::min(lo,L.hoogte(y)); hi=std::max(hi,L.hoogte(y)); }
                }
                if (!(lo<mid && mid<hi)) continue;
                Q q{c.x+v.d.r,c.y};
                El e=cirkelboog(c,v.d.r,q,q,v.zin?1:-1);
                e.sleutel=(long long)f;
                el.push_back(e);
                continue;
            }
            std::stable_sort(kr.begin(),kr.end(),[](const Kr& a,const Kr& b) { return a.t<b.t; });
            const std::size_t n=kr.size();
            eis(n%2==0,"offset: wand met oneven aantal randen op een hoogte");
            std::size_t s=0;
            while (s<n && kr[s].op) ++s;
            eis(s<n,"offset: wand zonder begin op een hoogte");
            for (std::size_t j=0;j<n;j+=2) {
                const Kr& d=kr[(s+j)%n];
                const Kr& o=kr[(s+j+1)%n];
                eis(!d.op && o.op,"offset: wand met onverwachte doorsnede");
                El e;
                if (cil) e=cirkelboog(c,v.d.r,d.q,o.q,v.zin?1:-1);
                else {
                    eis(cil || ((s+j+1)%n>(s+j)%n),"offset: wand met onverwachte doorsnede");
                    e=lijnstuk(d.q,o.q);
                }
                e.sleutel=(long long)f;
                el.push_back(e);
            }
        }
        Laag lg;
        lg.z0=h[i]; lg.z1=h[i+1];
        lg.lussen=lussen(el,tol);
        for (auto& l:lg.lussen) {
            auto& v=lg.vlak.emplace_back();
            for (auto& e:l) { v.push_back(int(e.sleutel)); }
        }
        for (auto& l:lg.lussen) for (auto& e:l) e.sleutel=-1;
        L.lagen.push_back(std::move(lg));
    }
    return L;
}
}
