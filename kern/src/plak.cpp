// Vereniging van twee lichamen die elkaar alleen in samenvallende vlakke vlakken raken (route "rond"):
//
//   ["plak", gereedschap]
//
// Twee vlakke vlakken vallen samen als ze in hetzelfde vlak liggen met tegengestelde uitwendige
// normaal en dezelfde rand hebben (elk randpunt van het ene op de rand van het andere, op 1e-7 van de
// maat). Zo'n paar valt weg; elke rand van het weggevallen vlak van het lichaam wordt in de overige
// vlakken vervangen door de overeenkomstige rand van het gereedschap, zodat de vlakken van beide kanten
// één ribbe delen (ook waar ze elkaar daar raken, zoals een bol en een citroen langs een meridiaan).
// Een vlak vlak mag ook een B-splinelap zijn waarvan alle polen in één vlak liggen.
//
// De kern toetst dat de stukken elkaar niet overlappen: de inhoud van de vereniging is de som van de
// twee inhouden (op 1e-9), en de schil is gesloten (elke ribbe twee keer, in tegengestelde richting).
// Anders weigert hij: dan is het een gewone booleaanse vereniging.
#include "rolbal.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::rolbal {
namespace {
struct Vlakdrager { bool vlak=false; P n,o; };

Vlakdrager vlakdrager(const Stuk& s,double tol) {
    Vlakdrager v;
    if (s.d.soort==Drager::vlak) {
        v.vlak=true;
        P z=s.d.z/norm(s.d.z);
        v.n=s.zin?z:z*-1.; v.o=s.d.o;
        return v;
    }
    if (s.d.soort!=Drager::spline) return v;
    const auto& l=s.d.lap;
    std::vector<P> p;
    for (auto& rij:l.p) for (P q:rij) p.push_back(q);
    if (p.size()<3) return v;
    // Drie ver uiteen liggende polen.
    P a=p.front(),b=a;
    for (P q:p) if (norm(q-a)>norm(b-a)) b=q;
    P c=a;
    double best=0;
    for (P q:p) { double x=norm(kruis(b-a,q-a)); if (x>best) { best=x; c=q; } }
    if (!(best>0)) return v;
    P n=kruis(b-a,c-a);
    n=n/norm(n);
    for (P q:p) if (std::abs(dot(q-a,n))>tol) return v;
    // Richting: de natuurlijke normaal van de lap, met de zin van het vlak.
    auto j=l(.5,.5);
    P ln=kruis(j.du,j.dv);
    if (dot(ln,n)<0) n=n*-1.;
    v.vlak=true; v.n=s.zin?n:n*-1.; v.o=a;
    return v;
}

// Afstand van q tot een lus (dichtste punt per kromme).
double afstand(const nurbs::Lus& lus,P q) {
    double best=1e300;
    for (auto& k:lus) best=std::min(best,norm(k(dichtst(k,q))-q));
    return best;
}
bool zelfde_rand(const nurbs::Lus& a,const nurbs::Lus& b,double tol) {
    for (auto& k:a) for (int i=0;i<=16;++i) if (!(afstand(b,k(i/16.))<=tol)) return false;
    for (auto& k:b) for (int i=0;i<=16;++i) if (!(afstand(a,k(i/16.))<=tol)) return false;
    return true;
}
// Zelfde kromme (in een van beide richtingen): -1 tegengesteld, 1 gelijk, 0 anders.
int zelfde_kromme(const Kromme& a,const Kromme& b,double tol) {
    auto mid=[&](const Kromme& x,const Kromme& y) {
        for (double t:{.25,.5,.75}) if (!(norm(x(dichtst(x,y(t)))-y(t))<=tol)) return false;
        return true;
    };
    if (norm(a(0)-b(0))<=tol && norm(a(1)-b(1))<=tol && mid(a,b)) return 1;
    if (norm(a(0)-b(1))<=tol && norm(a(1)-b(0))<=tol && mid(a,b)) return -1;
    return 0;
}
double inhoud(const Romp& r) { return lichaam(r).meet_en_trianguleer(false).m.v; }
}

Romp plak(const Romp& a,const Romp& b) {
    double maat=1;
    for (auto* r:{&a,&b}) for (P p:r->punten) maat=std::max({maat,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    const double tol=1e-7*maat;
    auto sa=stukken(a),sb=stukken(b);
    std::vector<char> weg_a(sa.size(),0),weg_b(sb.size(),0);
    std::vector<std::pair<Kromme,Kromme>> vervang; // rand van het lichaam -> rand van het gereedschap
    int paren=0;
    for (std::size_t i=0;i<sa.size();++i) {
        auto va=vlakdrager(sa[i],tol);
        if (!va.vlak || sa[i].lussen.size()!=1) continue;
        for (std::size_t j=0;j<sb.size();++j) if (!weg_b[j]) {
            auto vb=vlakdrager(sb[j],tol);
            if (!vb.vlak || sb[j].lussen.size()!=1) continue;
            if (!(dot(va.n,vb.n)<-1+1e-9) || !(std::abs(dot(vb.o-va.o,va.n))<=tol)) continue;
            if (!zelfde_rand(sa[i].lussen[0],sb[j].lussen[0],tol)) continue;
            for (auto& ka:sa[i].lussen[0]) {
                bool gevonden=false;
                for (auto& kb:sb[j].lussen[0]) {
                    int z=zelfde_kromme(ka,kb,tol);
                    if (!z) continue;
                    vervang.push_back({ka,z>0?kb:nurbs::keer(kb)});
                    gevonden=true;
                    break;
                }
                eis(gevonden,"plak: de randen van twee samenvallende vlakken zijn anders verdeeld");
            }
            weg_a[i]=weg_b[j]=1;
            ++paren;
            break;
        }
    }
    eis(paren>0,"plak: geen samenvallende vlakke vlakken");
    std::vector<Stuk> uit;
    for (std::size_t i=0;i<sa.size();++i) if (!weg_a[i]) {
        Stuk s=sa[i];
        for (auto& l:s.lussen) for (auto& k:l) for (auto& [x,y]:vervang) {
            int z=zelfde_kromme(k,x,tol);
            if (z) { k=z>0?y:nurbs::keer(y); break; }
        }
        uit.push_back(std::move(s));
    }
    for (std::size_t j=0;j<sb.size();++j) if (!weg_b[j]) uit.push_back(sb[j]);
    Romp r=naai(uit);
    // Gesloten: elke ribbe precies twee keer, in tegengestelde richting.
    std::vector<int> heen(r.randen.size(),0),terug(r.randen.size(),0);
    for (auto& v:r.vlakken) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
    for (std::size_t i=0;i<r.randen.size();++i)
        eis(heen[i]==1 && terug[i]==1,"plak: de vereniging is geen gesloten schil");
    r.afwijking=std::max(a.afwijking,b.afwijking);
    // Geen overlap: de inhouden tellen op.
    const double va=inhoud(a),vb=inhoud(b),vr=inhoud(r);
    eis(va>0 && vb>0 && std::abs(vr-va-vb)<=1e-9*(va+vb),"plak: de lichamen overlappen (inhouden tellen niet op)");
    return r;
}
}
