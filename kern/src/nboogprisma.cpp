// Prisma op een boogomtrek (bogen en raaklijnen), eventueel met lossing, als gerichte NURBS-schil.
// De bogen worden rationale kwadratische Bézierstukken van hoogstens 90 graden. Bij lossing schuift
// de bovenomtrek naar binnen met dezelfde middelpunten: een boog en zijn verschoven boog spannen
// samen exact een kegelvlak op, een lijn en haar evenwijdige een vlak.
#include "nboogprisma.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
using Stuk=draairand::OmtrekStuk;

// Lokaal (u, v, t): omtrek in (u, v), uittrekken langs t.
struct Stelsel {
    char as;
    P op(double u,double v,double t) const { return as=='y' ? P{u,t,v} : P{u,v,t}; }
};

Kromme stuk(const Stuk& s,double t,const Stelsel& st) {
    const P a=st.op(s.sx,s.sy,t),b=st.op(s.ex,s.ey,t);
    if (!s.boog) return lijn(a,b);
    eis(s.r>0 && std::abs(s.da)>0 && std::abs(s.da)<2*pi,"boogprisma: ongeldige boog");
    const int n=int(std::ceil(std::abs(s.da)/(pi/2)-1e-12));
    const double h=s.da/n,w=wis::cos(h/2);
    Lus delen;
    P vorig=a;
    for (int i=0;i<n;++i) {
        const double m=s.a0+h*(i+0.5),e=s.a0+h*(i+1);
        const P midden=st.op(s.cx+s.r/w*wis::cos(m),s.cy+s.r/w*wis::sin(m),t);
        const P eind=i+1==n?b:st.op(s.cx+s.r*wis::cos(e),s.cy+s.r*wis::sin(e),t);
        delen.push_back(bezier({vorig,midden,eind},{1,w,1}));
        vorig=eind;
    }
    return delen.size()==1?delen.front():keten(delen);
}
}

std::optional<Lichaam> boogprisma(const draairand::BoogPrismaVorm& v) {
    if (v.kroon) return {};
    eis(v.onder.size()==v.boven.size() && v.onder.size()>=2 && v.z1>v.z0,"boogprisma: ongelijke omtrekken");
    const Stelsel st{v.as};
    // De afbeelding (u, v, t) -> (u, t, v) is een spiegeling: dan keren alle zinnen om.
    const bool spiegel=v.as=='y';
    Lichaam g;
    Lus onder,boven;
    for (std::size_t i=0;i<v.onder.size();++i) {
        const auto& a=v.onder[i];
        const auto& b=v.boven[i];
        eis(a.boog==b.boog && (!a.boog || (a.cx==b.cx && a.cy==b.cy && std::abs(a.da-b.da)<1e-12)),
            "boogprisma: boven- en onderomtrek passen niet");
        auto k=stuk(a,v.z0,st),q=stuk(b,v.z1,st);
        if (a.boog) g.voeg(regel(k,q),spiegel);
        else {
            Lus zij{k,lijn(k.p.back(),q.p.back()),keer(q),lijn(q.p.front(),k.p.front())};
            g.vlak(spiegel?keer(zij):zij);
        }
        onder.push_back(k);
        boven.push_back(q);
    }
    g.vlak(spiegel?onder:keer(onder));
    g.vlak(spiegel?keer(boven):boven);
    g.toets();
    return g;
}
}
