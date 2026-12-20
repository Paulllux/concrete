// Allplan-pariteit: bouwen, booleans met lijsten, snijden en delen, open vlakken (zie concrete.h en
// docs/ALLPLAN_API.md). Elke bewerking is een samenstelling van algemene bewerkingen van de kern:
//   - lappen::booleaans (met opties: losse delen, een open vlakkenlichaam als gereedschap, inprenten);
//   - nurbs::Lichaam (vlakken, lappen, regelvlakken), rolbal::omwenteling, noffset::schil;
//   - de exacte kern via de bestaande API (Lichaam::blok, doorsnede, schil ...).
#include "concrete_pariteit.h"
#include "../src/noffset.h"
#include "../src/step.h"
#include "../src/wis.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <optional>

namespace concrete {
namespace pariteit {

double lengte(P a) { return std::sqrt(inp(a,a)); }
P eenheid(P a,const char* wat) {
    const double l=lengte(a);
    if (!(l>0) || !std::isfinite(l)) throw Fout(std::string(wat)+": richting nul");
    return maal(a,1/l);
}
void eis(bool ok,const std::string& reden) { if (!ok) throw Fout(reden); }

namespace {
using wkern::vrij11::Lap;
using Rij=std::vector<double>;

// ---------------------------------------------------------------- B-splines in homogene coördinaten
using H=std::array<double,4>; // x w, y w, z w, w
H hom(NP p,double w) { return {p.x*w,p.y*w,p.z*w,w}; }
NP cart(const H& h) { return {h[0]/h[3],h[1]/h[3],h[2]/h[3]}; }
H mix(const H& a,const H& b,double t) { H r; for (int i=0;i<4;++i) r[i]=(1-t)*a[i]+t*b[i]; return r; }

struct HKromme { int g; Rij k; std::vector<H> p; };
HKromme naar_h(const nurbs::Kromme& c) {
    HKromme h{c.g,c.k,{}};
    for (std::size_t i=0;i<c.p.size();++i) h.p.push_back(hom(c.p[i],c.w[i]));
    return h;
}
nurbs::Kromme uit_h(const HKromme& h) {
    nurbs::Kromme c;
    c.g=h.g; c.k=h.k;
    for (auto& q:h.p) { c.p.push_back(cart(q)); c.w.push_back(q[3]); }
    return c;
}
// Eén knoop t invoegen (Boehm).
void voeg_in(HKromme& c,double t) {
    const int p=c.g;
    const int n=int(c.p.size())-1;
    int s=p;
    while (s<n && c.k[std::size_t(s+1)]<=t) ++s;
    std::vector<H> q(c.p.size()+1);
    for (int i=0;i<=n+1;++i) {
        if (i<=s-p) q[std::size_t(i)]=c.p[std::size_t(i)];
        else if (i>s) q[std::size_t(i)]=c.p[std::size_t(i-1)];
        else {
            const double d=c.k[std::size_t(i+p)]-c.k[std::size_t(i)];
            const double a=d>0?(t-c.k[std::size_t(i)])/d:0;
            q[std::size_t(i)]=mix(c.p[std::size_t(i-1)],c.p[std::size_t(i)],a);
        }
    }
    c.p=std::move(q);
    c.k.insert(c.k.begin()+s+1,t);
}
// Bézierstukken tussen de breukpunten (die van de kromme en extra), elk verhoogd tot graad p.
std::vector<std::vector<H>> bezier_stukken(HKromme c,const Rij& breuken,int p) {
    Rij alle;
    for (double t:c.k) if (t>0 && t<1) alle.push_back(t);
    for (double t:breuken) if (t>0 && t<1) alle.push_back(t);
    std::stable_sort(alle.begin(),alle.end());
    Rij uniek;
    for (double t:alle) if (uniek.empty() || t>uniek.back()) uniek.push_back(t);
    for (double t:uniek) {
        int m=int(std::count(c.k.begin(),c.k.end(),t));
        while (m<c.g) { voeg_in(c,t); ++m; }
    }
    std::vector<std::vector<H>> uit;
    for (std::size_t j=0;j*std::size_t(c.g)+std::size_t(c.g)<c.p.size();++j) {
        std::vector<H> b(c.p.begin()+std::ptrdiff_t(j*std::size_t(c.g)),c.p.begin()+std::ptrdiff_t(j*std::size_t(c.g)+std::size_t(c.g)+1));
        // Graadverhoging met één, tot p.
        while (int(b.size())-1<p) {
            const int n=int(b.size())-1;
            std::vector<H> e(b.size()+1);
            e.front()=b.front(); e.back()=b.back();
            for (int i=1;i<=n;++i) e[std::size_t(i)]=mix(b[std::size_t(i)],b[std::size_t(i-1)],double(i)/(n+1));
            b=std::move(e);
        }
        uit.push_back(std::move(b));
    }
    return uit;
}
Rij breukpunten(const nurbs::Kromme& c) {
    Rij b;
    for (double t:c.k) if (t>0 && t<1 && (b.empty() || t>b.back())) b.push_back(t);
    return b;
}
// Twee krommen met dezelfde graad en knopen (zelfde vorm): stuksgewijze Bézier op de vereniging van de breukpunten.
std::pair<nurbs::Kromme,nurbs::Kromme> compatibel(const nurbs::Kromme& a,const nurbs::Kromme& b) {
    if (a.g==b.g && a.k==b.k) return {a,b};
    const int p=std::max(a.g,b.g);
    Rij br=breukpunten(a);
    for (double t:breukpunten(b)) br.push_back(t);
    std::stable_sort(br.begin(),br.end());
    Rij u;
    for (double t:br) if (u.empty() || t>u.back()) u.push_back(t);
    auto maak=[&](const nurbs::Kromme& c) {
        auto st=bezier_stukken(naar_h(c),u,p);
        HKromme h;
        h.g=p;
        h.k.assign(std::size_t(p+1),0.);
        for (double t:u) h.k.insert(h.k.end(),std::size_t(p),t);
        h.k.insert(h.k.end(),std::size_t(p+1),1.);
        h.p.push_back(st.front().front());
        for (auto& s:st) h.p.insert(h.p.end(),s.begin()+1,s.end());
        return uit_h(h);
    };
    return {maak(a),maak(b)};
}

// ---------------------------------------------------------------- open vlakken
void toets_open(const nurbs::Lichaam& g) {
    eis(!g.velden.empty(),"leeg vlakkenlichaam");
    std::vector<int> heen(g.ribben.size()),terug(g.ribben.size());
    for (auto& v:g.velden) for (auto& lus:v.lussen) {
        eis(!lus.empty(),"lege lus");
        for (std::size_t i=0;i<lus.size();++i) {
            const int id=lus[i],nx=lus[(i+1)%lus.size()];
            const auto& e=g.ribben.at(std::size_t(std::abs(id)-1));
            const auto& f=g.ribben.at(std::size_t(std::abs(nx)-1));
            eis((id>0?e.b:e.a)==(nx>0?f.a:f.b),"niet aansluitende ribben in lus");
            eis(++(id>0?heen:terug)[std::size_t(std::abs(id)-1)]==1,"ribbe dubbel in dezelfde zin gebruikt");
        }
    }
}

// Windingsgetal van een gesloten net om q (som van de ruimtehoeken).
double winding(const Weergave& w,P q) {
    double som=0;
    auto pt=[&](std::uint32_t i){ return P{w.punten[3*i]-q.x,w.punten[3*i+1]-q.y,w.punten[3*i+2]-q.z}; };
    for (std::size_t t=0;t+2<w.driehoeken.size();t+=3) {
        const P a=pt(w.driehoeken[t]),b=pt(w.driehoeken[t+1]),c=pt(w.driehoeken[t+2]);
        const double la=lengte(a),lb=lengte(b),lc=lengte(c);
        const double teller=inp(a,uitp(b,c));
        const double noemer=la*lb*lc+inp(a,b)*lc+inp(b,c)*la+inp(c,a)*lb;
        som+=2*wkern::wis::atan2(teller,noemer);
    }
    return som/(4*3.14159265358979323846);
}
double maat(const nurbs::Lichaam& g) {
    NP lo=g.punten.front(),hi=lo;
    for (auto& e:g.ribben) for (auto& q:e.kromme.p) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return std::max(1e-9,wkern::vrij11::norm(hi-lo));
}
// De vlakken in een deel opnieuw genummerd (punten en ribben in hun oorspronkelijke volgorde).
nurbs::Lichaam uitsnede(const nurbs::Lichaam& g,const std::vector<std::size_t>& vlakken) {
    std::vector<int> rib(g.ribben.size(),0);
    for (auto f:vlakken) for (auto& l:g.velden[f].lussen) for (int id:l) rib[std::size_t(std::abs(id)-1)]=1;
    std::vector<int> pt(g.punten.size(),-1);
    nurbs::Lichaam d;
    for (std::size_t i=0;i<g.ribben.size();++i) if (rib[i]) { pt[g.ribben[i].a]=1; pt[g.ribben[i].b]=1; }
    for (std::size_t i=0;i<g.punten.size();++i) if (pt[i]>=0) { pt[i]=int(d.punten.size()); d.punten.push_back(g.punten[i]); }
    int n=0;
    for (std::size_t i=0;i<g.ribben.size();++i) if (rib[i]) {
        rib[i]=++n;
        auto e=g.ribben[i];
        e.a=wkern::Id(pt[e.a]); e.b=wkern::Id(pt[e.b]);
        d.ribben.push_back(std::move(e));
    }
    for (auto f:vlakken) {
        auto v=g.velden[f];
        for (auto& l:v.lussen) for (int& id:l) id=id>0?rib[std::size_t(id-1)]:-rib[std::size_t(-id-1)];
        for (int& id:v.zijde) if (id) id=id>0?rib[std::size_t(id-1)]:-rib[std::size_t(-id-1)];
        d.velden.push_back(std::move(v));
    }
    d.afwijking=g.afwijking;
    return d;
}
} // namespace

namespace {
// Gauss-Legendre met 16 punten op [0, 1].
const std::vector<std::array<double,2>>& gauss16() {
    static const std::vector<std::array<double,2>> g=[]{
        const int n=16;
        std::vector<std::array<double,2>> r;
        for (int i=1;i<=n;++i) {
            double x=wkern::wis::cos(wkern::pi_d*(i-.25)/(n+.5)),d=0;
            for (int it=0;it<100;++it) {
                double p0=1,p1=x;
                for (int k=2;k<=n;++k) { const double p2=((2*k-1)*x*p1-(k-1)*p0)/k; p0=p1; p1=p2; }
                d=n*(x*p1-p0)/(x*x-1);
                const double dx=p1/d;
                x-=dx;
                if (std::abs(dx)<1e-16) break;
            }
            r.push_back({(1-x)/2,1/((1-x*x)*d*d)});
        }
        return r;
    }();
    return g;
}
Rij spannen(const Rij& k) {
    Rij s;
    for (double t:k) if (s.empty() || t>s.back()) s.push_back(t);
    return s;
}
}

void open_maat(const nurbs::Lichaam& g,Massa& m) {
    double A=0;
    P S{};
    bool exact=true;
    std::vector<int> benaderd;
    for (std::size_t f=0;f<g.velden.size();++f) {
        const auto& v=g.velden[f];
        if (!v.lap.gu && !v.straal) {
            // Vlak vlak: A = 1/2 som over de lussen van ((C - c) x C') . n.
            const NP n=v.n/wkern::vrij11::norm(v.n);
            double a=0;
            for (auto& lus:v.lussen) for (int id:lus) {
                const auto& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
                const Rij sp=spannen(k.k);
                double r=0;
                for (std::size_t i=0;i+1<sp.size();++i) for (auto& [t,w]:gauss16()) {
                    const double x=sp[i]+(sp[i+1]-sp[i])*t;
                    const auto [p,d]=k.raak(x);
                    r+=w*(sp[i+1]-sp[i])*wkern::vrij11::dot(wkern::vrij11::kruis(p-v.c,d),n);
                }
                a+=id>0?r:-r;
            }
            A+=a/2;
        } else if (v.lap.gu && v.volledig) {
            const Rij su=spannen(v.lap.ku),sv=spannen(v.lap.kv);
            for (std::size_t i=0;i+1<su.size();++i) for (std::size_t j=0;j+1<sv.size();++j)
                for (auto& [x,wx]:gauss16()) for (auto& [y,wy]:gauss16()) {
                    const double du=su[i+1]-su[i],dv=sv[j+1]-sv[j];
                    const auto J=v.lap(su[i]+du*x,sv[j]+dv*y);
                    const double d=wkern::vrij11::norm(wkern::vrij11::kruis(J.du,J.dv))*wx*wy*du*dv;
                    A+=d; S=plus(S,maal(cp(J.p),d));
                }
        } else { exact=false; benaderd.push_back(int(f)); }
    }
    if (!benaderd.empty()) {
        const auto w=vernet(g,1e-5*maat(g));
        for (auto& f:w.vlakken) if (std::find(benaderd.begin(),benaderd.end(),f.id)!=benaderd.end())
            for (std::uint32_t t=f.eerste;t<f.eerste+f.aantal;++t) {
                auto q=[&](std::uint32_t k){ return P{w.punten[3*k],w.punten[3*k+1],w.punten[3*k+2]}; };
                const P a=q(w.driehoeken[3*t]),b=q(w.driehoeken[3*t+1]),c=q(w.driehoeken[3*t+2]);
                const double d=lengte(uitp(min(b,a),min(c,a)))/2;
                A+=d; S=plus(S,maal(plus(a,plus(b,c)),d/3));
            }
    }
    m.volume=0; m.volume_fout=0;
    m.oppervlakte=A;
    m.oppervlakte_fout=exact?1e-13*A:1e-4*A;
    m.exact=exact;
    if (A>0) m.zwaartepunt=maal(S,1/A);
}

double gerichte_inhoud(const nurbs::Lichaam& g) {
    const auto w=vernet(g,1e-3*maat(g));
    double v=0;
    auto pt=[&](std::uint32_t i){ return P{w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; };
    for (std::size_t t=0;t+2<w.driehoeken.size();t+=3)
        v+=inp(pt(w.driehoeken[t]),uitp(pt(w.driehoeken[t+1]),pt(w.driehoeken[t+2])))/6;
    return v;
}

std::vector<nurbs::Lichaam> splits(const nurbs::Lichaam& g) {
    const std::size_t n=g.velden.size();
    std::vector<std::size_t> groep(n);
    for (std::size_t i=0;i<n;++i) groep[i]=i;
    auto vind=[&](std::size_t i){ while (groep[i]!=i) i=groep[i]=groep[groep[i]]; return i; };
    std::vector<std::size_t> eerste(g.ribben.size(),n);
    for (std::size_t j=0;j<n;++j) for (auto& l:g.velden[j].lussen) for (int id:l) {
        auto& e=eerste[std::size_t(std::abs(id)-1)];
        if (e==n) e=j;
        else { const auto a=vind(j),b=vind(e); if (a!=b) groep[std::max(a,b)]=std::min(a,b); }
    }
    std::map<std::size_t,std::vector<std::size_t>> comp;
    for (std::size_t j=0;j<n;++j) comp[vind(j)].push_back(j);
    if (comp.size()==1 && g.holten.empty()) {
        auto d=g;
        d.delen=false;
        return {d};
    }
    std::vector<nurbs::Lichaam> buiten,holten;
    std::vector<double> vb,vh;
    for (auto& [w,vlakken]:comp) {
        auto d=uitsnede(g,vlakken);
        const double v=gerichte_inhoud(d);
        if (v>=0) { buiten.push_back(std::move(d)); vb.push_back(v); }
        else { holten.push_back(std::move(d)); vh.push_back(v); }
    }
    eis(!buiten.empty(),"alleen naar binnen gerichte schillen");
    std::vector<std::vector<std::size_t>> in(buiten.size());
    if (!holten.empty()) {
        std::vector<Weergave> net;
        for (auto& b:buiten) net.push_back(vernet(b,1e-3*maat(b)));
        for (std::size_t h=0;h<holten.size();++h) {
            const P q=cp(holten[h].punten.front());
            std::size_t beste=buiten.size();
            for (std::size_t b=0;b<buiten.size();++b)
                if (std::abs(winding(net[b],q))>.5 && (beste==buiten.size() || vb[b]<vb[beste])) beste=b;
            eis(beste<buiten.size(),"holte buiten elk deel");
            in[beste].push_back(h);
        }
    }
    std::vector<nurbs::Lichaam> uit;
    for (std::size_t b=0;b<buiten.size();++b) {
        if (in[b].empty()) { uit.push_back(std::move(buiten[b])); continue; }
        std::vector<nurbs::Lichaam> st{buiten[b]};
        std::vector<wkern::Id> grens;
        std::size_t f=buiten[b].velden.size();
        for (auto h:in[b]) { grens.push_back(wkern::Id(f)); f+=holten[h].velden.size(); st.push_back(holten[h]); }
        auto d=wkern::lappen::samen(st);
        d.holten=grens;
        d.toets();
        uit.push_back(std::move(d));
    }
    return uit;
}

nurbs::Lichaam pak_samen(const nurbs::Lichaam& g,const char* wat) {
    eis(!g.velden.empty(),std::string(wat)+": leeg lichaam");
    auto d=splits(g);
    if (d.size()==1) return d.front();
    for (auto& x:d) eis(x.holten.empty(),std::string(wat)+": losse delen met holten in één lichaam (gebruik delen)");
    auto s=wkern::lappen::samen(d);
    s.delen=true;
    s.toets();
    return s;
}

nurbs::Lichaam doos(P o,P ex,P ey,P ez,double a,double b,double c) {
    auto q=[&](int i,int j,int k){ return np(plus(o,plus(maal(ex,a*i),plus(maal(ey,b*j),maal(ez,c*k))))); };
    auto vlak=[&](std::array<NP,4> h,nurbs::Lichaam& g) {
        nurbs::Lus l;
        for (int i=0;i<4;++i) l.push_back(nurbs::lijn(h[std::size_t(i)],h[std::size_t((i+1)%4)]));
        g.vlak(l);
    };
    nurbs::Lichaam g;
    vlak({q(0,0,0),q(0,1,0),q(1,1,0),q(1,0,0)},g);
    vlak({q(0,0,1),q(1,0,1),q(1,1,1),q(0,1,1)},g);
    vlak({q(0,0,0),q(1,0,0),q(1,0,1),q(0,0,1)},g);
    vlak({q(0,1,0),q(0,1,1),q(1,1,1),q(1,1,0)},g);
    vlak({q(0,0,0),q(0,0,1),q(0,1,1),q(0,1,0)},g);
    vlak({q(1,0,0),q(1,1,0),q(1,1,1),q(1,0,1)},g);
    g.toets();
    return g;
}

nurbs::Kromme kern(const Kromme& k) {
    eis(k.graad>=1 && k.graad<=15,"kromme: graad 1 tot 15");
    const std::size_t n=k.polen.size();
    eis(n>std::size_t(k.graad),"kromme: te weinig polen voor de graad");
    nurbs::Kromme c;
    c.g=k.graad;
    for (auto& p:k.polen) {
        eis(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && lengte(p)<=1e5,
            "kromme: pool niet eindig of verder dan 100 m van de oorsprong");
        c.p.push_back(np(p));
    }
    if (k.gewichten.empty()) c.w.assign(n,1.);
    else {
        eis(k.gewichten.size()==n,"kromme: één gewicht per pool");
        for (double w:k.gewichten) eis(w>0 && std::isfinite(w),"kromme: gewicht moet positief zijn");
        c.w=k.gewichten;
    }
    if (k.knopen.empty()) {
        c.k.assign(std::size_t(k.graad+1),0.);
        const std::size_t binnen=n-std::size_t(k.graad)-1;
        for (std::size_t i=1;i<=binnen;++i) c.k.push_back(double(i)/double(binnen+1));
        c.k.insert(c.k.end(),std::size_t(k.graad+1),1.);
    } else {
        eis(k.knopen.size()==n+std::size_t(k.graad)+1,"kromme: knopenrij met polen + graad + 1 waarden");
        c.k=k.knopen;
        eis(std::is_sorted(c.k.begin(),c.k.end()),"kromme: knopen niet oplopend");
        for (int i=0;i<=k.graad;++i) eis(c.k[std::size_t(i)]==0 && c.k[c.k.size()-1-std::size_t(i)]==1,
                                         "kromme: knopen ingeklemd op [0, 1]");
        for (std::size_t i=1;i<n;++i) eis(c.k[i]<c.k[i+std::size_t(k.graad)],"kromme: te veel gelijke knopen");
    }
    return c;
}
std::vector<nurbs::Kromme> kern(const Pad& pad) {
    eis(!pad.empty(),"leeg pad");
    std::vector<nurbs::Kromme> uit;
    for (auto& k:pad) uit.push_back(kern(k));
    for (std::size_t i=1;i<uit.size();++i)
        eis(wkern::vrij11::norm(uit[i].p.front()-uit[i-1].p.back())<=1e-9*std::max(1.,wkern::vrij11::norm(uit[i].p.front())),
            "pad: krommen sluiten niet aan");
    for (auto& k:uit) k.p.front()=k.p.front(); // eindpunten blijven zoals gegeven
    for (std::size_t i=1;i<uit.size();++i) uit[i].p.front()=uit[i-1].p.back();
    return uit;
}
Kromme api(const nurbs::Kromme& c) {
    Kromme k;
    k.graad=c.g; k.knopen=c.k; k.gewichten=c.w;
    for (auto& p:c.p) k.polen.push_back(cp(p));
    return k;
}
bool gesloten(const Pad& p) {
    if (p.empty()) return false;
    return lengte(min(p.back().einde(),p.front().begin()))<=1e-9*std::max(1.,lengte(p.front().begin()));
}

Lichaam vrij_lichaam(nurbs::Lichaam g,bool open) {
    auto t=std::make_shared<Toestand>();
    if (open) toets_open(g); else g.toets();
    t->open=open;
    t->schil=std::make_shared<const nurbs::Lichaam>(std::move(g));
    return Lichaam(t);
}
const nurbs::Lichaam& vorm(const Lichaam& l,const char* wat) {
    eis(l.toestand()!=nullptr,std::string(wat)+": leeg lichaam");
    return schil_van(*l.toestand());
}
wkern::rolbal::Romp romp(const nurbs::Lichaam& g) {
    return wkern::rolbal::lees_step_tekst(wkern::step_tekst(g),true);
}
} // namespace pariteit

using namespace pariteit;

// ---------------------------------------------------------------- krommen
Kromme Kromme::lijn(P a,P b) {
    eis(lengte(min(b,a))>0,"lijn: twee gelijke punten");
    Kromme k;
    k.graad=1; k.polen={a,b};
    return k;
}
Kromme Kromme::boog(P m,P as,P begin,double graden) {
    const P n=eenheid(as,"boog");
    eis(graden>0 && graden<=360,"boog: hoek tussen 0 en 360 graden");
    const P r=min(begin,m);
    const double rho=lengte(r);
    eis(rho>0,"boog: begin in het middelpunt");
    eis(std::abs(inp(r,n))<=1e-9*rho,"boog: begin niet in het vlak loodrecht op de as");
    P eind=begin;
    if (graden<360) {
        const double a=graden*wkern::pi_d/180,c=wkern::wis::cos(a),s=wkern::wis::sin(a);
        eind=plus(m,plus(maal(r,c),maal(uitp(n,r),s)));
    }
    return api(vang("boog",[&]{ return wkern::rolbal::boog(np(m),np(n),np(begin),np(eind)); }));
}
Kromme Kromme::spline(int graad,std::vector<P> polen,std::vector<double> knopen,std::vector<double> gewichten) {
    Kromme k;
    k.graad=graad; k.polen=std::move(polen); k.knopen=std::move(knopen); k.gewichten=std::move(gewichten);
    kern(k);
    return k;
}
P Kromme::punt(double t) const {
    eis(t>=0 && t<=1,"kromme: parameter buiten [0, 1]");
    return cp(kern(*this)(t));
}
Pad polylijn(const std::vector<P>& punten,bool dicht) {
    eis(punten.size()>=2,"polylijn: minstens twee punten");
    Pad p;
    for (std::size_t i=0;i+1<punten.size();++i) p.push_back(Kromme::lijn(punten[i],punten[i+1]));
    if (dicht && lengte(min(punten.back(),punten.front()))>0) p.push_back(Kromme::lijn(punten.back(),punten.front()));
    return p;
}
Pad als_pad(const Schets& s) {
    Pad p;
    for (auto& k:vang("schets",[&]{ return schets_krommen(s); })) p.push_back(api(k));
    return p;
}

bool is_open(const Lichaam& l) { return l.toestand() && l.toestand()->open; }

Lichaam vlak_los(const Lichaam& l,int f) {
    const auto& g=vorm(l,"vlak los");
    eis(f>=0 && std::size_t(f)<g.velden.size(),"vlak los: onbekend vlak "+std::to_string(f));
    return vrij_lichaam(uitsnede(g,{std::size_t(f)}),true);
}

Lichaam gespiegeld(const Lichaam& l,P c,P n) {
    n=eenheid(n,"spiegelen");
    auto g=vorm(l,"spiegelen");
    const NP N=np(n),C=np(c);
    auto M=[&](NP p){ return p-N*(2*wkern::vrij11::dot(N,p-C)); };
    auto Rr=[&](NP d){ return d-N*(2*wkern::vrij11::dot(N,d)); };
    for (auto& p:g.punten) p=M(p);
    for (auto& e:g.ribben) for (auto& p:e.kromme.p) p=M(p);
    for (auto& v:g.velden) {
        for (auto& rij:v.lap.p) for (auto& p:rij) p=M(p);
        v.c=M(v.c); v.n=Rr(v.n);
        // Een spiegeling keert de draaizin: de lussen andersom, de natuurlijke normaal van een lap ook.
        for (auto& lus:v.lussen) { std::reverse(lus.begin(),lus.end()); for (int& id:lus) id=-id; }
        if (v.lap.gu) v.om=!v.om;
        if (v.analytisch) {
            auto a=*v.analytisch;
            a.o=M(a.o); a.z=Rr(a.z); a.x=Rr(a.x);
            v.analytisch=std::make_shared<const nurbs::Analytisch>(a);
        }
    }
    return vang("spiegelen",[&]{ return vrij_lichaam(std::move(g),is_open(l)); });
}

Lichaam geschaald(const Lichaam& l,double k,P c) {
    eis(k>0 && std::isfinite(k),"schalen: factor moet positief zijn");
    auto g=vorm(l,"schalen");
    const NP C=np(c);
    return vang("schalen",[&]{
        g.schaal(k,C);
        for (auto& v:g.velden) if (v.analytisch) {
            auto a=*v.analytisch;
            a.o=C+(a.o-C)*k; a.r*=k;
            if (a.soort==4) a.k*=k; // torus: grote straal
            v.analytisch=std::make_shared<const nurbs::Analytisch>(a);
        }
        return vrij_lichaam(std::move(g),is_open(l));
    });
}

// ---------------------------------------------------------------- booleans met lijsten
Lichaam vereniging(const Lichaam& a,const std::vector<Lichaam>& b) {
    Lichaam r=a;
    for (auto& x:b) r=r.vereniging(x);
    return r;
}
Lichaam verschil(const Lichaam& a,const std::vector<Lichaam>& b) {
    Lichaam r=a;
    for (auto& x:b) r=r.verschil(x);
    return r;
}
Lichaam doorsnede(const Lichaam& a,const std::vector<Lichaam>& b) {
    Lichaam r=a;
    for (auto& x:b) r=r.doorsnede(x);
    return r;
}

// ---------------------------------------------------------------- snijden en delen
std::vector<Lichaam> delen(const Lichaam& l) {
    eis(!l.leeg(),"delen: leeg lichaam");
    if (is_open(l)) return {l};
    const auto& g=vorm(l,"delen");
    auto d=vang("delen",[&]{ return splits(g); });
    if (d.size()==1 && g.holten.size()==d.front().holten.size() && !g.delen) return {l};
    std::vector<Lichaam> uit;
    for (auto& x:d) uit.push_back(vrij_lichaam(std::move(x)));
    return uit;
}

namespace {
// q gedraaid om de as door c (graden), met cos en sin exact bij veelvouden van 90 graden (zoals Lichaam::gedraaid).
P om_as(P q,P c,P as,double graden) {
    const double l=lengte(as);
    eis(l>0,"draaiing: as nul");
    as=maal(as,1/l);
    const double a=graden*wkern::pi_d/180;
    double cs=wkern::wis::cos(a),sn=wkern::wis::sin(a);
    for (double* x:{&cs,&sn}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    const P v=plus(q,maal(c,-1));
    const P k=uitp(as,v);
    const P r=plus(plus(maal(v,cs),maal(k,sn)),maal(as,inp(as,v)*(1-cs)));
    return plus(c,r);
}
}

std::pair<Lichaam,Lichaam> snijd_met_vlak(const Lichaam& l,P p,P n) {
    eis(!l.leeg(),"snijden met een vlak: leeg lichaam");
    eis(!is_open(l),"snijden met een vlak: open vlakkenlichaam");
    // Een gedraaid lichaam (symbolisch: het lichaam vóór de draaiingen en de draaiingen zelf): het vlak eerst terug
    // naar het assenstelsel van dat lichaam en daar één keer op het rooster (de normaal als richting op 1e-12 van
    // haar grootste component, het punt op het nm-rooster), daar gesneden en de helften weer gedraaid. Een snede na
    // een draaiing in graden (het vlak als afgeronde doubles) valt zo exact samen met een vlak van het lichaam waar
    // ze dat bedoelt, in plaats van er splinters van 1e-15 mm naast te laten.
    if (const auto& t=*l.toestand(); t.lokaal && !t.draaiingen.empty()) {
        P pl=p,nl=n;
        for (auto it=t.draaiingen.rbegin();it!=t.draaiingen.rend();++it) {
            pl=om_as(pl,it->punt,it->as,-it->graden);
            nl=om_as(nl,{0,0,0},it->as,-it->graden);
        }
        const double m=std::max({std::abs(nl.x),std::abs(nl.y),std::abs(nl.z)});
        eis(m>0 && std::isfinite(m),"snijden met een vlak: normaal nul");
        auto richting=[&](double x) { const double y=std::nearbyint(x/m*1e12)/1e12; return y==0?0.:y; };
        auto nm=[](double x) { const double y=std::nearbyint(x*1e6)/1e6; return y==0?0.:y; };
        nl={richting(nl.x),richting(nl.y),richting(nl.z)};
        pl={nm(pl.x),nm(pl.y),nm(pl.z)};
        try {
            auto [a,b]=snijd_met_vlak(Lichaam(t.lokaal),pl,nl);
            // Terug gedraaid als meetkunde (elk punt, elke pool en elke drager één keer), met de draaiingen symbolisch
            // erbij; niet het recept opnieuw door de exacte kern met gedraaide vormen: daar vallen de vlakken die hier
            // exact samenvielen weer bijna samen.
            auto via_recept=[&](Lichaam h) {
                for (auto& d:t.draaiingen) h=h.gedraaid(d.punt,d.as,d.graden);
                return h;
            };
            auto terug=[&](const Lichaam& h)->Lichaam {
                if (h.leeg()) return h;
                // Een helft uit meer losse delen heeft geen enkele schil: dan via het recept (zoals Lichaam::gedraaid).
                nurbs::Lichaam g;
                try { g=vorm(h,"snijden met een vlak"); }
                catch (const std::exception&) { return via_recept(h); }
                auto R=[&](NP v,bool punt) {
                    P q{v.x,v.y,v.z};
                    for (auto& d:t.draaiingen) q=om_as(q,punt?d.punt:P{0,0,0},d.as,d.graden);
                    return np(q);
                };
                for (auto& q:g.punten) q=R(q,true);
                for (auto& e:g.ribben) for (auto& q:e.kromme.p) q=R(q,true);
                for (auto& v:g.velden) {
                    for (auto& rij:v.lap.p) for (auto& q:rij) q=R(q,true);
                    v.c=R(v.c,true); v.n=R(v.n,false);
                    if (v.analytisch) {
                        auto x=*v.analytisch;
                        x.o=R(x.o,true); x.z=R(x.z,false); x.x=R(x.x,false);
                        v.analytisch=std::make_shared<const nurbs::Analytisch>(x);
                    }
                }
                g.toets();
                auto u=std::make_shared<Toestand>();
                u->schil=std::make_shared<const nurbs::Lichaam>(std::move(g));
                u->lokaal=h.toestand();
                u->draaiingen=t.draaiingen;
                return Lichaam(u);
            };
            return {terug(a),terug(b)};
        } catch (const std::exception&) {}
    }
    // Ligt de normaal precies op het raster van de kern (grootste component 1, de andere op 1e-12: gehele of eindige
    // decimale verhoudingen)? Dan kan het vlak exact gegeven worden (zie de cilinder hieronder).
    const P n0=n;
    const double nm=std::max({std::abs(n.x),std::abs(n.y),std::abs(n.z)});
    eis(nm>0 && std::isfinite(nm),"snijden met een vlak: normaal nul");
    bool op_raster=true;
    for (double c:{n.x,n.y,n.z}) op_raster=op_raster && std::nearbyint(c/nm*1e12)/1e12==c/nm;
    n=eenheid(n,"snijden met een vlak");
    // Assen van het vlak: ex loodrecht op n, ey = n x ex.
    const P hulp=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    const P ex=eenheid(uitp(hulp,n),"snijden met een vlak"),ey=uitp(n,ex);
    const Doos d=grenzen(l,ex,ey,n);
    const double h=inp(p,n);
    const double schaal=std::max(1e-9,lengte(min(d.hoog,d.laag)));
    // Helemaal aan één kant: alleen als de doos daar met een marge (1e-9 van haar grootte) ligt. Dichterbij
    // beslist de bewerking zelf (een splinter van 1e-11 mm verdween vroeger stil met 1e-12 van de ligging).
    const double marge=1e-9*std::max(1e-9,lengte(min(d.hoog,d.laag)));
    if (d.laag.z-h>marge) return {l,Lichaam()};
    if (h-d.hoog.z>marge) return {Lichaam(),l};
    // Een kant zonder inhoud is een leeg lichaam (de bewerking kan dat als weigering melden).
    auto of_leeg_ruw=[](const std::function<Lichaam()>& f) {
        try { return f(); }
        catch (const Fout& e) { if (std::string(e.what()).find("leeg lichaam")!=std::string::npos) return Lichaam(); throw; }
    };
    // Zelfcontrole: de twee helften samen zijn het lichaam (inhoud, binnen de foutgrenzen die de kern zelf opgeeft en
    // 1e-9 van de inhoud). Een vlak dat het lichaam alleen raakt (in één punt van een rand) liet de doorsnede het hele
    // snijblok teruggeven: stil fout. Dan weigeren met de reden; geen tolerantie op de vorm.
    auto inhoud=[](const Lichaam& x)->std::pair<double,double> {
        if (x.leeg()) return {0.,0.};
        const auto& t=*x.toestand();
        if (t.brep || t.model) { const Massa m=x.massa(); return {m.volume,m.volume_fout}; }
        const auto& g=*t.schil;
        const auto b=g.meet_en_trianguleer(false);
        return {b.m.v,b.m.dv+g.afwijking*b.m.a};
    };
    auto helften=[&](const std::function<Lichaam()>& voor,const std::function<Lichaam()>& achter) {
        std::pair<Lichaam,Lichaam> r{of_leeg_ruw(voor),of_leeg_ruw(achter)};
        // Een lege helft terwijl het lichaam punten verder dan de marge aan beide kanten van het vlak heeft (grenzen:
        // punten op het lichaam zelf): onmogelijk, ook als de inhouden optellen (het hele lichaam aan één kant).
        if ((r.first.leeg() || r.second.leeg()) && d.laag.z<h-marge && d.hoog.z>h+marge)
            throw Fout("snijden met een vlak: een helft is leeg, maar het lichaam ligt aan beide kanten van het vlak");
        const auto [v0,f0]=inhoud(l);
        const auto [v1,f1]=inhoud(r.first);
        const auto [v2,f2]=inhoud(r.second);
        const double rest=std::abs(v1+v2-v0);
        if (!(rest<=f0+f1+f2+1e-9*std::abs(v0))) {
            char b[240];
            std::snprintf(b,sizeof b,"snijden met een vlak: de helften (%.9g en %.9g) tellen niet op tot het lichaam (%.9g); "
                          "raakt het vlak het lichaam alleen?",v1,v2,v0);
            throw Fout(b);
        }
        return r;
    };
    // Een normaal langs een as: de halve ruimte als blok langs de assen, zonder draaiing (het snijvlak precies op h;
    // een draaiing over een hoek uit atan2 legt de hoek op 1e-9 graad en het vlak tot 1e-11 mm ernaast).
    {
        int k=-1;
        const double c[3]={n.x,n.y,n.z};
        for (int q=0;q<3;++q) if (c[q]!=0) k=k<0?q:3;
        if (k>=0 && k<3 && !l.toestand()->ops.empty()) {
            const Doos w=grenzen(l,{1,0,0},{0,1,0},{0,0,1});
            const double lo[3]={w.laag.x,w.laag.y,w.laag.z},hi[3]={w.hoog.x,w.hoog.y,w.hoog.z};
            double a[3],m[3];
            const double rand=.1*schaal+1;
            for (int q=0;q<3;++q) { a[q]=lo[q]-rand; m[q]=hi[q]-lo[q]+2*rand; }
            const double vlak=c[k]>0?h:-h;
            if (c[k]>0) { a[k]=vlak; m[k]=std::max(hi[k]-vlak,0.)+rand; }
            else { m[k]=std::max(vlak-lo[k],0.)+rand; a[k]=vlak-m[k]; }
            const Lichaam blok=Lichaam::blok({a[0],a[1],a[2]},{m[0],m[1],m[2]});
            return helften([&]{ return l.doorsnede(blok); },[&]{ return l.verschil(blok); });
        }
    }
    // De halve ruimte voor het vlak als blok: groot genoeg om het lichaam te bevatten.
    const double R=2*(schaal+std::abs(d.laag.x)+std::abs(d.hoog.x)+std::abs(d.laag.y)+std::abs(d.hoog.y)+
                      std::abs(d.hoog.z-h)+std::abs(d.laag.z-h));
    const double cx=(d.laag.x+d.hoog.x)/2,cy=(d.laag.y+d.hoog.y)/2;
    // Blok in de assen (ex, ey, n): de exacte kern draait z naar n, de algemene B-rep krijgt het zo.
    const P k=uitp(P{0,0,1},n);
    const double s=lengte(k);
    const P as=s<1e-15?P{1,0,0}:maal(k,1/s);
    const double graden=s<1e-15?(n.z>0?0.:180.):wkern::wis::atan2(s,n.z)*180/wkern::pi_d;
    // De halve ruimte als een grote cilinder met het grondvlak precies in het snijvlak: punt p en as n gaan zoals
    // gegeven de kern in, dus het vlak is exact dat van de vraag, als de richting precies op het raster van de kern
    // ligt (gehele of eindige decimale verhoudingen: (16, -12, 15)). Een gedraaid blok (hieronder) legt de hoek op
    // een raster van 1e-9 graad: het vlak kantelde tot 1e-11 rad, en de stukken waren tot 3e-13 van de inhoud te
    // groot of te klein, met een foutgrens van 1e-12 (stil fout). Een richting die zelf al afgerond is (een vlak na
    // een draaiing over 60 graden) is niet exact te geven; daar blijft het blok.
    if (op_raster) try {
        const double px=inp(p,ex)-cx,py=inp(p,ey)-cy;
        const Lichaam cil=Lichaam::cilinder(p,n0,R+wkern::wis::hypot(px,py),R);
        return helften([&]{ return l.doorsnede(cil); },[&]{ return l.verschil(cil); });
    } catch (const Fout&) {}
    Lichaam blok;
    if (!l.toestand()->ops.empty()) {
        // De beweging van het blok symbolisch, zodat de exacte kern het lichaam kan blijven volgen.
        try {
            const P q=plus(plus(maal(ex,cx),maal(ey,cy)),maal(n,h));
            const Lichaam b0=Lichaam::blok({-R,-R,0},{2*R,2*R,R}).gedraaid({0,0,0},as,graden);
            // Na het draaien liggen de assen van het blok niet per se langs ex, ey: het blok is groot genoeg.
            blok=b0.verschoven(q);
            return helften([&]{ return l.doorsnede(blok); },[&]{ return l.verschil(blok); });
        } catch (const Fout&) {}
    }
    // De algemene B-rep: een blok dat het lichaam met een tiende van zijn maat rondom omvat. Ze rekent haar grenzen
    // (marcheren, samenvallende punten) relatief tot de maat van beide lichamen samen; een blok veel groter dan het
    // lichaam (zoals R hierboven, met de absolute ligging erin) maakte ze twintig keer grover dan nodig.
    const double m=.1*schaal,bx=(d.hoog.x-d.laag.x)/2+m,by=(d.hoog.y-d.laag.y)/2+m,bz=d.hoog.z-h+m;
    const P o=plus(plus(maal(ex,cx-bx),maal(ey,cy-by)),maal(n,h));
    blok=vrij_lichaam(doos(o,ex,ey,n,2*bx,2*by,bz));
    return helften([&]{ return l.doorsnede(blok); },[&]{ return l.verschil(blok); });
}

std::vector<Lichaam> snijd_met_vlakken(const Lichaam& l,const Lichaam& v) {
    eis(!l.leeg() && !v.leeg(),"snijden met vlakken: leeg lichaam");
    eis(!is_open(l),"snijden met vlakken: het lichaam is zelf een open vlakkenlichaam");
    const auto& a=vorm(l,"snijden met vlakken");
    const auto& b=vorm(v,"snijden met vlakken");
    wkern::lappen::Opties o;
    o.delen=true;
    o.open_b=is_open(v);
    std::vector<Lichaam> uit;
    for (char soort:{'*','-'}) {
        auto g=vang("snijden met vlakken",[&]{ return wkern::lappen::booleaans(a,b,soort,o); });
        if (g.velden.empty()) continue;
        for (auto& d:vang("snijden met vlakken",[&]{ return splits(g); })) uit.push_back(vrij_lichaam(std::move(d)));
    }
    eis(!uit.empty(),"snijden met vlakken: niets over");
    return uit;
}

// ---------------------------------------------------------------- open vlakken
Lichaam vlakstuk(const Pad& rand,const std::vector<Pad>& gaten) {
    eis(gesloten(rand),"vlakstuk: rand niet gesloten");
    return vang("vlakstuk",[&]{
        auto lus=kern(rand);
        lus.back().p.back()=lus.front().p.front();
        // Normaal (Newell) en vlakheid over bemonsterde punten.
        std::vector<NP> q;
        for (auto& k:lus) for (int i=0;i<16;++i) q.push_back(k(i/16.));
        NP n{},c{};
        for (std::size_t i=0;i<q.size();++i) { n=n+wkern::vrij11::kruis(q[i],q[(i+1)%q.size()]); c=c+q[i]; }
        c=c/double(q.size());
        const double ln=wkern::vrij11::norm(n);
        eis(ln>0,"vlakstuk: rand zonder oppervlak");
        n=n/ln;
        double grootte=0;
        for (auto& x:q) grootte=std::max(grootte,wkern::vrij11::norm(x-c));
        auto vlak_toets=[&](const std::vector<nurbs::Kromme>& l) {
            for (auto& k:l) for (auto& x:k.p) eis(std::abs(wkern::vrij11::dot(x-c,n))<=1e-9*grootte,"vlakstuk: rand niet in één vlak");
        };
        vlak_toets(lus);
        std::vector<nurbs::Lus> gl;
        for (auto& gp:gaten) {
            eis(gesloten(gp),"vlakstuk: gat niet gesloten");
            auto l=kern(gp);
            l.back().p.back()=l.front().p.front();
            vlak_toets(l);
            NP m{};
            std::vector<NP> h;
            for (auto& k:l) for (int i=0;i<16;++i) h.push_back(k(i/16.));
            for (std::size_t i=0;i<h.size();++i) m=m+wkern::vrij11::kruis(h[i],h[(i+1)%h.size()]);
            if (wkern::vrij11::dot(m,n)>0) l=nurbs::keer(l);
            gl.push_back(l);
        }
        nurbs::Lichaam g;
        g.vlak(lus,gl);
        return vrij_lichaam(std::move(g),true);
    });
}

Lichaam regelvlak(const Pad& a,const Pad& b) {
    eis(a.size()==b.size() && !a.empty(),"regelvlak: twee paden met evenveel krommen");
    return vang("regelvlak",[&]{
        auto ka=kern(a),kb=kern(b);
        nurbs::Lichaam g;
        for (std::size_t i=0;i<ka.size();++i) {
            auto [x,y]=compatibel(ka[i],kb[i]);
            g.voeg(nurbs::regel(x,y));
        }
        return vrij_lichaam(std::move(g),true);
    });
}

namespace {
// Coons-lap uit vier randen (veeltermkrommen) rond de lap: onder (v = 0, u oplopend), rechts (u = 1),
// boven (v = 1, u aflopend), links (u = 0, v aflopend), zoals een gesloten pad tegen de klok in.
Lap coons(std::vector<nurbs::Kromme> r) {
    for (auto& k:r) for (double w:k.w) eis(w==1,"lap uit randen: rationale rand (boog) nog niet in een Coons-lap");
    const auto c0=r[0],d1=r[1],c1=nurbs::keer(r[2]),d0=nurbs::keer(r[3]);
    auto [a0,a1]=compatibel(c0,c1);
    auto [b0,b1]=compatibel(d0,d1);
    // Grevillepunten: lineaire functies in een B-splinebasis.
    auto greville=[](const nurbs::Kromme& k) {
        Rij x;
        for (std::size_t i=0;i<k.p.size();++i) {
            double s=0;
            for (int j=1;j<=k.g;++j) s+=k.k[i+std::size_t(j)];
            x.push_back(s/k.g);
        }
        return x;
    };
    const Rij xu=greville(a0),xv=greville(b0);
    const NP P00=a0.p.front(),P10=a0.p.back(),P01=a1.p.front(),P11=a1.p.back();
    Lap l;
    l.gu=a0.g; l.gv=b0.g; l.ku=a0.k; l.kv=b0.k;
    for (std::size_t i=0;i<a0.p.size();++i) {
        std::vector<NP> rij;
        for (std::size_t j=0;j<b0.p.size();++j) {
            const double u=xu[i],v=xv[j];
            const NP rc=a0.p[i]*(1-v)+a1.p[i]*v;
            const NP rd=b0.p[j]*(1-u)+b1.p[j]*u;
            const NP bl=(P00*(1-u)+P10*u)*(1-v)+(P01*(1-u)+P11*u)*v;
            rij.push_back(rc+rd-bl);
        }
        l.p.push_back(rij);
        l.w.push_back(Rij(rij.size(),1.));
    }
    // De randen exact zoals gegeven (de som reproduceert ze op afronding na).
    for (std::size_t i=0;i<a0.p.size();++i) { l.p[i].front()=a0.p[i]; l.p[i].back()=a1.p[i]; }
    for (std::size_t j=0;j<b0.p.size();++j) { l.p.front()[j]=b0.p[j]; l.p.back()[j]=b1.p[j]; }
    return l;
}
}

std::vector<Lichaam> lappen_uit_randen(const std::vector<Pad>& randen) {
    eis(!randen.empty(),"lap uit randen: geen randen");
    std::vector<Lichaam> uit;
    for (auto& pad:randen) {
        eis(gesloten(pad),"lap uit randen: pad niet gesloten");
        // Vlak pad: een vlak vlak.
        try { uit.push_back(vlakstuk(pad)); continue; }
        catch (const Fout& f) { if (std::string(f.what()).find("niet in één vlak")==std::string::npos) throw; }
        uit.push_back(vang("lap uit randen",[&]{
            auto k=kern(pad);
            eis(k.size()==4 || k.size()==3,"lap uit randen: een niet vlak pad met vier (of drie) krommen");
            if (k.size()==3) {
                // Driezijdig: de vierde zijde samengevallen in het beginpunt.
                const NP q=k.front().p.front();
                k.push_back(nurbs::lijn(q,q*1.));
                k.back().p.back()=q;
            }
            nurbs::Lichaam g;
            g.voeg(coons(k));
            return vrij_lichaam(std::move(g),true);
        }));
    }
    return uit;
}

// ---------------------------------------------------------------- bouwen
Lichaam piramidestomp(P o,P u,P v,double L,double B,double H,double s) {
    eis(L>0 && B>0 && H>0,"piramidestomp: maten moeten positief zijn");
    eis(L-2*s>0 && B-2*s>0,"piramidestomp: bovenvlak verdwijnt (inspringing te groot)");
    const P eu=eenheid(u,"piramidestomp"),ev=eenheid(v,"piramidestomp");
    eis(std::abs(inp(eu,ev))<1e-12,"piramidestomp: u en v niet loodrecht");
    const P w=uitp(eu,ev);
    const Schets onder=Schets::rechthoek(o,eu,ev,L,B);
    const Schets boven=Schets::rechthoek(plus(o,plus(maal(w,H),plus(maal(eu,s),maal(ev,s)))),eu,ev,L-2*s,B-2*s);
    return Lichaam::loft({onder,boven});
}

Lichaam omwenteling(const Schets& s,P o,P as,double graden) {
    eis(graden>0 && graden<=360,"omwenteling: hoek tussen 0 en 360 graden");
    const P z=eenheid(as,"omwenteling");
    std::vector<std::optional<NP>> middelpunten;
    const auto k=vang("omwenteling",[&]{ return schets_krommen(s,middelpunten); });
    // De schets ligt in een halfvlak door de as: x wijst van de as naar de schets, y = z x x.
    P x{};
    double grootte=0;
    for (auto& c:k) for (int i=0;i<8;++i) {
        const P r=min(cp(c(i/8.)),o);
        const P d=min(r,maal(z,inp(r,z)));
        if (lengte(d)>lengte(x)) x=d;
        grootte=std::max(grootte,lengte(r));
    }
    x=eenheid(x,"omwenteling (schets op de as)");
    const P y=uitp(z,x);
    const double tol=1e-9*std::max(1.,grootte);
    // Op de as: alleen tot op de afronding van het inproduct zelf (1e-14 van de maat), niet 1e-9: een profielpunt op
    // 6e-9 mm van de as is geen punt op de as (het smalle stuk viel vroeger stil weg). Verder dan de afronding aan de
    // andere kant van de as: weigeren.
    const double op_de_as=1e-14*std::max(1.,grootte);
    // Elk stuk van de schets om de as (nurbs::draai in de assen x, y, z). De schets loopt tegen de klok in
    // in (rho, a): dan wijst de normaal van elke lap naar buiten. Bij een deel van een omwenteling sluiten
    // twee vlakke kappen (de schets in het begin- en eindhalfvlak, met de stukken op de as).
    return vang("omwenteling",[&]{
        // Per stuk: de kromme in (rho, 0, z) en het middelpunt van een boog in dezelfde coördinaten.
        struct Stuk { nurbs::Kromme c; std::optional<NP> m; double r=0; };
        std::vector<Stuk> lok;
        double opp=0;
        for (std::size_t i=0;i<k.size();++i) {
            auto c=k[i];
            for (auto& q:c.p) {
                const P r=min(cp(q),o);
                eis(std::abs(inp(r,y))<=tol,"omwenteling: de schets ligt niet in een vlak door de as");
                eis(inp(r,x)>=-op_de_as,"omwenteling: schets aan beide kanten van de as");
                q={inp(r,x)<=op_de_as?0.:inp(r,x),0.,inp(r,z)};
            }
            for (int j=0;j<16;++j) { const NP a=c(j/16.),b=c((j+1)/16.); opp+=a.x*b.z-b.x*a.z; }
            Stuk st{std::move(c),{},0};
            if (i<middelpunten.size() && middelpunten[i] && i<s.knopen.size()) {
                const P r=min(cp(*middelpunten[i]),o);
                if (inp(r,y)==0) { st.m=NP{inp(r,x),0.,inp(r,z)}; st.r=std::abs(s.knopen[i].r); }
            }
            lok.push_back(std::move(st));
        }
        eis(std::abs(opp)>1e-12*grootte*grootte,"omwenteling: schets zonder oppervlakte");
        if (opp<0) { std::reverse(lok.begin(),lok.end()); for (auto& st:lok) st.c=nurbs::keer(st.c); }
        auto terug=[&](NP q){ return np(plus(o,plus(maal(x,q.x),plus(maal(y,q.y),maal(z,q.z))))); };
        const double hoek=graden*wkern::pi_d/180;
        // Een veelvoud van 90 graden exact (nurbs::draai_kwarten): de naad na een volle omwenteling en de kappen na
        // een halve liggen dan precies waar de invoer ze bedoelt (cos 180° = -1, niet -0,99999999999999982).
        const int kwarten=std::fmod(graden,90.)==0?int(graden/90):0;
        nurbs::Lichaam g;
        nurbs::Lus begin,eind;
        // De exacte drager van een stuk (als etiket, zoals de extrusie): een lijnstuk evenwijdig aan de as geeft een
        // cilinder, een schuin lijnstuk een kegel, een boog met het middelpunt op de as een bol, anders een torus. De
        // maten komen exact uit de invoer (middelpunt: schetsboog.h); zijn ze niet exact, dan blijft de lap zonder.
        auto etiket=[&](const Stuk& st,const nurbs::Lap& l)->std::shared_ptr<nurbs::Analytisch> {
            const auto& c=st.c;
            auto a=std::make_shared<nurbs::Analytisch>();
            const NP p0=c.p.front(),p1=c.p.back();
            if (c.g==1 && c.p.size()==2) {
                if (p0.x==p1.x) { a->soort=1; a->o=terug({0,0,p0.z}); a->z=np(z); a->r=p0.x; }
                else {
                    const double t=(p1.x-p0.x)/(p1.z-p0.z);
                    a->soort=2; a->o=terug({0,0,p0.z}); a->z=np(t>0?z:maal(z,-1)); a->r=p0.x; a->k=std::abs(t);
                    if (!(a->k>0) || !std::isfinite(a->k)) return nullptr;
                }
            } else if (st.m) {
                const NP m=*st.m;
                if (!(st.r>0)) return nullptr;
                if (m.x==0) { a->soort=3; a->o=terug({0,0,m.z}); a->z=np(z); a->r=st.r; }
                else if (m.x>st.r) { a->soort=4; a->o=terug({0,0,m.z}); a->z=np(z); a->k=m.x; a->r=st.r; }
                else return nullptr; // spiltorus: geen drager in STEP
            } else return nullptr;
            // Richting x naar het punt van de lap in het midden, zin: de normaal van de lap tegenover de uitwendige
            // normaal van de drager (weg van de as, het middelpunt of de middencirkel).
            const auto J=l(.5,.5);
            const NP n=wkern::vrij11::kruis(J.du,J.dv);
            const NP az=a->z/wkern::vrij11::norm(a->z);
            NP w=J.p-a->o;
            w=w-az*wkern::vrij11::dot(w,az);
            if (!(wkern::vrij11::norm(w)>0) || !(wkern::vrij11::norm(n)>0)) return nullptr;
            a->x=np(x);
            NP buiten=w;
            if (a->soort==3) buiten=J.p-a->o;
            else if (a->soort==4) buiten=J.p-(a->o+w*(a->k/wkern::vrij11::norm(w)));
            else if (a->soort==2) buiten=w-az*(wkern::vrij11::norm(w)*a->k);
            a->zin=wkern::vrij11::dot(n,buiten)>0;
            return a;
        };
        for (auto& st:lok) {
            const auto& c=st.c;
            bool op_as=true;
            for (auto& q:c.p) op_as=op_as && q.x==0;
            auto b0=c;
            for (auto& q:b0.p) q=terug(q);
            if (op_as) { begin.push_back(b0); eind.push_back(b0); continue; } // een stuk op de as veegt niets
            // Een volle omwenteling in twee halve lappen (0 - 180 en 180 - 360 graden): geen lap loopt rond zijn as, zodat
            // geen naad twee keer in één lus staat (de rand van een vlak blijft een veelhoek in zijn kaart).
            std::vector<nurbs::Lap> laps;
            if (kwarten==4) { laps.push_back(nurbs::draai_kwarten(c,0,2)); laps.push_back(nurbs::draai_kwarten(c,2,2)); }
            else laps.push_back(kwarten?nurbs::draai_kwarten(c,0,kwarten):nurbs::draai(c,0,hoek));
            for (auto& l:laps) for (auto& rij:l.p) for (auto& q:rij) q=terug(q);
            const auto& l=laps.front();
            auto b1=c;
            b1.p=laps.back().p.back();
            b1.w.clear();
            for (std::size_t j2=0;j2<c.p.size();++j2) b1.w.push_back(laps.back().w.back()[j2]);
            b0.p=l.p.front();
            begin.push_back(b0); eind.push_back(b1);
            // Een lijnstuk loodrecht op de as veegt een vlak vlak (schijf, ring of sector): een vlak met zijn randen,
            // geen lap. Zo herkent een booleaanse bewerking het samenvallen met een vlak van een ander lichaam exact.
            if (c.g==1 && c.p.size()==2 && c.p.front().z==c.p.back().z) {
                const NP r0=c.p.front(),r1=c.p.back();
                if (kwarten==4) {
                    // Volle omwenteling: de buitenste cirkel (twee halve) als buitenlus, de binnenste als gat.
                    const nurbs::Lus k0{nurbs::rand(laps[0],0),nurbs::rand(laps[1],0)};
                    const nurbs::Lus k2{nurbs::rand(laps[1],2),nurbs::rand(laps[0],2)};
                    const bool nul0=r0.x==0,nul1=r1.x==0;
                    std::vector<nurbs::Lus> gaten;
                    if (!(r0.x>r1.x?nul1:nul0)) gaten.push_back(r0.x>r1.x?k2:k0);
                    g.vlak(r0.x>r1.x?k0:k2,gaten);
                } else g.vlak({nurbs::rand(l,0),nurbs::rand(l,1),nurbs::rand(l,2),nurbs::rand(l,3)});
                auto a=std::make_shared<nurbs::Analytisch>();
                // De normaal is de as (exact uit de invoer), met de zin van de lus.
                a->soort=0; a->o=terug({0,0,r0.z}); a->x=np(x); a->zin=true;
                a->z=np(wkern::vrij11::dot(g.velden.back().n,np(z))>0?z:maal(z,-1));
                g.velden.back().analytisch=a;
                continue;
            }
            for (auto& lap:laps) {
                g.voeg(lap);
                if (auto a=etiket(st,lap)) g.velden.back().analytisch=a;
            }
        }
        eis(!g.velden.empty(),"omwenteling: de schets ligt op de as");
        if (graden<360) {
            g.vlak(begin);
            g.vlak(nurbs::keer(eind));
            // Bij een veelvoud van 90 graden liggen de kappen exact in de halfvlakken op 0 en op de hoek: hun drager
            // (normaal -y in het begin, (-sin, cos) maal -1 aan het eind) is exact.
            if (kwarten) {
                static const int cs[4][2]={{1,0},{0,1},{-1,0},{0,-1}};
                const P nb=maal(y,-1),ne=plus(maal(x,-cs[kwarten%4][1]),maal(y,cs[kwarten%4][0]));
                for (int z2=0;z2<2;++z2) {
                    auto& v=g.velden[g.velden.size()-2+std::size_t(z2)];
                    auto a=std::make_shared<nurbs::Analytisch>();
                    const P n=z2?ne:nb;
                    a->soort=0; a->o=np(o); a->x=np(z); a->zin=true;
                    a->z=np(wkern::vrij11::dot(v.n,np(n))>0?n:maal(n,-1));
                    v.analytisch=a;
                }
            }
        }
        eis(gerichte_inhoud(g)>0,"omwenteling: lichaam naar binnen gericht");
        return vrij_lichaam(std::move(g));
    });
}

Lichaam loft(const std::vector<Schets>& buiten,const std::vector<Schets>& binnen) {
    Lichaam a=Lichaam::loft(buiten);
    if (binnen.empty()) return a;
    return a.verschil(Lichaam::loft(binnen));
}
namespace {
// Regelvlakken tussen opeenvolgende gesloten paden met evenveel stukken (zoals Lichaam::loft).
Lichaam loft_paden(const std::vector<Pad>& doorsneden) {
    eis(doorsneden.size()>=2,"loft: minstens twee doorsneden");
    return vang("loft",[&]{
        std::vector<std::vector<nurbs::Kromme>> k;
        for (auto& d:doorsneden) {
            eis(gesloten(d),"loft: doorsnede niet gesloten");
            k.push_back(kern(d));
            eis(k.back().size()==k.front().size(),"loft: doorsneden met een verschillend aantal stukken");
        }
        std::vector<wkern::vrij11::Lap> laps;
        for (std::size_t i=0;i+1<k.size();++i)
            for (std::size_t j=0;j<k[i].size();++j) {
                const auto &a=k[i][j],&b=k[i+1][j];
                eis(a.g==b.g && a.k==b.k,"loft: verschillende krommen op dezelfde plaats in twee doorsneden");
                laps.push_back(nurbs::regel(a,b));
            }
        return vrij_lichaam(wkern::lappen::naai_lappen(laps));
    });
}
}
Lichaam loft(const std::vector<Pad>& buiten,const std::vector<Pad>& binnen) {
    Lichaam a=loft_paden(buiten);
    if (binnen.empty()) return a;
    return a.verschil(loft_paden(binnen));
}

Lichaam schil(const Lichaam& l,const std::vector<int>& open,double dikte) {
    eis(!l.leeg(),"schil: leeg lichaam");
    eis(dikte>0,"schil: dikte moet positief zijn");
    std::string reden;
    if (!l.toestand()->ops.empty()) {
        try { return l.schil(open,dikte); }
        catch (const Fout& f) { reden=f.what(); }
    }
    // De algemene B-rep: een 2,5D-lichaam (noffset), open vlakken aangewezen met een punt erin.
    std::vector<NP> punten;
    for (int f:open) punten.push_back(np(l.punt_in_vlak(f)));
    try {
        const auto r=romp(vorm(l,"schil"));
        return vrij_lichaam(wkern::rolbal::lichaam(wkern::noffset::schil(r,punten,dikte)));
    } catch (const std::exception& e) {
        throw Fout(std::string("schil: ")+e.what()+(reden.empty()?"":" (exacte kern: "+reden+")"));
    }
}

// ---------------------------------------------------------------- vlakbewerkingen
Inprent inprenten(const Lichaam& l,const std::vector<int>& vlakken,const Pad& profiel,P richting) {
    eis(!l.leeg(),"inprenten: leeg lichaam");
    eis(!is_open(l),"inprenten: open vlakkenlichaam");
    eis(!vlakken.empty(),"inprenten: geen vlakken gekozen");
    const auto& g=vorm(l,"inprenten");
    for (int f:vlakken) eis(f>=0 && std::size_t(f)<g.velden.size(),"inprenten: onbekend vlak "+std::to_string(f));
    auto k=vang("inprenten",[&]{ return kern(profiel); });
    // Richting: gegeven, anders loodrecht op het vlak van het profiel, anders de normaal van het eerste vlak.
    P d=richting;
    if (lengte(d)==0) {
        std::vector<P> q;
        for (auto& c:k) for (int i=0;i<16;++i) q.push_back(cp(c(i/16.)));
        q.push_back(cp(k.back().p.back()));
        P n{};
        for (std::size_t i=0;i<q.size();++i) n=plus(n,uitp(q[i],q[(i+1)%q.size()]));
        double grootte=0;
        for (auto& x:q) grootte=std::max(grootte,lengte(min(x,q.front())));
        bool vlak=lengte(n)>1e-9*grootte*grootte;
        if (vlak) {
            n=maal(n,1/lengte(n));
            for (auto& x:q) vlak=vlak && std::abs(inp(min(x,q.front()),n))<=1e-9*grootte;
        }
        d=vlak?n:normaal(l,cp(k.front()(0.5)));
    }
    d=eenheid(d,"inprenten");
    const Doos b=grenzen(l);
    double R=lengte(min(b.hoog,b.laag));
    for (auto& c:k) for (auto& x:c.p) R=std::max(R,lengte(min(cp(x),b.laag)));
    R*=2;
    return vang("inprenten",[&]{
        // Het gereedschap: het profiel over [-R, R] langs de richting geveegd (regelvlakken, open).
        nurbs::Lichaam s;
        for (auto& c:k) {
            auto a=c,e=c;
            for (auto& x:a.p) x=x-np(d)*R;
            for (auto& x:e.p) x=x+np(d)*R;
            s.voeg(nurbs::regel(a,e));
        }
        toets_open(s);
        wkern::lappen::Opties o;
        o.open_b=true; o.inprent=true; o.vlakken_a=vlakken;
        Inprent uit;
        uit.lichaam=vrij_lichaam(wkern::lappen::booleaans(g,s,'+',o));
        // De nieuwe vlakken: hun binnenpunt ligt op een gekozen vlak van het lichaam.
        const double tol=1e-7*std::max(1.,lengte(min(b.hoog,b.laag)));
        for (int f=0;f<uit.lichaam.aantal_vlakken();++f) {
            const auto v=dichtste_punt(l,uit.lichaam.punt_in_vlak(f));
            if (v.afstand<=tol && std::find(vlakken.begin(),vlakken.end(),v.vlak)!=vlakken.end()) uit.nieuwe_vlakken.push_back(f);
        }
        return uit;
    });
}

Lichaam vlakken_verschoven(const Lichaam& l,const std::vector<int>& vlakken,double afstand) {
    eis(!l.leeg(),"vlakken verschuiven: leeg lichaam");
    eis(!vlakken.empty(),"vlakken verschuiven: geen vlakken gekozen");
    eis(afstand!=0 && std::isfinite(afstand),"vlakken verschuiven: afstand nul");
    std::string reden;
    std::vector<P> punten;
    for (int f:vlakken) punten.push_back(l.punt_in_vlak(f));
    if (!l.toestand()->ops.empty()) {
        auto ops=l.toestand()->ops;
        ExactOp o;
        o.soort="verschuif";
        o.vlakpunten=punten;
        o.maat=afstand;
        ops.push_back(o);
        try { return Lichaam(vang("vlakken verschuiven",[&]{ return exact_recept(std::move(ops)); })); }
        catch (const Fout& f) { reden=f.what(); }
    }
    try {
        std::vector<NP> q;
        for (auto& p:punten) q.push_back(np(p));
        const auto r=romp(vorm(l,"vlakken verschuiven"));
        return vrij_lichaam(wkern::rolbal::lichaam(wkern::noffset::verschuif_vlakken(r,q,afstand)));
    } catch (const std::exception& e) {
        throw Fout(std::string("vlakken verschuiven: ")+e.what()+(reden.empty()?"":" (exacte kern: "+reden+")"));
    }
}

Lichaam vlakken_weg(const Lichaam& l,const std::vector<int>& vlakken) {
    eis(!l.leeg(),"vlakken verwijderen: leeg lichaam");
    eis(!vlakken.empty(),"vlakken verwijderen: geen vlakken gekozen");
    std::string reden;
    std::vector<P> punten;
    for (int f:vlakken) punten.push_back(l.punt_in_vlak(f));
    if (!l.toestand()->ops.empty()) {
        auto ops=l.toestand()->ops;
        ExactOp o;
        o.soort="verwijder";
        o.vlakpunten=punten;
        ops.push_back(o);
        try { return Lichaam(vang("vlakken verwijderen",[&]{ return exact_recept(std::move(ops)); })); }
        catch (const Fout& f) { reden=f.what(); }
    }
    try {
        std::vector<NP> q;
        for (auto& p:punten) q.push_back(np(p));
        const auto r=romp(vorm(l,"vlakken verwijderen"));
        return vrij_lichaam(wkern::rolbal::lichaam(wkern::noffset::verwijder_vlakken(r,q)));
    } catch (const std::exception& e) {
        throw Fout(std::string("vlakken verwijderen: ")+e.what()+(reden.empty()?"":" (exacte kern: "+reden+")"));
    }
}

// ---------------------------------------------------------------- vegen langs rails en krommen
namespace {
// Een pad als één beweging over t in [0, 1]: stuk k op [k/n, (k+1)/n].
struct Baan {
    std::vector<nurbs::Kromme> k;
    std::pair<NP,NP> op(double t) const { // punt en afgeleide naar t
        const double n=double(k.size());
        std::size_t i=std::min(k.size()-1,std::size_t(std::max(0.,t*n)));
        const double s=std::clamp(t*n-double(i),0.,1.);
        auto [p,d]=k[i].raak(s);
        return {p,d*n};
    }
    Rij breuken() const { Rij b; for (std::size_t i=0;i<=k.size();++i) b.push_back(double(i)/double(k.size())); return b; }
};
// Een vlak profiel en een gelijkvormige beweging T(t) (affien): elke pool volgt T(t)(P), gepast als
// kubische B-spline in t tot 1e-10 van de maat; de rationale vorm van het profiel blijft (zelfde gewichten).
// Gesloten profiel: kappen in het begin- en eindvlak (een lichaam); open profiel: een vlakkenlichaam.
Lichaam veeg_affien(const std::vector<nurbs::Kromme>& prof,const std::function<void(double,double[3][3],NP&)>& T,
                    const Rij& breuken,bool dicht,double maat,const char* wat) {
    // Alle polen van alle stukken achter elkaar: één pasvorm, dus dezelfde knopen in t voor elke lap.
    std::vector<NP> polen;
    for (auto& c:prof) for (auto& q:c.p) polen.push_back(q);
    auto f=[&](double t) {
        double A[3][3];
        NP b;
        T(t,A,b);
        std::vector<double> v;
        for (auto& q:polen) {
            v.push_back(A[0][0]*q.x+A[0][1]*q.y+A[0][2]*q.z+b.x);
            v.push_back(A[1][0]*q.x+A[1][1]*q.y+A[1][2]*q.z+b.y);
            v.push_back(A[2][0]*q.x+A[2][1]*q.y+A[2][2]*q.z+b.z);
        }
        return v;
    };
    auto afstand=[](const std::vector<double>& a,const std::vector<double>& b) {
        double d=0;
        for (std::size_t i=0;i+2<a.size();i+=3) d=std::max(d,std::sqrt((a[i]-b[i])*(a[i]-b[i])+(a[i+1]-b[i+1])*(a[i+1]-b[i+1])+(a[i+2]-b[i+2])*(a[i+2]-b[i+2])));
        return d;
    };
    const double tol=1e-10*maat;
    const auto pv=wkern::rolbal::pas_stukken(f,afstand,tol,3,breuken);
    eis(pv.fout<=1e-7*maat,std::string(wat)+": de beweging laat zich niet passen (fout "+std::to_string(pv.fout)+" mm)");
    std::vector<wkern::vrij11::Lap> laps;
    std::size_t o=0;
    for (auto& c:prof) {
        wkern::vrij11::Lap l;
        l.gu=c.g; l.ku=c.k; l.gv=pv.g; l.kv=pv.knopen;
        for (std::size_t i=0;i<c.p.size();++i) {
            auto& rij=l.p.emplace_back();
            for (auto& q:pv.polen) rij.push_back({q[3*(o+i)],q[3*(o+i)+1],q[3*(o+i)+2]});
            l.w.push_back(Rij(pv.polen.size(),c.w[i]));
        }
        o+=c.p.size();
        laps.push_back(std::move(l));
    }
    // Kappen: het profiel in het begin en het einde, uit de randen van de lappen (zelfde ribben).
    auto rand=[&](bool eind) {
        nurbs::Lus lus;
        for (std::size_t i=0;i<prof.size();++i) {
            auto c=prof[i];
            for (std::size_t j=0;j<c.p.size();++j) c.p[j]=eind?laps[i].p[j].back():laps[i].p[j].front();
            lus.push_back(c);
        }
        return lus;
    };
    auto normaal=[](const nurbs::Lus& l) {
        NP n{};
        std::vector<NP> q;
        for (auto& c:l) for (int i=0;i<16;++i) q.push_back(c(i/16.));
        for (std::size_t i=0;i<q.size();++i) n=n+wkern::vrij11::kruis(q[i],q[(i+1)%q.size()]);
        return n;
    };
    for (bool om:{false,true}) {
        try {
            nurbs::Lichaam g;
            for (auto& l:laps) g.voeg(l,om);
            if (!dicht) { toets_open(g); return vrij_lichaam(std::move(g),true); }
            auto l0=rand(false),l1=rand(true);
            // Begin: de normaal tegen de beweging in; einde: met de beweging mee.
            const auto v0=f(0.),v1=f(1e-3);
            const NP r0{v1[0]-v0[0],v1[1]-v0[1],v1[2]-v0[2]};
            const auto w0=f(1-1e-3),w1=f(1.);
            const NP r1{w1[0]-w0[0],w1[1]-w0[1],w1[2]-w0[2]};
            if (wkern::vrij11::dot(normaal(l0),r0)>0) l0=nurbs::keer(l0);
            if (wkern::vrij11::dot(normaal(l1),r1)<0) l1=nurbs::keer(l1);
            g.vlak(l0);
            g.vlak(l1);
            g.toets();
            if (gerichte_inhoud(g)>0) return vrij_lichaam(std::move(g));
        } catch (const std::exception&) { if (om) throw; }
    }
    throw Fout(std::string(wat)+": lichaam niet te richten");
}
// Rotatie die eenheid a naar eenheid b draait (de kleinste), als matrix.
void kleinste_draai(NP a,NP b,double R[3][3]) {
    const NP v=wkern::vrij11::kruis(a,b);
    const double c=wkern::vrij11::dot(a,b);
    eis(c>-1+1e-12,"veeg: de koorde keert om");
    const double k=1/(1+c);
    const double V[3][3]={{0,-v.z,v.y},{v.z,0,-v.x},{-v.y,v.x,0}};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double vv=0;
        for (int m=0;m<3;++m) vv+=V[i][m]*V[m][j];
        R[i][j]=(i==j?1.:0.)+V[i][j]+vv*k;
    }
}
double grootte(const std::vector<nurbs::Kromme>& a,const std::vector<nurbs::Kromme>& b) {
    NP lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto* r:{&a,&b}) for (auto& c:*r) for (auto& q:c.p) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return std::max(1e-9,wkern::vrij11::norm(hi-lo));
}
}

Lichaam railveeg(const Pad& profiel,const Pad& rail1,const Pad& rail2,bool schalen) {
    const auto prof=vang("railveeg",[&]{ return kern(profiel); });
    const Baan r1{vang("railveeg",[&]{ return kern(rail1); })};
    const bool dicht=gesloten(profiel);
    const double maat=grootte(prof,r1.k);
    const double tol=1e-9*maat;
    if (rail2.empty()) {
        // Eén rail: het profiel evenwijdig verschoven. Exact: per stuk van profiel en rail een
        // translatievlak met polen P_i + R_j - R_0 en gewichten w_i v_j.
        const NP A=r1.k.front().p.front();
        double best=1e300;
        for (auto& c:prof) best=std::min(best,wkern::vrij11::norm(c(wkern::rolbal::dichtst(c,A))-A));
        eis(best<=tol,"railveeg: de rail begint niet op het profiel");
        Rij br;
        return vang("railveeg",[&]{
            std::vector<wkern::vrij11::Lap> laps;
            for (auto& rk:r1.k) for (auto& c:prof) {
                wkern::vrij11::Lap l;
                l.gu=c.g; l.ku=c.k; l.gv=rk.g; l.kv=rk.k;
                for (std::size_t i=0;i<c.p.size();++i) {
                    auto& rij=l.p.emplace_back();
                    auto& w=l.w.emplace_back();
                    for (std::size_t j=0;j<rk.p.size();++j) { rij.push_back(c.p[i]+rk.p[j]-A); w.push_back(c.w[i]*rk.w[j]); }
                }
                laps.push_back(std::move(l));
            }
            if (!dicht) {
                nurbs::Lichaam g;
                for (auto& l:laps) g.voeg(l);
                toets_open(g);
                return vrij_lichaam(std::move(g),true);
            }
            // Gesloten: naai_lappen sluit de twee vlakke randlussen (begin- en eindprofiel) met vlakken.
            return vrij_lichaam(wkern::lappen::naai_lappen(laps));
        });
    }
    const Baan r2{vang("railveeg",[&]{ return kern(rail2); })};
    const NP A0=r1.k.front().p.front(),B0=r2.k.front().p.front();
    for (NP x:{A0,B0}) {
        double best=1e300;
        for (auto& c:prof) best=std::min(best,wkern::vrij11::norm(c(wkern::rolbal::dichtst(c,x))-x));
        eis(best<=tol,"railveeg: een rail begint niet op het profiel");
    }
    const NP c0=B0-A0;
    const double l0=wkern::vrij11::norm(c0);
    eis(l0>tol,"railveeg: beide rails beginnen in hetzelfde punt");
    const NP e0=c0/l0;
    Rij br=r1.breuken();
    for (double t:r2.breuken()) br.push_back(t);
    std::stable_sort(br.begin(),br.end());
    Rij b;
    for (double t:br) if (b.empty() || t>b.back()+1e-15) b.push_back(t);
    // T(t): A0 naar r1(t), de koorde B0 - A0 naar r2(t) - r1(t) (kleinste draaiing), gelijkmatig geschaald
    // of alleen langs de koorde gerekt.
    auto T=[&](double t,double M[3][3],NP& v) {
        const NP a=r1.op(t).first,c=r2.op(t).first-a;
        const double l=wkern::vrij11::norm(c);
        eis(l>tol,"railveeg: de rails raken elkaar");
        double R[3][3];
        kleinste_draai(e0,c/l,R);
        const double s=l/l0;
        double S[3][3];
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            const double ei[3]={e0.x,e0.y,e0.z};
            S[i][j]=schalen?(i==j?s:0.):(i==j?1.:0.)+(s-1)*ei[i]*ei[j];
        }
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) { M[i][j]=0; for (int m=0;m<3;++m) M[i][j]+=R[i][m]*S[m][j]; }
        v={a.x-(M[0][0]*A0.x+M[0][1]*A0.y+M[0][2]*A0.z),a.y-(M[1][0]*A0.x+M[1][1]*A0.y+M[1][2]*A0.z),
           a.z-(M[2][0]*A0.x+M[2][1]*A0.y+M[2][2]*A0.z)};
    };
    return vang("railveeg",[&]{ return veeg_affien(prof,T,b,dicht,maat,"railveeg"); });
}

Lichaam veeg_langs(const Pad& profiel,const Pad& pad,bool meedraaien) {
    if (!meedraaien) {
        // Zonder draaien: evenwijdig verschoven, het pad als rail vanaf het beginpunt van het profiel.
        const auto prof=vang("veeg langs een pad",[&]{ return kern(profiel); });
        const auto k=vang("veeg langs een pad",[&]{ return kern(pad); });
        Pad rail;
        const NP d=prof.front().p.front()-k.front().p.front();
        for (auto c:k) { for (auto& q:c.p) q=q+d; rail.push_back(api(c)); }
        return railveeg(profiel,rail);
    }
    const auto prof=vang("veeg langs een pad",[&]{ return kern(profiel); });
    const Baan b{vang("veeg langs een pad",[&]{ return kern(pad); })};
    const double maat=grootte(prof,b.k);
    // Het pad begint bij het profiel (de afspraak hierboven): zijn beginpunt ligt op een open profiel, of in het
    // vlak van een gesloten profiel en daarbinnen of op de rand. Anders weigeren met de afstand (de raam zou het
    // profiel om een punt ernaast meedraaien). Grens 1e-9 van de maat, zoals de andere controles van de invoer.
    {
        const NP X=b.k.front().p.front();
        double rand=1e300;
        for (auto& k:prof) rand=std::min(rand,wkern::vrij11::norm(k(wkern::rolbal::dichtst(k,X))-X));
        const double grens=1e-9*maat;
        char reden[200];
        if (!gesloten(profiel)) {
            std::snprintf(reden,sizeof reden,"veeg langs een pad: het pad begint niet op het profiel (%.3g mm ernaast)",rand);
            eis(rand<=grens,reden);
        } else if (rand>grens) {
            std::vector<NP> q;
            for (auto& k:prof) for (int i=0;i<256;++i) q.push_back(k(i/256.));
            NP n{},c{};
            for (std::size_t i=0;i<q.size();++i) { n=n+wkern::vrij11::kruis(q[i],q[(i+1)%q.size()]); c=c+q[i]; }
            c=c/double(q.size());
            n=n/wkern::vrij11::norm(n);
            const double h=wkern::vrij11::dot(X-c,n);
            std::snprintf(reden,sizeof reden,"veeg langs een pad: het pad begint niet in het vlak van het profiel (%.3g mm ernaast)",std::abs(h));
            eis(std::abs(h)<=grens,reden);
            // Windingsgetal van het profiel om X in zijn vlak, over 256 monsters per kromme: een beginpunt binnen de
            // pijl van die monsters bij een gebogen rand kan aan de verkeerde kant vallen; dan weigert de kern, met de
            // afstand tot de rand in de reden.
            double w=0;
            for (std::size_t i=0;i<q.size();++i) {
                const NP a=q[i]-X,e=q[(i+1)%q.size()]-X;
                w+=wkern::wis::atan2(wkern::vrij11::dot(wkern::vrij11::kruis(a,e),n),wkern::vrij11::dot(a,e));
            }
            std::snprintf(reden,sizeof reden,"veeg langs een pad: het pad begint buiten het profiel (%.3g mm van de rand)",rand);
            eis(std::abs(w)>wkern::pi_d,reden);
        }
    }
    // Draaiingsminimaliserend raam langs het pad (dubbele spiegeling, Wang e.a. 2008) op een fijne tabel;
    // tussen twee tabelpunten één stap vanaf het vorige.
    const int N=2048*int(b.k.size());
    std::vector<NP> x(std::size_t(N+1)),tt(std::size_t(N+1)),r(std::size_t(N+1));
    auto een=[](NP v){ return v/wkern::vrij11::norm(v); };
    for (int i=0;i<=N;++i) { auto [p,d]=b.op(double(i)/N); x[std::size_t(i)]=p; tt[std::size_t(i)]=een(d); }
    {
        const NP t0=tt[0];
        NP h=std::abs(t0.x)<.9?NP{1,0,0}:NP{0,1,0};
        r[0]=een(h-t0*wkern::vrij11::dot(h,t0));
    }
    auto stap=[&](NP xa,NP ta,NP ra,NP xb,NP tb) {
        const NP v1=xb-xa;
        const double c1=wkern::vrij11::dot(v1,v1);
        if (!(c1>0)) return ra;
        const NP rl=ra-v1*(2/c1*wkern::vrij11::dot(v1,ra)),tl=ta-v1*(2/c1*wkern::vrij11::dot(v1,ta));
        const NP v2=tb-tl;
        const double c2=wkern::vrij11::dot(v2,v2);
        return c2>0?rl-v2*(2/c2*wkern::vrij11::dot(v2,rl)):rl;
    };
    for (int i=0;i<N;++i) r[std::size_t(i+1)]=een(stap(x[std::size_t(i)],tt[std::size_t(i)],r[std::size_t(i)],x[std::size_t(i+1)],tt[std::size_t(i+1)]));
    const NP X0=x[0],T0=tt[0],R0=r[0],S0=wkern::vrij11::kruis(T0,R0);
    auto T=[&](double t,double M[3][3],NP& v) {
        const int i=std::clamp(int(t*N),0,N);
        auto [p,d]=b.op(t);
        const NP td=een(d);
        const NP rt=een(stap(x[std::size_t(i)],tt[std::size_t(i)],r[std::size_t(i)],p,td));
        const NP st=wkern::vrij11::kruis(td,rt);
        // M = F(t) F(0)^T met F = [t r s].
        const NP F1[3]={td,rt,st},F0[3]={T0,R0,S0};
        for (int a=0;a<3;++a) for (int c=0;c<3;++c) {
            double som=0;
            for (int m=0;m<3;++m) {
                const double f1[3]={F1[m].x,F1[m].y,F1[m].z},f0[3]={F0[m].x,F0[m].y,F0[m].z};
                som+=f1[a]*f0[c];
            }
            M[a][c]=som;
        }
        v={p.x-(M[0][0]*X0.x+M[0][1]*X0.y+M[0][2]*X0.z),p.y-(M[1][0]*X0.x+M[1][1]*X0.y+M[1][2]*X0.z),
           p.z-(M[2][0]*X0.x+M[2][1]*X0.y+M[2][2]*X0.z)};
    };
    return vang("veeg langs een pad",[&]{ return veeg_affien(prof,T,b.breuken(),gesloten(profiel),maat,"veeg langs een pad"); });
}

} // namespace concrete
