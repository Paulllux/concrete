// Doorsnede-uitdrukkingen: het lichaam zelf, zijn offset (groeien en krimpen), een verschil, en de
// lossing van gekozen wanden.
#include "noffset_in.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
constexpr long long BLAD=100000000LL; // sleutel = blad * BLAD + voortbrenger * 4 + zone

// Evenwijdig element op afstand s naar rechts (naar buiten). Een boog linksom groeit, rechtsom krimpt;
// voorbij zijn middelpunt keert hij om (straal |r - s| aan de overkant).
bool verschuif(const El& e,double s,El& uit,double tol) {
    if (!e.boog) {
        Q n=rechts(e.raak(0));
        uit=lijnstuk(e.a+n*s,e.b+n*s);
        return true;
    }
    double rr=e.dh>0?e.r+s:e.r-s;
    if (std::abs(rr)<=tol) return false;
    uit=e;
    double k=rr/e.r;
    uit.a=e.c+(e.a-e.c)*k;
    uit.b=e.c+(e.b-e.c)*k;
    uit.r=std::abs(rr);
    if (rr<0) uit.h0=e.h0+pi;
    uit.sleutel=-1; uit.om=false; uit.keerzijde=rr<0;
    return true;
}
// Draaihoek van de lus in het hoekpunt na element i (positief: linksaf, een bolle hoek).
double draai(const El& in,const El& uit) {
    Q t1=in.raak(1),t2=uit.raak(0);
    return wis::atan2(kruis(t1,t2),dot(t1,t2));
}

Drager vlak(P o,P n) { Drager d; d.soort=Drager::vlak; d.o=o; d.z=n; d.x=std::abs(n.z)<.9?vrij11::kruis(n,P{0,0,1}):P{1,0,0}; return d; }
P eenheid(P a) { double l=vrij11::norm(a); eis(l>0,"offset: nulrichting"); return a/l; }
Drager wand(const Lagen& L,const El& e) {
    if (!e.boog) return vlak(L.drie(e.a,0),L.richting(rechts(e.raak(0))));
    Drager d; d.soort=Drager::cilinder; d.o=L.drie(e.c,0); d.z=L.a; d.x=L.e1; d.r=e.r;
    return d;
}

struct Afstand : Uitdr {
    const Lagen& L;
    double d;
    bool krimp;
    long long blad;
    double tol,tolz;
    std::vector<std::vector<Lus>> rauwlus; // per laag, bij krimp omgekeerd (het complement)
    struct Gen { int laag,lus,el; bool hoek; };
    std::vector<Gen> gens;
    std::vector<std::vector<std::vector<int>>> index; // [laag][lus][el] -> voortbrenger van het element
    std::vector<std::vector<std::vector<char>>> bol;  // [laag][lus][el]: bolle hoek na el

    Afstand(const Lagen& l,double afstand,bool k,int b):L(l),d(afstand),krimp(k),blad(b) {
        tol=1e-12*L.maat; tolz=1e-12*L.maat; proefmaat=1e-7*L.maat;
        for (std::size_t j=0;j<L.lagen.size();++j) {
            auto lus=L.lagen[j].lussen;
            if (krimp) for (auto& x:lus) {
                Lus y;
                for (auto i=x.size();i>0;--i) y.push_back(x[i-1].keer());
                x=y;
            }
            rauwlus.push_back(lus);
            auto& ix=index.emplace_back();
            auto& bl=bol.emplace_back();
            for (std::size_t m=0;m<lus.size();++m) {
                auto& iy=ix.emplace_back();
                auto& by=bl.emplace_back();
                for (std::size_t i=0;i<lus[m].size();++i) {
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i),false});
                    bool b2=draai(lus[m][i],lus[m][(i+1)%lus[m].size()])>1e-9;
                    by.push_back(b2);
                    if (b2) gens.push_back({int(j),int(m),int(i),true});
                }
            }
        }
    }
    // Afstand s van laag j op hoogte z en de zone (0 naast, 1 boven, 2 onder); false als de laag
    // verder dan d ligt. Op de kap (s = 0) telt de zijde.
    bool staat(int j,double z,int zijde,double& s,int& zone) const {
        const double z0=L.lagen[j].z0,z1=L.lagen[j].z1;
        if (z>z0+tolz && z<z1-tolz) { s=d; zone=0; return true; }
        if (std::abs(z-z1)<=tolz) { s=d; zone=zijde>0?1:0; return true; }
        if (std::abs(z-z0)<=tolz) { s=d; zone=zijde<0?2:0; return true; }
        double u;
        if (z>z1) { u=z-z1; zone=1; } else { u=z0-z; zone=2; }
        if (u<d-tolz) { s=std::sqrt(d*d-u*u); return true; }
        if (u<=d+tolz) {
            // Binnen een plak (zijde 0, het midden ligt meer dan tolz/2 van elke plakgrens): de exacte vergelijking, niet
            // de kap. Een plak dunner dan 2 tolz naast de kaphoogte zag de laag anders niet (een begraven paal net onder
            // de offset van de plaat: de plaat verdween uit de doorsnede).
            if (zijde==0) {
                if (!(u<d)) return false;
                s=std::sqrt(d*d-u*u); return true;
            }
            if (!(zone==1?zijde<0:zijde>0)) return false;
            s=0; return true;
        }
        return false;
    }
    double s_zone(int j,int zone,double z) const {
        if (zone==0) return d;
        double u=zone==1?z-L.lagen[j].z1:L.lagen[j].z0-z;
        return std::sqrt(std::max(0.,d*d-u*u));
    }
    bool maak(const Gen& g,double s,El& uit) const {
        const auto& lus=rauwlus[g.laag][g.lus];
        const El& e=lus[g.el];
        if (!g.hoek) return verschuif(e,s,uit,tol);
        if (s<=tol) return false;
        El a,b;
        if (!verschuif(e,s,a,tol) || !verschuif(lus[(g.el+1)%lus.size()],s,b,tol)) return false;
        uit=cirkelboog(e.b,s,a.b,b.a,1);
        return true;
    }
    void rauw(double z,int zijde,std::vector<El>& uit) const override {
        for (std::size_t j=0;j<rauwlus.size();++j) {
            double s; int zone;
            if (!staat(int(j),z,zijde,s,zone)) continue;
            for (std::size_t m=0;m<rauwlus[j].size();++m) {
                const auto& lus=rauwlus[j][m];
                std::vector<El> off(lus.size());
                std::vector<char> ok(lus.size());
                for (std::size_t i=0;i<lus.size();++i) ok[i]=verschuif(lus[i],s,off[i],tol);
                for (std::size_t i=0;i<lus.size();++i) {
                    int g=index[j][m][i];
                    if (ok[i]) { off[i].sleutel=blad*BLAD+g*4+zone; uit.push_back(off[i]); }
                    std::size_t n=(i+1)%lus.size();
                    if (bol[j][m][i] && s>tol && ok[i] && ok[n]) {
                        El h=cirkelboog(lus[i].b,s,off[i].b,off[n].a,1);
                        h.sleutel=blad*BLAD+(g+1)*4+zone;
                        uit.push_back(h);
                    }
                }
            }
        }
    }
    bool in(Q x,double z,int zijde) const override {
        if (krimp) {
            const double zb=L.lagen.front().z0,zt=L.lagen.back().z1;
            double u=z-zb;
            if (u<d-tolz || (std::abs(u-d)<=tolz && zijde<0)) return false;
            u=zt-z;
            if (u<d-tolz || (std::abs(u-d)<=tolz && zijde>0)) return false;
        }
        for (std::size_t j=0;j<L.lagen.size();++j) {
            double s; int zone;
            if (!staat(int(j),z,zijde,s,zone)) continue;
            const auto& R=L.lagen[j].lussen;
            bool bin=binnen(R,x);
            if (!krimp && (bin || randafstand(R,x)<s)) return true;
            if (krimp && (!bin || randafstand(R,x)<s)) return false;
        }
        return krimp;
    }
    // Globaal op afstand: een punt van een kandidaat ligt op de rand als geen laag dichterbij ligt dan
    // haar s. Het gegroeide gebied ligt aan de kant van de voortbrenger.
    int rand(const El& e,double t0,double t1,double z,int zijde) const override {
        const double eps=1e-13*L.maat;
        if (krimp) {
            const double zb=L.lagen.front().z0,zt=L.lagen.back().z1;
            if (z-zb<d-tolz || zt-z<d-tolz) return 0;
        }
        Q m=e.punt((t0+t1)/2);
        for (std::size_t j=0;j<L.lagen.size();++j) {
            double s; int zone;
            if (!staat(int(j),z,zijde,s,zone)) continue;
            const auto& R=L.lagen[j].lussen;
            bool bin=binnen(R,m);
            double a=(krimp?!bin:bin)?0:randafstand(R,m);
            if (a<s-eps) return 0;
        }
        int zijde_gen=e.keerzijde?-1:1;
        return krimp?-zijde_gen:zijde_gen;
    }
    El element(long long sleutel,double z) const override {
        long long r=sleutel-blad*BLAD;
        const Gen& g=gens.at(std::size_t(r/4));
        const int zone=int(r%4);
        El e;
        if (!maak(g,s_zone(g.laag,zone,z),e)) {
            // Ontaard (straal nul): een punt op de plaats.
            const auto& lus=rauwlus[g.laag][g.lus];
            Q p=g.hoek?lus[g.el].b:lus[g.el].c;
            e=lijnstuk(p,p);
        }
        e.sleutel=sleutel;
        return e;
    }
    Drager drager(long long sleutel) const override {
        long long r=sleutel-blad*BLAD;
        const Gen& g=gens.at(std::size_t(r/4));
        const int zone=int(r%4);
        const auto& lus=rauwlus[g.laag][g.lus];
        const El& e=lus[g.el];
        Drager D;
        if (zone==0) {
            if (g.hoek) { D.soort=Drager::cilinder; D.o=L.drie(e.b,0); D.z=L.a; D.x=L.e1; D.r=d; return D; }
            El f;
            eis(verschuif(e,d,f,tol),"offset: ontaarde wand");
            return wand(L,f);
        }
        const double zt=zone==1?L.lagen[g.laag].z1:L.lagen[g.laag].z0;
        if (g.hoek) { D.soort=Drager::bol; D.o=L.drie(e.b,zt); D.z=L.a; D.x=L.e1; D.r=d; return D; }
        if (!e.boog) {
            D.soort=Drager::cilinder; D.o=L.drie(e.a,zt); D.z=eenheid(L.richting(e.b-e.a)); D.x=L.a; D.r=d;
            return D;
        }
        D.soort=Drager::torus; D.o=L.drie(e.c,zt); D.z=L.a; D.x=L.e1; D.R=e.r; D.r=d;
        return D;
    }
    void hoogtes(std::vector<double>& uit) const override {
        for (auto& l:L.lagen) for (double z:{l.z0,l.z1,l.z0-d,l.z0+d,l.z1-d,l.z1+d}) uit.push_back(z);
    }
};

struct Lichaam : Uitdr {
    const Lagen& L;
    long long blad;
    double tolz;
    std::vector<std::vector<std::vector<int>>> index;
    struct Gen { int laag,lus,el; };
    std::vector<Gen> gens;
    Lichaam(const Lagen& l,int b):L(l),blad(b) {
        tolz=1e-12*L.maat; proefmaat=1e-7*L.maat;
        for (std::size_t j=0;j<L.lagen.size();++j) {
            auto& ix=index.emplace_back();
            for (std::size_t m=0;m<L.lagen[j].lussen.size();++m) {
                auto& iy=ix.emplace_back();
                for (std::size_t i=0;i<L.lagen[j].lussen[m].size();++i) {
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i)});
                }
            }
        }
    }
    void rauw(double z,int zijde,std::vector<El>& uit) const override {
        int j=laag_op(L,z,zijde,tolz);
        if (j<0) return;
        for (std::size_t m=0;m<L.lagen[j].lussen.size();++m)
            for (std::size_t i=0;i<L.lagen[j].lussen[m].size();++i) {
                El e=L.lagen[j].lussen[m][i];
                e.sleutel=blad*BLAD+index[j][m][i]*4;
                e.om=false;
                uit.push_back(e);
            }
    }
    bool in(Q x,double z,int zijde) const override {
        int j=laag_op(L,z,zijde,tolz);
        return j>=0 && binnen(L.lagen[j].lussen,x);
    }
    El element(long long sleutel,double) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        El e=L.lagen[g.laag].lussen[g.lus][g.el];
        e.sleutel=sleutel; e.om=false;
        return e;
    }
    Drager drager(long long sleutel) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        return wand(L,L.lagen[g.laag].lussen[g.lus][g.el]);
    }
    void hoogtes(std::vector<double>& uit) const override {
        for (auto& l:L.lagen) { uit.push_back(l.z0); uit.push_back(l.z1); }
    }
};

struct Verschil : Uitdr {
    std::unique_ptr<Uitdr> A,B;
    long long grens; // sleutels van B beginnen bij grens
    void rauw(double z,int zijde,std::vector<El>& uit) const override { A->rauw(z,zijde,uit); B->rauw(z,zijde,uit); }
    bool in(Q x,double z,int zijde) const override { return A->in(x,z,zijde) && !B->in(x,z,zijde); }
    const Uitdr& van(long long s) const { return s>=grens?*B:*A; }
    // Een randstuk van A blijft buiten B, een randstuk van B binnen A (omgekeerd).
    int rand(const El& e,double t0,double t1,double z,int zijde) const override {
        Q m=e.punt((t0+t1)/2);
        if (e.sleutel<grens) {
            int r=A->rand(e,t0,t1,z,zijde);
            return r && !B->in(m,z,zijde)?r:0;
        }
        int r=B->rand(e,t0,t1,z,zijde);
        return r && A->in(m,z,zijde)?-r:0;
    }
    El element(long long s,double z) const override { return van(s).element(s,z); }
    Drager drager(long long s) const override { return van(s).drager(s); }
    void hoogtes(std::vector<double>& uit) const override { A->hoogtes(uit); B->hoogtes(uit); }
};

// Lossing: elk gekozen element schuift op hoogte z evenwijdig over s = k (z - z0) naar buiten; de
// hoekpunten liggen op de snijding van de verschoven buren (een raaklijnketen blijft raken).
struct Lossing : Uitdr {
    const Lagen& L;
    std::vector<std::vector<std::vector<double>>> snel; // [laag][lus][el]: k of 0
    double z0;
    long long blad;
    double tol,tolz;
    std::vector<std::vector<std::vector<int>>> index;
    struct Gen { int laag,lus,el; };
    std::vector<Gen> gens;
    Lossing(const Lagen& l,const std::vector<char>& gekozen,double k,double neutraal,int b):L(l),z0(neutraal),blad(b) {
        tol=1e-12*L.maat; tolz=1e-12*L.maat; proefmaat=1e-7*L.maat;
        for (std::size_t j=0;j<L.lagen.size();++j) {
            auto& sj=snel.emplace_back();
            auto& ix=index.emplace_back();
            for (std::size_t m=0;m<L.lagen[j].lussen.size();++m) {
                auto& sm=sj.emplace_back();
                auto& iy=ix.emplace_back();
                for (std::size_t i=0;i<L.lagen[j].lussen[m].size();++i) {
                    int f=L.lagen[j].vlak[m][i];
                    sm.push_back(f>=0 && std::size_t(f)<gekozen.size() && gekozen[f]?k:0.);
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i)});
                }
            }
        }
    }
    // De lussen van laag j op hoogte z.
    std::vector<Lus> trek(int j,double z) const {
        std::vector<Lus> uit;
        for (std::size_t m=0;m<L.lagen[j].lussen.size();++m) {
            const auto& lus=L.lagen[j].lussen[m];
            const std::size_t n=lus.size();
            std::vector<El> M(n);
            std::vector<double> s(n);
            for (std::size_t i=0;i<n;++i) {
                s[i]=snel[j][m][i]*(z-z0);
                eis(verschuif(lus[i],s[i],M[i],tol),"lossing: een wand verdwijnt");
            }
            std::vector<Q> J(n); // J[i]: hoekpunt na element i
            for (std::size_t i=0;i<n;++i) {
                std::size_t v=(i+1)%n;
                if (std::abs(draai(lus[i],lus[v]))<1e-9 && std::abs(s[i]-s[v])<=tol) { J[i]=M[i].b; continue; }
                std::vector<Snij> x;
                snijpunten(M[i],M[v],x,tol,true);
                eis(!x.empty(),"lossing: verschoven wanden snijden elkaar niet");
                Q ref=lus[i].b;
                std::size_t beste=0;
                for (std::size_t q=1;q<x.size();++q) if (lengte(x[q].p-ref)<lengte(x[beste].p-ref)) beste=q;
                J[i]=x[beste].p;
            }
            Lus l;
            for (std::size_t i=0;i<n;++i) {
                Q a=J[(i+n-1)%n],b=J[i];
                El e;
                if (!M[i].boog) {
                    e=lijnstuk(a,b);
                    eis(dot(b-a,lus[i].b-lus[i].a)>0,"lossing: een wand keert om (de vorm verandert)");
                } else {
                    e=cirkelboog(M[i].c,M[i].r,a,b,M[i].dh>0?1:-1);
                    eis(std::abs(e.dh-M[i].dh)<pi,"lossing: een boog keert om (de vorm verandert)");
                }
                e.sleutel=blad*BLAD+index[j][m][i]*4;
                l.push_back(e);
            }
            uit.push_back(std::move(l));
        }
        return uit;
    }
    void rauw(double z,int zijde,std::vector<El>& uit) const override {
        int j=laag_op(L,z,zijde,tolz);
        if (j<0) return;
        for (auto& l:trek(j,z)) for (auto& e:l) uit.push_back(e);
    }
    bool in(Q x,double z,int zijde) const override {
        int j=laag_op(L,z,zijde,tolz);
        return j>=0 && binnen(trek(j,z),x);
    }
    El element(long long sleutel,double z) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        int j=g.laag;
        double zz=std::clamp(z,L.lagen[j].z0,L.lagen[j].z1);
        El e=trek(j,zz)[g.lus][g.el];
        e.sleutel=sleutel; e.om=false;
        return e;
    }
    Drager drager(long long sleutel) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        const El& e=L.lagen[g.laag].lussen[g.lus][g.el];
        const double k=snel[g.laag][g.lus][g.el];
        if (k==0) return wand(L,e);
        if (!e.boog) {
            P n=L.richting(rechts(e.raak(0)));
            return vlak(L.drie(e.a,z0),eenheid(n-L.a*k));
        }
        Drager D;
        // De as wijst naar de grotere straal (een positieve halve tophoek, zoals STEP vraagt).
        const double t=e.dh>0?k:-k;
        D.soort=Drager::kegel; D.o=L.drie(e.c,z0); D.z=L.a*(t>0?1.:-1.); D.x=L.e1; D.r=e.r;
        D.hoek=wis::atan(std::abs(t));
        return D;
    }
    void hoogtes(std::vector<double>& uit) const override {
        for (auto& l:L.lagen) { uit.push_back(l.z0); uit.push_back(l.z1); }
    }
};
}

int Uitdr::rand(const El& e,double t0,double t1,double z,int zijde) const {
    return proef_klasse([&](Q x) { return in(x,z,zijde); },e,t0,t1,proefmaat);
}

std::unique_ptr<Uitdr> afstand_blad(const Lagen& L,double d,bool krimp,int blad) {
    return std::make_unique<Afstand>(L,d,krimp,blad);
}
std::unique_ptr<Uitdr> lichaam_blad(const Lagen& L,int blad) { return std::make_unique<Lichaam>(L,blad); }
std::unique_ptr<Uitdr> verschil(std::unique_ptr<Uitdr> a,std::unique_ptr<Uitdr> b,int blad_b) {
    auto v=std::make_unique<Verschil>();
    v->A=std::move(a); v->B=std::move(b);
    v->grens=blad_b*BLAD;
    v->proefmaat=v->A->proefmaat;
    return v;
}
std::unique_ptr<Uitdr> lossing_blad(const Lagen& L,const std::vector<char>& gekozen,double k,double z0,int blad) {
    return std::make_unique<Lossing>(L,gekozen,k,z0,blad);
}

namespace {
// Een vaste vorm per laag (onafhankelijk van de hoogte binnen de laag): de lussen worden één keer gemaakt.
// Elk element draagt zijn eigen drager (een verschoven wand blijft een vlak of cilinder).
void eis_s(bool ok,const std::string& reden) { if (!ok) eis(false,reden.c_str()); }
struct VasteLagen : Uitdr {
    const Lagen& L;
    long long blad;
    double tolz;
    std::vector<std::vector<Lus>> lussen; // per laag
    struct Gen { int laag,lus,el; };
    std::vector<Gen> gens;
    VasteLagen(const Lagen& l,int b):L(l),blad(b) { tolz=1e-12*L.maat; proefmaat=1e-7*L.maat; }
    void nummer() {
        for (std::size_t j=0;j<lussen.size();++j) for (std::size_t m=0;m<lussen[j].size();++m)
            for (std::size_t i=0;i<lussen[j][m].size();++i) {
                lussen[j][m][i].sleutel=blad*BLAD+(long long)(gens.size())*4;
                lussen[j][m][i].om=false;
                gens.push_back({int(j),int(m),int(i)});
            }
    }
    void rauw(double z,int zijde,std::vector<El>& uit) const override {
        const int j=laag_op(L,z,zijde,tolz);
        if (j<0) return;
        for (auto& l:lussen[std::size_t(j)]) for (auto& e:l) uit.push_back(e);
    }
    bool in(Q x,double z,int zijde) const override {
        const int j=laag_op(L,z,zijde,tolz);
        return j>=0 && binnen(lussen[std::size_t(j)],x);
    }
    El element(long long sleutel,double) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        El e=lussen[std::size_t(g.laag)][std::size_t(g.lus)][std::size_t(g.el)];
        e.sleutel=sleutel; e.om=false;
        return e;
    }
    Drager drager(long long sleutel) const override {
        const Gen& g=gens.at(std::size_t((sleutel-blad*BLAD)/4));
        return wand(L,lussen[std::size_t(g.laag)][std::size_t(g.lus)][std::size_t(g.el)]);
    }
    void hoogtes(std::vector<double>& uit) const override {
        for (auto& l:L.lagen) { uit.push_back(l.z0); uit.push_back(l.z1); }
    }
};
// Het element van a naar b op de drager van m (lijn of boog); het mag niet omkeren t.o.v. oud.
El tussen(const El& m,const El& oud,Q a,Q b,double tol,const std::string& wat) {
    eis_s(lengte(b-a)>tol,wat+": een wand verdwijnt");
    if (!m.boog) {
        eis_s(dot(b-a,oud.b-oud.a)>0,wat+": een wand keert om (de vorm verandert)");
        return lijnstuk(a,b);
    }
    El e=cirkelboog(m.c,m.r,a,b,m.dh>0?1:-1);
    eis_s(std::abs(e.dh-m.dh)<pi,wat+": een boog keert om (de vorm verandert)");
    return e;
}
// Het snijpunt van de onbegrensde dragers van x en y het dichtst bij ref.
bool snijpunt(const El& x,const El& y,Q ref,double tol,Q& uit) {
    std::vector<Snij> s;
    snijpunten(x,y,s,tol,true);
    if (s.empty()) return false;
    std::size_t b=0;
    for (std::size_t q=1;q<s.size();++q) if (lengte(s[q].p-ref)<lengte(s[b].p-ref)) b=q;
    uit=s[b].p;
    return true;
}
// Ligt y op dezelfde drager als x en in dezelfde zin (dezelfde lijn of cirkel)?
bool zelfde_drager(const El& x,const El& y,double tol) {
    if (x.boog!=y.boog) return false;
    if (!x.boog) {
        const Q t=x.b-x.a;
        const double l=lengte(t);
        return std::abs(kruis(t,y.a-x.a))<=tol*l && std::abs(kruis(t,y.b-x.a))<=tol*l && dot(t,y.b-y.a)>0;
    }
    return lengte(x.c-y.c)<=tol && std::abs(x.r-y.r)<=tol && (x.dh>0)==(y.dh>0);
}
bool gekozen_el(const Laag& laag,std::size_t m,std::size_t i,const std::vector<char>& gekozen) {
    const int f=laag.vlak[m][i];
    return f>=0 && std::size_t(f)<gekozen.size() && gekozen[std::size_t(f)];
}

struct Verschoven : VasteLagen {
    Verschoven(const Lagen& l,const std::vector<char>& gekozen,double d,int bl):VasteLagen(l,bl) {
        const double tol=1e-12*L.maat;
        const std::string wat="vlakken verschuiven";
        for (auto& laag:L.lagen) {
            auto& uit=lussen.emplace_back();
            for (std::size_t m=0;m<laag.lussen.size();++m) {
                const auto& lus=laag.lussen[m];
                const std::size_t n=lus.size();
                std::vector<El> M(n);
                std::vector<double> s(n);
                for (std::size_t i=0;i<n;++i) {
                    s[i]=gekozen_el(laag,m,i,gekozen)?d:0.;
                    eis_s(verschuif(lus[i],s[i],M[i],tol),wat+": een boog verdwijnt");
                    eis_s(!(M[i].boog && M[i].keerzijde),wat+": een boog voorbij zijn middelpunt");
                }
                std::vector<Q> J(n);
                for (std::size_t i=0;i<n;++i) {
                    const std::size_t v=(i+1)%n;
                    if (s[i]==0 && s[v]==0) { J[i]=lus[i].b; continue; }
                    if (std::abs(draai(lus[i],lus[v]))<1e-9 && s[i]==s[v]) { J[i]=M[i].b; continue; }
                    eis_s(snijpunt(M[i],M[v],lus[i].b,tol,J[i]),wat+": verschoven wanden snijden elkaar niet");
                }
                Lus lu;
                for (std::size_t i=0;i<n;++i) {
                    const Q a=J[(i+n-1)%n],b=J[i];
                    if (s[i]==0 && lengte(a-lus[i].a)==0 && lengte(b-lus[i].b)==0) lu.push_back(lus[i]);
                    else lu.push_back(tussen(M[i],lus[i],a,b,tol,wat));
                }
                uit.push_back(std::move(lu));
            }
        }
        nummer();
    }
};

struct Zonder : VasteLagen {
    Zonder(const Lagen& l,const std::vector<char>& gekozen,int bl):VasteLagen(l,bl) {
        const double tol=1e-12*L.maat;
        const std::string wat="vlakken verwijderen";
        for (auto& laag:L.lagen) {
            auto& uit=lussen.emplace_back();
            for (std::size_t m=0;m<laag.lussen.size();++m) {
                const auto& lus=laag.lussen[m];
                const std::size_t n=lus.size();
                std::vector<char> weg(n);
                std::size_t over=0;
                for (std::size_t i=0;i<n;++i) { weg[i]=gekozen_el(laag,m,i,gekozen); over+=!weg[i]; }
                if (!over) {
                    // De hele lus weg: een gat sluit; zonder buitenrand blijft er niets over.
                    eis_s(oppervlak(lus)<0,wat+": de hele buitenrand van een laag");
                    continue;
                }
                if (over==n) { uit.push_back(lus); continue; }
                // Blijvende elementen in volgorde, beginnend na een weggenomen stuk.
                std::size_t s0=0;
                while (!(!weg[s0] && weg[(s0+n-1)%n])) ++s0;
                std::vector<std::size_t> blijf;
                for (std::size_t k=0;k<n;++k) if (!weg[(s0+k)%n]) blijf.push_back((s0+k)%n);
                const std::size_t nb=blijf.size();
                // Per opening k (tussen blijf[k] en blijf[k+1]): het hoekpunt, of samen (zelfde drager).
                std::vector<Q> J(nb);
                std::vector<char> samen(nb,0);
                for (std::size_t k=0;k<nb;++k) {
                    const std::size_t i=blijf[k],v=blijf[(k+1)%nb];
                    if ((i+1)%n==v) { J[k]=lus[i].b; continue; }
                    if (zelfde_drager(lus[i],lus[v],tol)) { samen[k]=1; continue; }
                    const Q ref=(lus[(i+1)%n].a+lus[(v+n-1)%n].b)*.5;
                    eis_s(snijpunt(lus[i],lus[v],ref,tol,J[k]),wat+": de buren snijden elkaar niet");
                }
                std::size_t k0=0;
                while (k0<nb && samen[(k0+nb-1)%nb]) ++k0;
                eis_s(k0<nb,wat+": de lus valt samen tot één drager");
                Lus lu;
                for (std::size_t q=0;q<nb;) {
                    const std::size_t k=(k0+q)%nb;
                    std::size_t e=k,stap=1;
                    while (samen[e]) { e=(e+1)%nb; ++stap; }
                    const std::size_t i=blijf[k];
                    const Q a=J[(k+nb-1)%nb],bq=J[e];
                    if (e==k && lengte(a-lus[i].a)==0 && lengte(bq-lus[i].b)==0) lu.push_back(lus[i]);
                    else {
                        El oud=lus[i];
                        oud.b=lus[blijf[e]].b;
                        lu.push_back(tussen(lus[i],oud,a,bq,tol,wat));
                    }
                    q+=stap;
                }
                uit.push_back(std::move(lu));
            }
        }
        nummer();
    }
};
}

std::unique_ptr<Uitdr> verschoven_blad(const Lagen& L,const std::vector<char>& gekozen,double d,int blad) {
    return std::make_unique<Verschoven>(L,gekozen,d,blad);
}
std::unique_ptr<Uitdr> zonder_blad(const Lagen& L,const std::vector<char>& gekozen,int blad) {
    return std::make_unique<Zonder>(L,gekozen,blad);
}
}
