// Lichaam uit een B-rep in tabelvorm (analytische en B-splinevlakken): inlezen, randen bemonsteren, meten en net.
#include "boot15maat.h"
#include "boot15net.h"
#include <charconv>

namespace wkern::boot15 {
namespace {
using namespace vrij11;

struct Basis { int g,n; Rij k; };
struct Monster { double t; P p; Id id; };
struct Rand {
    int a,b;
    Kromme k;
    std::vector<Monster> spoor;
    void bemonster(P begin,P eind,Bouw& net);
};
struct Stuk {
    Drager s;
    bool keer=false;
    std::vector<int> kanten;
};

// Het bewerkingsargument bestaat uit vier numerieke tabellen met verwijzingen
// naar eerdere tabellen. Lees zonder een tweede kopie van het controlenet.
struct Lezer {
    std::string_view t;
    std::vector<P> punten;
    std::vector<Basis> bases;
    void wit() {
        auto n=t.find_first_not_of(" \t\r\n");
        eis(n!=t.npos,"onvolledig bootrecept");
        t.remove_prefix(n);
    }
    bool neem(char c) {
        wit();
        if (t[0]!=c) return false;
        t.remove_prefix(1);
        return true;
    }
    void eis_teken(char c) { eis(neem(c),"onverwacht teken in bootrecept"); }
    double getal() {
        wit();
        double v;
        auto r=std::from_chars(t.data(),t.data()+t.size(),v);
        eis(r.ec==std::errc{} && std::isfinite(v),"ongeldig getal in bootrecept");
        t.remove_prefix(r.ptr-t.data());
        return v;
    }
    double volgende() { eis_teken(','); return getal(); }
    int geheel() {
        double x=getal();
        eis(std::abs(x)<1e7 && x==std::floor(x),"geen geldige index in bootrecept");
        return int(x);
    }
    int index() { eis_teken(','); return geheel(); }
    template<class F> void tabel(F lees) {
        eis_teken(','); eis_teken('[');
        do { eis_teken('['); lees(); eis_teken(']'); } while(neem(','));
        eis_teken(']');
    }
    void begin() {
        auto pos=t.find("\"ops\"");
        eis(pos!=t.npos,"bootbewerking ontbreekt");
        t.remove_prefix(pos+5);
        eis_teken(':'); eis_teken('['); eis_teken('[');
        wit();
        eis(t.substr(0,8)=="\"boot15\"","bootbewerking ontbreekt");
        t.remove_prefix(8);
        tabel([&]{
            P p{getal(),volgende(),volgende()};
            eis(norm(p)<9e15,"punt buiten bereik");
            punten.push_back(p/1e10);
        });
        tabel([&]{
            int g=geheel(),n=index();
            eis(0<g && g<=15 && g<n && n<=4096,"ongeldige splinebasis");
            Rij k(g+1,0.);
            for (int i=g+1;i<n;++i) {
                double x=volgende();
                eis(x>=k.back() && x>k[i-g] && x<1,"ongeldige splineknopen");
                k.push_back(x);
            }
            k.resize(n+g+1,1.);
            bases.push_back({g,n,std::move(k)});
        });
    }
    P punt() { return punten.at(index()); }
    P eenheid(P p) {
        eis(std::abs(norm(p)-1)<1e-8,"ongeldige as");
        return p/norm(p);
    }
    void assen(Assen& s) {
        s.o=punt(); s.z=eenheid(punt());
        s.y=eenheid(kruis(s.z,eenheid(punt())));
        s.x=kruis(s.y,s.z);
    }
    void kromme(Kromme& k) {
        k.soort=index();
        if (k.soort==0) { k.o=punt(); k.x=eenheid(punt()); }
        else if (k.soort==3) {
            const auto& b=bases.at(index());
            k.g=b.g; k.k=b.k;
            for (int i=0;i<b.n;++i) k.p.push_back(punt());
        } else {
            eis(k.soort==1 || k.soort==2,"onbekende randkromme");
            assen(k); k.a=volgende(); k.b=k.soort==1?k.a:volgende();
            eis(k.a>=k.b && k.b>0,"ongeldige kegelsnede");
        }
    }
    void drager(Drager& s,bool& keer) {
        int type=geheel();
        keer=type<0;
        s.soort=std::abs(type);
        if (s.soort==7) {
            s.z=eenheid(punt());
            kromme(s.basis);
            eis(s.basis.soort==3,"extrusie zonder splineprofiel");
        } else if (s.soort==6) {
            const auto& u=bases.at(index());
            const auto& v=bases.at(index());
            eis(u.n<=128 && v.n<=128,"te groot stuurpuntennet");
            auto& l=s.lap;
            l.gu=u.g; l.gv=v.g; l.ku=u.k; l.kv=v.k;
            if (index()) s.periode.v=1;
            const bool rationeel=index()!=0;
            l.w.assign(u.n,Rij(v.n,1));
            l.p.resize(u.n);
            for (auto& rij:l.p) for (int i=0;i<v.n;++i) rij.push_back(punt());
            if (rationeel) for (auto& rij:l.w) for (auto& w:rij) w=volgende();
            l.toets();
            if (s.periode.v) for (int i=0;i<u.n;++i)
                eis(l.p[i].front()==l.p[i].back() && l.w[i].front()==l.w[i].back(),
                    "open naad op gesloten spline");
        } else {
            eis(s.soort>=1 && s.soort<=5,"onbekende drager");
            assen(s);
            if (s.soort!=1) {
                s.periode.u=2*pi;
                s.a=volgende();
                eis(s.a>0,"ongeldige straal");
            }
            if (s.soort==3 || s.soort==4) s.b=volgende();
            if (s.soort==3) eis(s.b>0 && s.b<pi/2,"ongeldige kegelhoek");
            if (s.soort==4) {
                eis(s.a>s.b && s.b>0,"geen ringtorus");
                s.periode.v=2*pi;
            }
        }
        s.start();
    }
};

#ifdef WKERN_BOOT15_NET_FIJN
constexpr double netdoel=0.008;
#else
constexpr double netdoel=0.012;
#endif
// Bemonster eenmaal per rand. Het interval op de ruimtelijke kromme is
// onafhankelijk van de topologische eindpunten waarmee het net sluit.
void Rand::bemonster(P begin,P eind,Bouw& net) {
    double l=k.parameter(begin),r=k.parameter(eind);
    if (k.soort==1 || k.soort==2) {
        if (a==b) r=l+2*pi;
        else if (r<l) r+=2*pi;
    } else if (a==b && k.soort==3) { l=0; r=1; }
    eis(r>l && norm(k.punt(l)-begin)<.008 && norm(k.punt(r)-eind)<.008,
        "ongeldige uiteinden van randkromme");
    spoor.push_back({l,k.punt(l),net.punt(begin)});
    auto deel=[&](auto& zelf,double t,P q,int d)->void {
        const auto m=spoor.back();
        double h=t-m.t;
        P p=k.punt(m.t+h*.5);
        auto fout=[&](P x){
            P y=x-m.p,z=q-m.p;
            return norm(y-z*(dot(z,z)>0?std::clamp(dot(y,z)/dot(z,z),0.,1.):0));
        };
        bool lang=(k.soort==1 || k.soort==2) && h>.35;
        if (lang || fout(p)>netdoel*.5 || (k.soort==3 &&
            (fout(k.punt(m.t+h*.25))>netdoel*.5 || fout(k.punt(m.t+h*.75))>netdoel*.5))) {
            eis(d<22,"randbemonstering convergeert niet");
            zelf(zelf,m.t+h*.5,p,d+1);
            zelf(zelf,t,q,d+1);
        } else spoor.push_back({t,q,t==r?net.punt(eind):geen});
    };
    if (k.soort==3) for (double t:k.k) if (t>spoor.back().t && t<r)
        deel(deel,t,k.punt(t),0);
    deel(deel,r,k.punt(r),0);
    // De kwadratuur gebruikt iedere knoop. Voor het net zijn dicht
    // opeenvolgende knopen binnen de koordetolerantie overbodig.
    P laatste=begin;
    for (std::size_t i=1;i+1<spoor.size();++i) {
        auto& m=spoor[i];
        if (std::min(norm(m.p-laatste),norm(m.p-eind))>=netdoel*.2) {
            m.id=net.punt(m.p);
            laatste=m.p;
        }
    }
}

using Lus=std::vector<int>;
// Een Eulerkring per samenhangende component. Een naad wordt heen en
// terug doorlopen, met de omlopende rand ertussen.
std::vector<Lus> sluit(const std::vector<Rand>& r,const Stuk& s) {
    std::map<int,Lus> uit;
    auto begin=[&](int i){ const auto& e=r[std::abs(i)-1]; return i>0?e.a:e.b; };
    for (int i:s.kanten) uit[begin(i)].push_back(i);
    std::vector<Lus> lussen;
    for (auto& p:uit) if (!p.second.empty()) {
        Lus pad,om;
        int a=p.first;
        while (true) {
            auto& rij=uit.at(a);
            if (!rij.empty()) {
                int i=rij.back();
                rij.pop_back(); pad.push_back(i); a=begin(-i);
            } else {
                if (pad.empty()) break;
                om.push_back(pad.back()); pad.pop_back();
                a=begin(om.back());
            }
        }
        std::reverse(om.begin(),om.end());
        int laatst=om.back();
        for (int i:om) {
            eis(begin(-laatst)==begin(i) && i!=-laatst,"randgraaf sluit niet");
            laatst=i;
        }
        lussen.push_back(std::move(om));
    }
    return lussen;
}

// Een pool van een spline is een volledige rij gelijke stuurpunten.
// Neem aan zo'n uiteinde de eenzijdige limiet langs de kromme.
UV projecteer(const Drager& s,const Kromme& k,const Monster& m,const Monster& ander,
              std::optional<UV> zaad) {
    if (s.soort==6) for (int i=0;i<2;++i) {
        const auto& rij=i?s.lap.p.back():s.lap.p.front();
        if (norm(m.p-rij.front())>1e-6) continue;
        if (std::all_of(rij.begin(),rij.end(),[&](P x){return norm(x-rij.front())<1e-9;})) {
            const double h=1e-4*(ander.t-m.t);
            UV a=s.zoek(k.punt(m.t+2*h)),b=s.zoek(k.punt(m.t+h),a);
            return {double(i),std::clamp(2*b.v-a.v,0.,1.)};
        }
    }
    // Een rand kan precies eindigen op een andere tak van een bijna
    // gevouwen lap. Volg dan de plaats van binnen de rand naar haar einde.
    if (s.soort==6) zaad=s.zoek(k.punt(m.t+(ander.t-m.t)*.125),zaad);
    return s.zoek(m.p,zaad);
}

Som vlak(const Stuk& stuk,const std::vector<Rand>& r,P o,Bouw& b) {
    const auto& s=stuk.s;
    std::vector<std::vector<Knoop>> omtrek;
    Som som;
    std::optional<Integraal> integreer;
    for (auto& lus:sluit(r,stuk)) {
        auto& l=omtrek.emplace_back();
        std::optional<UV> vorige;
        auto verbind=[&](UV a,UV z,Id id) {
            double d=norm(s.eval(a).p-s.eval(z).p);
            eis(d<.008,"kloof tussen geprojecteerde randen");
            eis((!s.periode.u || std::abs(a.u-z.u)<s.periode.u/2) &&
                (!s.periode.v || std::abs(a.v-z.v)<s.periode.v/2),"open lus in parametergebied");
            if (std::abs(a.u-z.u)+std::abs(a.v-z.v)>1e-12)
                som.tel(integreer->langs(nullptr,0,a,1,z));
            // Twee parameterpunten met dezelfde ruimtelijke pool.
            if (s.soort==6 && d<1e-7 && std::abs(a.v-z.v)>.1)
                l.push_back({a.u,a.v,id});
        };
        for (int nr:lus) {
            auto& e=r[std::abs(nr)-1];
            int n=int(e.spoor.size())-1;
            auto m=[&](int i)->const Monster& {return e.spoor[nr>0?i:n-i];};
            try {
                UV a=projecteer(s,e.k,m(0),m(1),vorige);
                if (!integreer) {
                    double basis=a.v;
#ifdef WKERN_BOOT15_FIJN
                    if (s.soort==6) basis=.5;
#endif
                    integreer.emplace(Integraal{s,o,basis});
                }
                if (vorige) verbind(*vorige,a,m(0).id);
                for (int j=0;j<n;++j) {
                    const auto& van=m(j);
                    const auto& tot=m(j+1);
                    if (van.id!=geen) l.push_back({a.u,a.v,van.id});
                    UV z=j+1==n?projecteer(s,e.k,tot,van,a):s.zoek(tot.p,a);
                    som.tel(integreer->langs(&e.k,van.t,a,tot.t,z));
                    a=z;
                }
                vorige=a;
            } catch (const NietOndersteund& ex) {
                throw NietOndersteund("rand "+std::to_string(nr)+" "+ex.what());
            }
        }
        UV begin{l.front().u,l.front().v};
        verbind(*vorige,begin,l.front().id);
    }
    if (stuk.keer) som.m[0]*=-1;
    eis(som.m[0]>0 && std::isfinite(som.m[0]),"lussen begrenzen geen positief oppervlak");
    maas(b,std::move(omtrek),stuk.keer,[&](double u,double v){return s.eval({u,v});},
         s.soort==1?0:netdoel);
    return som;
}
}

Boot maak(std::string_view recept) {
    Boot boot;
    Bouw& b=boot.bouw;
    Lezer lees{recept,{},{}};
    lees.begin();
    std::vector<Stuk> stukken;
    lees.tabel([&]{
        auto& v=stukken.emplace_back();
        lees.drager(v.s,v.keer);
        static const char* namen[]={"","plane","cylinder","cone","torus","sphere","bspline","other"};
        ++b.vlakken[namen[v.s.soort]];
    });
    std::vector<Rand> r;
    P min{1e6,1e6,1e6},max=min*(-1);
    lees.tabel([&]{
        Rand& e=r.emplace_back();
        e.a=lees.geheel(); e.b=lees.index();
        stukken.at(lees.index()).kanten.push_back(int(r.size()));
        stukken.at(lees.index()).kanten.push_back(-int(r.size()));
        lees.kromme(e.k);
        try {
            e.bemonster(lees.punten.at(e.a),lees.punten.at(e.b),b);
        } catch (const NietOndersteund& ex) {
            throw NietOndersteund("rand "+std::to_string(r.size())+" "+ex.what());
        }
        for (const auto& m:e.spoor) {
            min={std::min(min.x,m.p.x),std::min(min.y,m.p.y),std::min(min.z,m.p.z)};
            max={std::max(max.x,m.p.x),std::max(max.y,m.p.y),std::max(max.z,m.p.z)};
        }
    });
    lees.eis_teken(']'); lees.eis_teken(']');
    P o=(min+max)*.5;
    Som som;
    for (std::size_t i=0;i<stukken.size();++i) {
        try {
            som.tel(vlak(stukken[i],r,o,b));
        } catch (const NietOndersteund& ex) {
            throw NietOndersteund("vlak "+std::to_string(i)+" ("+std::to_string(stukken[i].s.soort)+") "+ex.what());
        }
    }
    som.voltooi(o,boot);
    return boot;
}
}
