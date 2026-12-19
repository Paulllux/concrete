// Recepten voor vrije vlakken: lappen en bewerkingen lezen, en de Coons-combinatie.
#include "vrij11.h"
#include <charconv>

namespace wkern::vrij11 {
namespace {

// zoek_recept heeft de bank al op geldige JSON en unieke naam getoetst.
// Neem alleen de ops van dat object over. Sla andere waarden als geheel over.
using Tekst=std::string_view;
Tekst neem(Tekst& s) {
    auto begin=s.find_first_not_of(" \t\r\n,:");
    eis(begin!=Tekst::npos,"onvolledig vrij recept");
    s.remove_prefix(begin);
    int niveau=0;
    bool aanhaling=false;
    for (std::size_t i=0;i<s.size();++i) {
        char c=s[i];
        if (aanhaling && c=='\\') { ++i; continue; }
        if (c=='"') aanhaling=!aanhaling;
        if (!aanhaling) {
            if (!niveau && (c==',' || c==':' || c==' ' || c=='\t' || c=='\r' || c=='\n')) {
                auto stuk=s.substr(0,i);
                s.remove_prefix(i);
                return stuk;
            }
            if (c=='{' || c=='[') ++niveau;
            if (c=='}' || c==']') --niveau;
        }
    }
    auto stuk=s;
    s={};
    return stuk;
}

std::vector<Tekst> lijst(Tekst s,char haak='[') {
    eis(s.size()>=2 && s.front()==haak && s.back()==(haak=='['?']':'}'),"lijst verwacht");
    s=s.substr(1,s.size()-2);
    std::vector<Tekst> r;
    while (s.find_first_not_of(" \t\r\n")!=Tekst::npos) r.push_back(neem(s));
    return r;
}

Tekst bewerking(Tekst bank,Tekst naam) {
    if (bank.find("\"vrij11\"")==Tekst::npos) return {};
    const auto begin=bank.find('['),eind=bank.rfind(']');
    eis(eind!=Tekst::npos && begin<eind,"receptbank is geen lijst");
    bank=bank.substr(begin,eind-begin+1);
    for (auto g:lijst(bank)) {
        auto velden=lijst(g,'{');
        Tekst id,ops;
        for (std::size_t i=1;i<velden.size();i+=2) {
            if (velden[i-1]=="\"naam\"") id=velden[i];
            if (velden[i-1]=="\"ops\"") ops=velden[i];
        }
        if (id.size()!=naam.size()+2 || id.substr(1,naam.size())!=naam || ops.empty()) continue;
        auto rij=lijst(ops);
        if (rij.size()!=1 || rij[0].front()!='[') return {};
        auto spec=lijst(rij[0]);
        if (!spec.empty() && spec[0]=="\"vrij11\"") return rij[0];
    }
    return {};
}

double getal(Tekst s) {
    double x=0;
    auto eind=s.data()+s.size();
    auto r=std::from_chars(s.data(),eind,x);
    eis(r.ec==std::errc{} && r.ptr==eind && std::isfinite(x),"ongeldig getal in vrij recept");
    return x;
}
Rij rij(Tekst s) {
    Rij r;
    for (auto t:lijst(s)) r.push_back(getal(t));
    return r;
}
int graad(Tekst s) {
    double g=getal(s);
    eis(g>=1 && g<=15 && g==std::floor(g),"ongeldige splinegraad");
    return int(g);
}
std::vector<P> punten(Tekst s,Rij* w=nullptr) {
    std::vector<P> r;
    for (auto t:lijst(s)) {
        auto p=rij(t);
        eis(p.size()==3 || (w && p.size()==4),"ongeldig stuurpunt");
        r.push_back({p[0],p[1],p[2]});
        if (w) w->push_back(p.size()==4?p[3]:1);
    }
    return r;
}
Lap lees_lap(Tekst s) {
    auto a=lijst(s);
    eis(a.size()==5,"onvolledige lap");
    Lap l;
    l.gu=graad(a[0]); l.gv=graad(a[1]);
    l.ku=rij(a[2]); l.kv=rij(a[3]);
    for (auto t:lijst(a[4])) {
        eis(l.p.size()<128,"te veel rijen in invoerlap");
        l.w.emplace_back();
        l.p.push_back(punten(t,&l.w.back()));
        eis(l.p.back().size()<=128,"te veel polen in invoerrij");
    }
    l.toets();
    return l;
}

// De bilineaire Coons-combinatie in Bernsteincoëfficiënten. De lineaire
// mengfuncties krijgen na graadverhoging de waarden i/g en 1-i/g.
Lap coons(Tekst s) {
    auto a=lijst(s);
    eis(a.size()==4,"Coons vraagt vier randen");
    std::vector<std::vector<P>> r;
    for (auto t:a) r.push_back(punten(t));
    for (int i=0;i<4;++i)
        eis(r[i].size()>=2 && r[i].size()<=16 && r[i].size()==r[(i+2)%4].size() &&
            !r[(i+1)%4].empty() && r[i].back()==r[(i+1)%4].front(),"open of ongelijke Coons-randen");
    Lap l;
    l.gu=int(r[0].size())-1; l.gv=int(r[1].size())-1;
    auto knopen=[](int g) { Rij k(g+1,0); k.resize(2*g+2,1); return k; };
    l.ku=knopen(l.gu); l.kv=knopen(l.gv);
    auto meng=[](P p,P q,double t) { return p*(1-t)+q*t; };
    for (int i=0;i<=l.gu;++i) {
        l.p.emplace_back();
        l.w.emplace_back(l.gv+1,1.);
        const double u=double(i)/l.gu;
        for (int j=0;j<=l.gv;++j) {
            const double v=double(j)/l.gv;
            P h=meng(r[0][i],r[2][l.gu-i],v);
            P k=meng(r[3][l.gv-j],r[1][j],u);
            P hoek=meng(meng(r[0].front(),r[0].back(),u),meng(r[2].back(),r[2].front(),u),v);
            l.p.back().push_back(h+k-hoek);
        }
    }
    l.toets();
    return l;
}
}

Lap lees_oppervlak(std::string_view tekst,bool vullen) {
    return vullen?coons(tekst):lees_lap(tekst);
}

std::optional<Bouw> bouw(std::string_view bank,std::string_view naam) {
    auto t=bewerking(bank,naam);
    if (t.empty()) return {};
    auto a=lijst(t);
    eis(a.size()>=4 && a[1].front()=='"',"onvolledig vrij recept");
    Op o;
    o.soort=a[1].substr(1,a[1].size()-2);
    o.data=rij(a[2]);
    eis(a.size()==4,"overtollige of ontbrekende vormgegevens");
    o.lap=lees_lap(a[3]);
    Bouw b;
    if (o.soort=="rol") rol(b,o);
    else if (o.soort=="groei" || o.soort=="bovenrand") rond(b,o);
    else throw NietOndersteund("gebruik de NURBS-bewerkingen voor vrije vlakken");
    eis(b.m.v>0 && b.m.a>0 && std::isfinite(b.m.v) && std::isfinite(b.m.a),
        "geen positief gesloten lichaam onder vrije vlakken");
    // Reserve voor de constructie van de grenzen en afronding in de
    // gesloten formules. Dit is een schatting, geen intervalbewijs.
    b.m.dv+=2e-13*b.m.v;
    b.m.da+=2e-13*b.m.a;
    eis(b.m.dv<=1e-12*b.m.v && b.m.da<=1e-12*b.m.a,"onvoldoende nauwkeurige vlakmeting");
    return b;
}
}
