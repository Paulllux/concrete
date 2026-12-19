// Schil: gerichte begrenzing van een geveegd lichaam met vlakken, trims en vrije dragers.
#include "veeglichaam.h"
#include <algorithm>
#include <sstream>
#include "wis.h"


namespace wkern::lichaam {
namespace {
constexpr double tol=2e-8;

std::string plaats(V3 p) {
    std::ostringstream s;
    s<<"("<<p[0]<<","<<p[1]<<","<<p[2]<<")";
    return s.str();
}

V3 normaal(Drager d,V3 p) {
    V3 q=p-d.c;
    if(d.type=="sphere") return eenheid(q);
    V3 v=q-dot(q,d.as)*d.as;
    if(d.type=="cylinder") return eenheid(v);
    if(d.type=="cone") return eenheid(eenheid(v)-wis::tan(d.s)*d.as);
    if(d.type=="torus") return eenheid(q-d.r*eenheid(v));
    weiger("onbekende drager");
}

// Ook twee verschillende parametrisaties van dezelfde boog kunnen aan elkaar grenzen.
bool op(const Kromme& f,V3 p) {
    int k=0;
    double best=1e300;
    constexpr int n=32;
    for(int i=0;i<=n;++i) {
        double d=norm(f(double(i)/n)-p);
        if(d<best) {k=i;best=d;}
    }
    double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
    for(int i=0;i<60;++i) {
        double x=(2*a+b)/3,y=(a+2*b)/3;
        if(norm(f(x)-p)<norm(f(y)-p)) b=y; else a=x;
    }
    return norm(f((a+b)/2)-p)<tol;
}
bool gelijk(const Kromme& f,const Kromme& g) {
    for(int i=1;i<12;++i) {
        double t=i/12.;
        V3 p=f(t),q=g(t);
        if(norm(p-q)>tol && (!op(f,q) || !op(g,p))) return false;
    }
    return true;
}
}

void Schil::voeg(Vlak v,std::vector<Lus> lussen) {
    auto knoop=[&](V3 p) {
        if(!std::isfinite(norm(p))) weiger("niet-eindig hoekpunt");
        for(int i=0;i<int(punten.size());++i) if(norm(punten[i]-p)<tol) return i;
        punten.push_back(p);
        return int(punten.size())-1;
    };
    for(auto& l:lussen) {
        std::vector<int> rij;
        if(!v.uv.empty()) v.uvribbe.emplace_back();
        for(size_t j=0;j<l.size();++j) {
            auto& f=l[j];
            int a=knoop(f(0)),b=knoop(f(1));
            if(b!=knoop(l[(j+1)%l.size()](0))) weiger("open lus bij "+plaats(f(1))+" naar "+plaats(l[(j+1)%l.size()](0)));
            if(a==b) {
                if(norm(f(.5)-f(0))>tol || norm(f(.25)-f(0))>tol) weiger("verdeel gesloten ribbe bij "+plaats(f(0)));
                if(!v.uv.empty()) v.uvribbe.back().push_back(-1);
                continue;
            }
            if(!v.uv.empty()) v.uvribbe.back().push_back(int(rij.size()));
            int id=0;
            for(int i=0;i<int(ribben.size());++i) {
                const auto& e=ribben[i];
                if(e.a==b && e.b==a && gelijk(f,om(e.f))) {id=-i-1;break;}
                if(e.a==a && e.b==b && gelijk(f,e.f)) {id=i+1;break;}
            }
            if(!id) {
                ribben.push_back({a,b,f});
                id=int(ribben.size());
            }
            if(v.f && v.uv.empty()) v.zijden.at(j)=id;
            rij.push_back(id);
        }
        if(rij.size()<2) weiger("ingestorte lus");
        v.lussen.push_back(std::move(rij));
    }
    vlakken.push_back(std::move(v));
}

void Schil::vlak(Lus l,std::vector<Lus> gaten) {
    if(l.empty()) weiger("ontbrekende buitenlus");
    V3 c=l.front()(0),som{},vorig{};
    for(auto& r:l) for(int i=1;i<=16;++i) {
        auto p=r(i/16.)-c;
        som=som+kruis(vorig,p);
        vorig=p;
    }
    if(!(norm(som)>0)) weiger("ontaard plat vlak");
    trim({"plane",c,eenheid(som)},true,std::move(l),std::move(gaten));
}

void Schil::trim(Drager d,bool positief,Lus l,std::vector<Lus> gaten) {
    if(d.type=="spline") weiger("trim vereist analytische drager");
    if(d.type=="plane" && norm(d.as)==0) return vlak(std::move(l),std::move(gaten));
    gaten.insert(gaten.begin(),std::move(l));
    voeg({deel,d,positief,{},{}},std::move(gaten));
}

void Schil::stuk(Veld f,Drager d,bool keer) {
    if(keer) f=[f](double u,double v){return f(1-u,v);};
    Lus l={[f](double t){return f(t,0);},[f](double t){return f(1,t);},
           [f](double t){return f(1-t,1);},[f](double t){return f(0,1-t);}};
    V3 m=f(.5,.5);
    V3 n=kruis(f(.5001,.5)-f(.4999,.5),f(.5,.5001)-f(.5,.4999));
    if(!(norm(n)>0)) weiger("singulier oppervlak bij "+plaats(m));
    if(d.type=="plane") {d.c=m;d.as=eenheid(n);}
    bool pos=d.type=="plane" || d.type=="spline" || dot(n,normaal(d,m))>0;
    voeg({deel,d,pos,{},f},{l});
}

void Schil::vrij(Veld f,std::vector<Lus> lussen,std::vector<std::vector<std::function<V2(double)>>> uv) {
    if(lussen.empty() || lussen.size()!=uv.size()) weiger("vrij vlak zonder passende lussen");
    for(size_t i=0;i<lussen.size();++i) if(lussen[i].size()!=uv[i].size()) weiger("vrij vlak: lus en parameterlus verschillen");
    Vlak v{deel,{},true,{},f};
    v.uv=std::move(uv);
    voeg(std::move(v),std::move(lussen));
}

void Schil::controle() const {
    if(vlakken.empty()) weiger("lege schil");
    std::vector<int> heen(ribben.size()),terug(ribben.size());
    for(const auto& v:vlakken) for(const auto& l:v.lussen) for(int k:l)
        ++(k>0?heen:terug).at(std::abs(k)-1);
    for(size_t i=0;i<ribben.size();++i) if(heen[i]!=1 || terug[i]!=1) {
        auto& e=ribben[i];
        weiger("ribbe "+plaats(punten[e.a])+" naar "+plaats(punten[e.b])+" heeft "+
               std::to_string(heen[i])+" heen en "+std::to_string(terug[i])+" terug");
    }
}

void tuimel(Schil&,const Json&,const Json&);
void veelvlak_tuimel(Schil&,const Json&,const Json&);
void krom_tuimel(Schil&,const Json&,const Json&);
bool tuimel_lokaal(const Json&,const Json&);
void ring_tuimel(Schil&,const Json&,const Json&);
void ring_tuimel_bewerking(Schil&,const Json&);
bool veelvlak_scheef(const Json&);
void veelvlak_bewerking(Schil&,const Json&);

Schil veeg(const Json& o) {
    Recept r;
    r.gereedschap=o.veld("gereedschap");
    r.werkstuk=o.veld("werkstuk");
    auto bw=o.veld("beweging"),op=o.veld("bewerking");
    if(!r.gereedschap || !bw) weiger("gereedschap en beweging nodig");
    Schil s;
    if(is_soort(*r.gereedschap,"profiel")) {
        draadveeg(s,o);
        s.controle();
        return s;
    }
    if(r.werkstuk && is_soort(*r.werkstuk,"veeg")) {
        auto& w=*r.werkstuk;
        if(op && is_soort(*bw,"draaiingen") && is_soort(*r.gereedschap,"torus") && w.size()==3 &&
           is_soort(w[1],"torus") && is_soort(w[2],"draaiingen")) {
            ring_tuimel_bewerking(s,o);
            s.controle();
            return s;
        }
        if(ster(s,o)) {
            s.controle();
            return s;
        }
        weiger("snijkrommen van twee onafhankelijke omhullenden bij "+(op?op->s:"verschil"));
    }
    if(is_soort(*r.gereedschap,"schijf") && r.werkstuk && op && op->s=="unie") {
        verenig(s,o);
        s.controle();
        return s;
    }
    if(is_soort(*bw,"draaiingen")) {
        if(is_soort(*r.gereedschap,"worm") && r.werkstuk && op && op->s=="verschil") {
            worm(s,o);
            s.controle();
            return s;
        }
        if(is_soort(*r.gereedschap,"draai") && r.werkstuk && op && op->s=="verschil") {
            if(veelvlak_scheef(o)) veelvlak_bewerking(s,o);
            else kruisend(s,o);
            s.controle();
            return s;
        }
        if(is_soort(*r.gereedschap,"worm") && !r.werkstuk) {
            krom_tuimel(s,*r.gereedschap,*bw);
            s.controle();
            return s;
        }
        if(is_soort(*r.gereedschap,"worm")) weiger("worm: werkstuk alleen met verschil");
        if(is_soort(*r.gereedschap,"doos") && !r.werkstuk) {
            veelvlak_tuimel(s,*r.gereedschap,*bw);
            s.controle();
            return s;
        }
        if(r.werkstuk) weiger("werkstuk bij twee gekoppelde draaiingen");
        if(is_soort(*r.gereedschap,"torus") && !tuimel_lokaal(*r.gereedschap,*bw)) {
            ring_tuimel(s,*r.gereedschap,*bw);
            s.controle();
            return s;
        }
        tuimel(s,*r.gereedschap,*bw);
        s.controle();
        return s;
    }
    if(op && op->s!="verschil") weiger("booleaanse bewerking op veeg: "+op->s);
    if(is_soort(*bw,"vlakpad")) {
        vlakpad(s,o);
        s.controle();
        return s;
    }
    if(is_soort(*bw,"gelijktijdig") || is_soort(*bw,"pad") || is_soort(*bw,"bezier_raaklijn") ||
       (is_soort(*bw,"draai") && is_soort(*r.gereedschap,"bol") && r.werkstuk && is_soort(*r.werkstuk,"doos"))) {
        langs_pad(s,o);
        s.controle();
        return s;
    }
    r.beweging=lees_beweging(*bw);
    switch(r.beweging.soort) {
    case Beweging::schuif:
        schuif(s,r);
        break;
    case Beweging::draai:
        draai(s,r);
        break;
    case Beweging::schroef:
        schroef(s,r);
        break;
    }
    s.controle();
    return s;
}
}
