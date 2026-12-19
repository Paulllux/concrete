// Plaatwerk: schetsextrusies en zettingen lezen, naden koppelen en tot één lichaam verenigen.
#include "plaatwerk.h"
#include <cmath>
#include "wis.h"

namespace wkern::plaatwerk {
namespace {
using namespace bew;
using parameters::W;

void eis(bool ok,const std::string& wat) {
    if (!ok) throw NietOndersteund("plaatwerk: "+wat);
}

// Een decimaal getal uit het recept, exact als breuk.
R getal(const W& w) {
    eis(w.soort=='#',"getal verwacht");
    std::string s=w.s;
    const auto e=s.find_first_of("eE");
    long long macht=e==std::string::npos?0:std::stoll(s.substr(e+1));
    if (e!=std::string::npos) s.resize(e);
    if (const auto punt=s.find('.'); punt!=std::string::npos) {
        macht-=static_cast<long long>(s.size()-punt-1);
        s.erase(punt,1);
    }
    eis(macht>-40 && macht<40,"getal buiten bereik");
    if (macht>=0) return R(Q(Z::lees(s+std::string(std::size_t(macht),'0'))));
    return R(Q(Z::lees(s),Z::lees("1"+std::string(std::size_t(-macht),'0'))));
}
const std::vector<W>& lijst(const W& w,std::size_t n=0) {
    eis(w.soort=='[' && (!n || w.a.size()==n),"lijst verwacht");
    return w.a;
}
const W& veld(const W& w,const char* naam) {
    const W* v=w.veld(naam);
    eis(v!=nullptr,std::string("veld ")+naam+" ontbreekt");
    return *v;
}
P vector3(const W& w) {
    auto& a=lijst(w,3);
    return {getal(a[0]),getal(a[1]),getal(a[2])};
}
P richting(const W& w) {
    P d=vector3(w);
    eis(d!=P{},"richting nul");
    return een(d);
}
P punt(const W& w) {
    if (w.soort=='[') return vector3(w);
    eis(w.soort=='{',"punt verwacht");
    P p=vector3(veld(w,"p"));
    if (auto* l=w.veld("langs"))
        for (auto& stap:lijst(*l)) {
            auto& s=lijst(stap,2);
            p=p+richting(s[1])*getal(s[0]);
        }
    return p;
}
double ben3(const P& p,int j) { return ben(p[j]); }

// Begin van een schetsrand. Positieve straal linksom, negatieve rechtsom.
struct Knoop { R x,y,r=0; bool naad=false; };
using Schets=std::vector<Knoop>;
struct Opening { R x,y,r,slag=0; };

// De naad als vier hoekpunten in mm, om de tegenhanger te vinden.
using Naad=std::array<std::array<double,3>,4>;

// Een gat ligt binnen de buitenomtrek en raakt geen ander gat. De omtrek wordt hier
// alleen als veelhoek van de knopen getoetst, met een marge voor de bogen.
void toets_gaten(const Schets& s,const std::vector<Opening>& gaten) {
    std::vector<std::array<double,2>> v;
    for (auto& k:s) v.push_back({ben(k.x),ben(k.y)});
    auto binnen=[&](double x,double y) {
        bool in=false;
        for (std::size_t i=0,j=v.size()-1;i<v.size();j=i++)
            if ((v[i][1]>y)!=(v[j][1]>y) &&
                x<(v[j][0]-v[i][0])*(y-v[i][1])/(v[j][1]-v[i][1])+v[i][0]) in=!in;
        return in;
    };
    for (auto& g:gaten) {
        eis(g.r>0 && g.slag>=0,"ongeldig gat");
        const double x=ben(g.x),y=ben(g.y),r=ben(g.r),l=ben(g.slag);
        for (int i=0;i<64;++i) {
            const double t=2*3.141592653589793*i/64;
            eis(binnen(x+1.05*r*wis::cos(t),y+1.05*r*wis::sin(t)+(wis::sin(t)>0?l:0)),
                "gat buiten de schets");
        }
        for (auto& h:gaten) {
            if (&h==&g) break;
            R dx=g.x-h.x,dy=std::max({R(0),g.y-h.y-h.slag,h.y-g.y-g.slag});
            eis(dx*dx+dy*dy>(g.r+h.r)*(g.r+h.r),"gaten overlappen");
        }
    }
}

struct Bouwer {
    Model m;
    std::vector<Naad> naden;
    std::vector<P> knopen;

    // Een punt dat langs twee wegen berekend wordt (bv. het einde van een zetting en het begin
    // van de volgende flens) krijgt overal dezelfde waarde, zodat de stukken ribben delen.
    P vast(const P& p) {
        for (auto& q:knopen) {
            bool zelfde=true;
            for (int k=0;k<3 && zelfde;++k)
                zelfde=std::abs(ben(p[k])-ben(q[k]))<=1e-9*(1+std::abs(ben(p[k])));
            if (zelfde) return q;
        }
        knopen.push_back(p);
        return p;
    }

    void extrusie(P o,P u,P v,R dikte,const Schets& buiten,const std::vector<Opening>& gaten) {
        eis(dikte>0,"diepte moet positief zijn");
        eis(buiten.size()>=2,"te korte schets");
        toets_gaten(buiten,gaten);
        const P n=kruis(u,v),h=n*dikte;
        R opp,omtrek;
        std::vector<bew::Lus> laag,hoog;
        auto lus=[&](const Schets& s,bool omtrek_telt) {
            bew::Lus a,b;
            auto plek=[&](R x,R y){return vast(o+u*x+v*y);};
            for (std::size_t j=0;j<s.size();++j) {
                const auto& p=s[j];
                const auto& q=s[(j+1)%s.size()];
                const R x=q.x-p.x,y=q.y-p.y,d=wortel(x*x+y*y);
                const P A=plek(p.x,p.y),B=plek(q.x,q.y);
                eis(d>0,"samenvallende knopen");
                opp=opp+(p.x*q.y-q.x*p.y)/2;
                if (p.r==0) {
                    a.emplace_back(A);
                    b.emplace_back(vast(A+h));
                    if (p.naad) {
                        eis(omtrek_telt,"naad in een gat");
                        Naad z;
                        const P hoeken[4]={A,B,vast(B+h),vast(A+h)};
                        for (int i=0;i<4;++i) for (int k=0;k<3;++k) z[i][k]=ben3(hoeken[i],k);
                        naden.push_back(z);
                    } else {
                        omtrek=omtrek+d;
                        m.vlak({A,B,vast(B+h),vast(A+h)});
                    }
                } else {
                    eis(!p.naad,"naad op een boog");
                    // Cirkelkap aan de linker- of rechterkant van de koorde, korter dan pi.
                    const R r=abs(p.r),z=wortel(r*r-d*d/4),k=teken(p.r);
                    eis(z>0,"boog van een halve cirkel of meer");
                    const R hoek=2*atan(d/(2*z));
                    const P c=plek((p.x+q.x)/2-k*y*z/d,(p.y+q.y)/2+k*x*z/d);
                    opp=opp+k*(hoek*r*r-d*z)/2;
                    omtrek=omtrek+r*hoek;
                    const P Ah=vast(A+h),Bh=vast(B+h),ch=vast(c+h);
                    a.push_back(boog(A,c));
                    b.push_back(boog(Ah,ch));
                    m.cilinder({boog(A,c),B,boog(Bh,ch),Ah},c,n,r);
                }
            }
            laag.push_back(keer(std::move(a)));
            hoog.push_back(std::move(b));
        };
        lus(buiten,true);
        eis(opp>0,"schets loopt niet linksom");
        for (auto& g:gaten) {
            const auto x=g.x,y=g.y,r=g.r,t=y+g.slag;
            Schets s{{x,y-r,-r}};
            if (t>y) s.push_back({x-r,y});
            s.push_back({x-r,t,-r});
            s.push_back({x,t+r,-r});
            if (t>y) s.push_back({x+r,t});
            s.push_back({x+r,y,-r});
            lus(s,false);
        }
        eis(opp>0,"gaten groter dan de schets");
        auto sluit=[&](std::vector<bew::Lus>& l){
            bew::Lus voor=std::move(l.front());
            l.erase(l.begin());
            m.vlak(std::move(voor),std::move(l));
        };
        sluit(laag);
        sluit(hoog);
        m.opp=m.opp+2*opp+dikte*omtrek;
        m.inhoud=m.inhoud+dikte*opp;
    }

    // Elke naad heeft precies één tegenhanger met dezelfde hoekpunten.
    void toets_naden() const {
        auto zelfde=[](const std::array<double,3>& a,const std::array<double,3>& b) {
            for (int k=0;k<3;++k) if (std::abs(a[k]-b[k])>1e-7*(1+std::abs(a[k]))) return false;
            return true;
        };
        auto past=[&](const Naad& a,const Naad& b) {
            for (auto& p:a) {
                bool gevonden=false;
                for (auto& q:b) gevonden=gevonden || zelfde(p,q);
                if (!gevonden) return false;
            }
            return true;
        };
        for (std::size_t i=0;i<naden.size();++i) {
            int n=0;
            for (std::size_t j=0;j<naden.size();++j)
                if (j!=i && past(naden[i],naden[j])) ++n;
            eis(n==1,"naad zonder precies één tegenhanger");
        }
    }
};

Schets schets(const W& w) {
    Schets s;
    for (auto& k:lijst(w)) {
        auto& a=lijst(k);
        if (!a.empty() && a[0].soort=='"') {
            eis(a[0].s=="naad" && a.size()==3,"onbekende knoop");
            s.push_back({getal(a[1]),getal(a[2]),0,true});
        } else {
            eis(a.size()==2 || a.size()==3,"knoop met twee of drie getallen verwacht");
            s.push_back({getal(a[0]),getal(a[1]),a.size()==3?getal(a[2]):R(0)});
        }
    }
    return s;
}
}

Model bouw(const W& opdracht) {
    eis(opdracht.soort=='{',"opdracht verwacht");
    const R t=getal(veld(opdracht,"dikte"));
    eis(t>0,"dikte moet positief zijn");
    Bouwer b;
    for (auto& stuk:lijst(veld(opdracht,"stukken"))) {
        eis(stuk.soort=='{',"stuk verwacht");
        const P o=punt(veld(stuk,"o")),u=richting(veld(stuk,"u")),v=richting(veld(stuk,"v"));
        eis(std::abs(ben(dot(u,v)))<1e-12,"u en v staan niet loodrecht");
        const R diepte=stuk.veld("diepte")?getal(*stuk.veld("diepte")):t;
        if (auto* z=stuk.veld("zet")) {
            eis(!stuk.veld("schets") && !stuk.veld("gaten"),"zetting met schets");
            const R r=getal(veld(*z,"straal")),buiten=r+t;
            auto& e=lijst(veld(*z,"eind"),2);
            const R a=getal(e[0]),c=getal(e[1]),l=wortel(a*a+c*c);
            eis(r>0 && c>0,"ongeldige zetting");
            b.extrusie(o,u,v,diepte,{{r,0,0,true},{buiten,0,buiten},
                       {a/l*buiten,c/l*buiten,0,true},{a/l*r,c/l*r,-r}},{});
            continue;
        }
        std::vector<Opening> gaten;
        if (auto* g=stuk.veld("gaten"))
            for (auto& w:lijst(*g)) {
                auto& a=lijst(w);
                eis(a.size()==3 || a.size()==4,"gat met drie of vier getallen verwacht");
                gaten.push_back({getal(a[0]),getal(a[1]),getal(a[2]),a.size()==4?getal(a[3]):R(0)});
            }
        b.extrusie(o,u,v,diepte,schets(veld(stuk,"schets")),gaten);
    }
    b.toets_naden();
    return std::move(b.m);
}
}
