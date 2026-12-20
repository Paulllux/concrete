// Project: veel elementen op hun plaats (zie project.h en docs/SNELHEID.md).
//
// Opbouw van bereken():
//   1. sleutels (in de volgorde van de elementen): soort + versie + alle ingevulde variabelen. Elementen met
//      dezelfde sleutel delen één vorm (instanties). Een vorm die al bestond, blijft; een nieuwe vorm erft waar
//      het kan de cache van de vorige vorm van hetzelfde element (alleen opnieuw rekenen wat veranderde).
//   2. de nieuwe vormen bouwen, verdeeld over de draden (elke taak schrijft alleen in haar eigen vorm).
//   3. per nieuw lichaam: net, massa, recept en omhullende doos, verdeeld over de draden.
//   4. per element de doos in wereldassen (gehele µm) en de boom van dozen (de ruimtelijke index).
// botsingen(): kandidaten uit de boom; per paar eerst de exacte dozen, dan de exacte kern (A met de doos van B,
// B met de doos van A, A met B zelf als B uit basisvormen bestaat). Gelijke paren (zelfde vormen, zelfde
// onderlinge ligging, bv. een rij gelijke kokers) worden één keer beslist.
#include "project.h"
#include "concrete_intern.h"
#include "../src/draden.h"
#include "../src/wis.h"
#include "../tools/parameters.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace concrete {
namespace {
namespace prm=wkern::parameters;
using W=prm::W;
using Klok=std::chrono::steady_clock;
using I64=long long;

double ms_sinds(Klok::time_point t0) { return std::chrono::duration<double,std::milli>(Klok::now()-t0).count(); }
void eis(bool ok,const std::string& reden) { if (!ok) throw Fout(reden); }

std::string getal(double x) {
    eis(std::isfinite(x),"maat is geen eindig getal");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}

// ---------------------------------------------------------------- het µm-rooster
// Invoer één keer op het rooster; daarna gehele µm.
I64 um_van(double mm) {
    eis(std::isfinite(mm) && std::abs(mm)<1e12,"maat is geen eindig getal");
    return I64(std::nearbyint(mm*1000));
}
// Ligt x (mm) precies op het rooster (zoals de kern het getal leest)? Dan de gehele µm. Het kortste decimale
// getal van x heeft dan hoogstens drie decimalen.
bool op_rooster(double x,I64& um) {
    if (!std::isfinite(x) || std::abs(x)>1e9) return false;
    const double y=std::nearbyint(x*1000);
    if (y/1000!=x) return false;
    um=I64(y);
    return true;
}
// Gehele µm als decimaal getal in mm (exact).
std::string mm_tekst(I64 um) {
    const bool min=um<0;
    const unsigned long long a=min?0ull-(unsigned long long)um:(unsigned long long)um;
    std::string u=std::to_string(a/1000);
    const unsigned r=unsigned(a%1000);
    if (r) {
        char b[8];
        std::snprintf(b,sizeof b,".%03u",r);
        std::string f=b;
        while (f.back()=='0') f.pop_back();
        u+=f;
    }
    return min?"-"+u:u;
}
std::string punt_tekst(const I64 p[3]) { return "["+mm_tekst(p[0])+","+mm_tekst(p[1])+","+mm_tekst(p[2])+"]"; }

// Doos in gehele µm (gesloten).
struct Doos64 {
    I64 lo[3]={0,0,0},hi[3]={0,0,0};
    bool leeg=true;
    void neem(const I64 p[3]) {
        for (int k=0;k<3;++k) {
            if (leeg || p[k]<lo[k]) lo[k]=p[k];
            if (leeg || p[k]>hi[k]) hi[k]=p[k];
        }
        leeg=false;
    }
    void neem(const Doos64& d) { if (!d.leeg) { neem(d.lo); neem(d.hi); } }
};
// Raken of overlappen (gesloten dozen).
bool raken(const Doos64& a,const Doos64& b) {
    for (int k=0;k<3;++k) if (a.hi[k]<b.lo[k] || b.hi[k]<a.lo[k]) return false;
    return true;
}
// Overlappen de binnenkanten (positieve inhoud van de doorsnede)?
bool binnen_overlap(const Doos64& a,const Doos64& b) {
    for (int k=0;k<3;++k) if (std::min(a.hi[k],b.hi[k])<=std::max(a.lo[k],b.lo[k])) return false;
    return true;
}

// ---------------------------------------------------------------- draaiingen
// Gehele matrix (kwartslagen en verwisselingen): x -> Q x.
struct Mat {
    int q[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    bool een() const {
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) if (q[i][j]!=(i==j?1:0)) return false;
        return true;
    }
    Mat t() const { Mat m; for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.q[i][j]=q[j][i]; return m; }
    void maal(const I64 p[3],I64 u[3]) const {
        for (int i=0;i<3;++i) u[i]=I64(q[i][0])*p[0]+I64(q[i][1])*p[1]+I64(q[i][2])*p[2];
    }
};
Mat maal(const Mat& a,const Mat& b) {
    Mat m;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.q[i][j]=a.q[i][0]*b.q[0][j]+a.q[i][1]*b.q[1][j]+a.q[i][2]*b.q[2][j];
    return m;
}
Doos64 beweeg(const Doos64& d,const Mat& m,const I64 t[3]) {
    Doos64 u;
    if (d.leeg) return u;
    for (int c=0;c<8;++c) {
        const I64 p[3]={(c&1)?d.hi[0]:d.lo[0],(c&2)?d.hi[1]:d.lo[1],(c&4)?d.hi[2]:d.lo[2]};
        I64 q[3];
        m.maal(p,q);
        for (int k=0;k<3;++k) q[k]+=t[k];
        u.neem(q);
    }
    return u;
}

// Een genormaliseerde draaiing om de oorsprong (as en hoek op hun raster, zoals Lichaam::gedraaid).
struct Draaiing {
    bool kwart=true;  // geen draaiing of een kwartslag om x, y of z: gehele matrix q
    Mat q;
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    std::string raam; // "" voor recht (kwart), anders de sleutel van het gedeelde assenstelsel
};
Draaiing draaiing_van(const Plaatsing& p) {
    Draaiing d;
    eis(std::isfinite(p.graden),"draaiing: hoek is geen eindig getal");
    double g=std::fmod(p.graden,360.);
    if (g<0) g+=360;
    g=std::nearbyint(g*1e9)/1e9;
    if (g>=360) g-=360;
    if (g==0) return d;
    const double m=std::max({std::abs(p.as.x),std::abs(p.as.y),std::abs(p.as.z)});
    eis(m>0 && std::isfinite(m),"draaiing: as nul");
    auto rr=[&](double x) { const double y=std::nearbyint(x/m*1e12)/1e12; return y==0?0.:y; };
    P a{rr(p.as.x),rr(p.as.y),rr(p.as.z)};
    // Eén vorm per draaiing: de eerste component van de as positief.
    const double eerste=a.x!=0?a.x:a.y!=0?a.y:a.z;
    if (eerste<0) { a={-a.x==0?0.:-a.x,-a.y==0?0.:-a.y,-a.z==0?0.:-a.z}; g=360-g; }
    const int nul=(a.x==0)+(a.y==0)+(a.z==0);
    if (nul==2 && (g==90 || g==180 || g==270)) {
        const int k=a.x!=0?0:a.y!=0?1:2;
        const int c=g==180?-1:0,s=g==90?1:g==270?-1:0;
        const int i=(k+1)%3,j=(k+2)%3;
        Mat q;
        q.q[i][i]=c; q.q[i][j]=-s; q.q[j][i]=s; q.q[j][j]=c;
        d.q=q;
        for (int x=0;x<3;++x) for (int y=0;y<3;++y) d.r[x][y]=q.q[x][y];
        return d;
    }
    d.kwart=false;
    const double l=std::sqrt(a.x*a.x+a.y*a.y+a.z*a.z);
    const double u[3]={a.x/l,a.y/l,a.z/l};
    const double h=g*wkern::pi_d/180,c=wkern::wis::cos(h),s=wkern::wis::sin(h);
    for (int x=0;x<3;++x) for (int y=0;y<3;++y) {
        const double kruis=x==y?0.:((x==0&&y==1)?-u[2]:(x==1&&y==0)?u[2]:(x==0&&y==2)?u[1]:(x==2&&y==0)?-u[1]:
                                     (x==1&&y==2)?-u[0]:u[0]);
        d.r[x][y]=(x==y?c:0.)+s*kruis+(1-c)*u[x]*u[y];
    }
    d.raam="as "+getal(a.x)+" "+getal(a.y)+" "+getal(a.z)+" hoek "+getal(g);
    return d;
}

// ---------------------------------------------------------------- recepten lezen
W lees_w(const std::string& t) { prm::Lezer l{t}; return l.waarde(); }
std::string tekst(const W& w) { std::string u; prm::schrijf(w,u); return u; }
bool getal_um(const W& w,I64& um) { return w.soort=='#' && op_rooster(std::strtod(w.s.c_str(),nullptr),um); }
bool punt_um(const W& w,I64 p[3]) {
    return w.soort=='[' && w.a.size()==3 && getal_um(w.a[0],p[0]) && getal_um(w.a[1],p[1]) && getal_um(w.a[2],p[2]);
}
// As van een cilinder of kegel langs een assenrichting: index en zin.
bool as_langs(const W& w,int& k,int& zin) {
    if (w.soort=='"') {
        if (w.s.size()!=1 || w.s[0]<'x' || w.s[0]>'z') return false;
        k=w.s[0]-'x'; zin=1;
        return true;
    }
    if (w.soort!='[' || w.a.size()!=3) return false;
    int n=0;
    for (int i=0;i<3;++i) {
        if (w.a[i].soort!='#') return false;
        const double x=std::strtod(w.a[i].s.c_str(),nullptr);
        if (x!=0) { k=i; zin=x>0?1:-1; ++n; }
    }
    return n==1;
}
// Exacte omhullende doos van een vorm in gehele µm, of false.
bool vormdoos(const W& v,Doos64& d) {
    if (v.soort!='[' || v.a.empty() || v.a[0].soort!='"') return false;
    const std::string& s=v.a[0].s;
    I64 p[3],m[3],r=0,r2=0,h=0;
    if (s=="box" && v.a.size()==3 && punt_um(v.a[1],p) && punt_um(v.a[2],m)) {
        const I64 q[3]={p[0]+m[0],p[1]+m[1],p[2]+m[2]};
        d.neem(p); d.neem(q);
        return true;
    }
    int k=0,zin=1;
    if (s=="cyl" && v.a.size()==5 && punt_um(v.a[1],p) && getal_um(v.a[2],r) && getal_um(v.a[3],h) && as_langs(v.a[4],k,zin)) {
        r2=r;
    } else if (s=="kegel" && v.a.size()==6 && punt_um(v.a[1],p) && getal_um(v.a[2],r) && getal_um(v.a[3],r2) &&
               getal_um(v.a[4],h) && as_langs(v.a[5],k,zin)) {
    } else if (s=="bol" && v.a.size()==3 && punt_um(v.a[1],p) && getal_um(v.a[2],r)) {
        const I64 lo[3]={p[0]-r,p[1]-r,p[2]-r},hi[3]={p[0]+r,p[1]+r,p[2]+r};
        d.neem(lo); d.neem(hi);
        return true;
    } else if (s=="draai" && v.a.size()==6) {
        // Alleen een verschuiving (hoek 0): de vorm verschoven.
        I64 t[3];
        if (v.a[3].soort!='#' || std::strtod(v.a[3].s.c_str(),nullptr)!=0 || !punt_um(v.a[5],t)) return false;
        Doos64 b;
        if (!vormdoos(v.a[1],b)) return false;
        const Mat een;
        d.neem(beweeg(b,een,t));
        return true;
    } else return false;
    const I64 R=std::max(r,r2);
    I64 lo[3],hi[3];
    for (int i=0;i<3;++i) { lo[i]=p[i]-R; hi[i]=p[i]+R; }
    lo[k]=std::min(p[k],p[k]+zin*h); hi[k]=std::max(p[k],p[k]+zin*h);
    d.neem(lo); d.neem(hi);
    return true;
}
bool is_vorm(const W& v) {
    return v.soort=='[' && !v.a.empty() && v.a[0].soort=='"' && v.a[0].s!="randen" && v.a[0].s!="vlakken";
}

// ---------------------------------------------------------------- vormen en elementen
struct Vorm {
    std::uint64_t id=0;
    std::string sleutel;
    int soort=-1;
    std::uint64_t soort_versie=0;
    Model model;
    std::string fout;
    Lichaam lichaam;
    std::shared_ptr<const Weergave> net;
    Massa massa;
    Model::Meting meting;
    // Het opgeloste recept: per bewerking de JSON, en of het lichaam uit basisvorm min/snij vormen bestaat.
    std::vector<W> ops;
    std::string ops_tekst;
    bool rijgbaar=false;
    // Ruwe vorm en zones: is het recept een basisvorm met min- en snijvormen (ruw) gevolgd door afschuiningen en
    // afrondingen, dan verandert een randbewerking het lichaam alleen binnen een zone rond haar ribben (de doos van
    // de ribbe, ruim vergroot met twee keer de maat). Buiten de zones is het lichaam de ruwe vorm. Dus:
    //   kern = ruw - zones ligt binnen het lichaam, omhulsel = ruw + zones bevat het.
    bool ruw_ok=false;
    std::vector<W> ruw;
    std::vector<Doos64> zones;
    Doos64 doos;        // omhullend in het eigen assenstelsel (bevat het lichaam zeker)
    bool doos_exact=false;
};

struct SoortData {
    std::string naam;
    Model model;
    std::uint64_t versie=0;
};

struct ElementData {
    std::string naam;
    int soort=-1;
    std::vector<std::pair<std::string,double>> eigen; // eigen waarden, in volgorde van zetten
    Plaatsing plaats;
    std::shared_ptr<Vorm> vorm;
    // Afgeleid bij bereken().
    Draaiing draai;
    I64 t[3]={0,0,0};   // x_raam = draai.q x + t (recht) of x + t (gedeeld schuin assenstelsel), gehele µm
    Doos64 wereld;      // omhullend in wereldassen, gehele µm
    bool wereld_exact=false;
};

// Omhullende doos uit de algemene B-rep (filter, niet exact): de polen van de ribben (een vlak vlak ligt binnen
// zijn rand) en van de gekromde lappen (een rationale B-spline met positieve gewichten ligt binnen het omhulsel
// van zijn polen), naar buiten afgerond op het µm-rooster met één µm extra voor de omzetting.
bool doos_uit_schil(const Toestand& t,Doos64& d) {
    const auto& g=schil_van(t);
    double lo[3],hi[3];
    for (int k=0;k<3;++k) { lo[k]=std::numeric_limits<double>::infinity(); hi[k]=-lo[k]; }
    auto neem=[&](const wkern::nurbs::P& p) {
        const double c[3]={p.x,p.y,p.z};
        for (int k=0;k<3;++k) { lo[k]=std::min(lo[k],c[k]); hi[k]=std::max(hi[k],c[k]); }
    };
    for (auto& r:g.ribben) {
        for (double w:r.kromme.w) if (!(w>0)) return false;
        for (auto& p:r.kromme.p) neem(p);
    }
    for (auto& v:g.velden) if (v.lap.gu) {
        for (auto& rij:v.lap.w) for (double w:rij) if (!(w>0)) return false;
        for (auto& rij:v.lap.p) for (auto& p:rij) neem(p);
    }
    for (int k=0;k<3;++k) {
        if (!(std::isfinite(lo[k]) && std::isfinite(hi[k]))) return false;
        d.lo[k]=I64(std::floor(lo[k]*1000))-1;
        d.hi[k]=I64(std::ceil(hi[k]*1000))+1;
    }
    d.leeg=false;
    return true;
}

// Het opgeloste recept lezen: bewerkingen, rijgbaar, en de exacte doos als die uit het recept volgt.
void lees_recept(Vorm& v) {
    const W r=lees_w(v.model.recept());
    const W* ops=r.veld("ops");
    eis(ops && ops->soort=='[',"recept zonder bewerkingen");
    v.ops=ops->a;
    v.ops_tekst.clear();
    for (std::size_t i=0;i<v.ops.size();++i) v.ops_tekst+=(i?",":"")+tekst(v.ops[i]);
    v.rijgbaar=!v.ops.empty();
    Doos64 d;
    bool exact=!v.ops.empty();
    for (std::size_t i=0;i<v.ops.size();++i) {
        const W& op=v.ops[i];
        const std::string s=op.soort=='[' && !op.a.empty()?op.a[0].s:"";
        const bool vorm=op.a.size()==2 && is_vorm(op.a[1]);
        if (!(vorm && ((i==0 && s=="basis") || (i>0 && (s=="min" || s=="snij"))))) v.rijgbaar=false;
        // De doos: basis en plus voegen toe; min, snij, afschuin, afrond en schil blijven erbinnen (een afschuining
        // of afronding van een holle ribbe vult tussen de twee buurvlakken, binnen hun omhulsel). Al het andere
        // (lossing, verplaatsen, offset, verdikken ...) kan groeien: dan geen exacte doos.
        if (s=="basis" || s=="plus") {
            Doos64 b;
            if (!vorm || !vormdoos(op.a[1],b)) { exact=false; continue; }
            d.neem(b);
        } else if (s=="min" || s=="snij" || s=="afschuin" || s=="afrond" || s=="schil") {
        } else exact=false;
    }
    v.doos_exact=exact && !d.leeg;
    if (v.doos_exact) v.doos=d;
    // Ruwe vorm en zones.
    v.ruw.clear();
    v.zones.clear();
    v.ruw_ok=!v.ops.empty();
    bool rand=false;
    for (std::size_t i=0;i<v.ops.size() && v.ruw_ok;++i) {
        const W& op=v.ops[i];
        const std::string s=op.soort=='[' && !op.a.empty()?op.a[0].s:"";
        const bool vorm=op.a.size()==2 && is_vorm(op.a[1]);
        if (!rand && vorm && ((i==0 && s=="basis") || (i>0 && (s=="min" || s=="snij")))) { v.ruw.push_back(op); continue; }
        if ((s!="afschuin" && s!="afrond") || op.a.size()!=3 || op.a[1].soort!='{') { v.ruw_ok=false; break; }
        rand=true;
        // De maat: een getal, of de grootste van twee afstanden.
        double maat=-1;
        if (op.a[2].soort=='#') maat=std::strtod(op.a[2].s.c_str(),nullptr);
        else if (const W* af=op.a[2].veld("afstanden"); af && op.a[2].veld("hoek")==nullptr && af->soort=='[' && af->a.size()==2 &&
                 af->a[0].soort=='#' && af->a[1].soort=='#')
            maat=std::max(std::strtod(af->a[0].s.c_str(),nullptr),std::strtod(af->a[1].s.c_str(),nullptr));
        const W* lijst=op.a[1].veld("lijst");
        if (!(maat>0 && std::isfinite(maat)) || !lijst || lijst->soort!='[' || lijst->a.empty()) { v.ruw_ok=false; break; }
        const double marge=std::ceil(2*maat*1000);
        for (const W& paar:lijst->a) {
            if (paar.soort!='[' || paar.a.size()!=2) { v.ruw_ok=false; break; }
            double lo[3],hi[3];
            bool goed=true;
            for (int k=0;k<3;++k) {
                double x[2];
                for (int j=0;j<2;++j) {
                    const W& q=paar.a[std::size_t(j)];
                    if (q.soort!='[' || q.a.size()!=3 || q.a[std::size_t(k)].soort!='#') { goed=false; x[j]=0; continue; }
                    x[j]=std::strtod(q.a[std::size_t(k)].s.c_str(),nullptr);
                }
                lo[k]=std::min(x[0],x[1]); hi[k]=std::max(x[0],x[1]);
            }
            if (!goed) { v.ruw_ok=false; break; }
            Doos64 z;
            I64 zl[3],zh[3];
            for (int k=0;k<3;++k) { zl[k]=I64(std::floor(lo[k]*1000-marge))-1; zh[k]=I64(std::ceil(hi[k]*1000+marge))+1; }
            z.neem(zl); z.neem(zh);
            v.zones.push_back(z);
        }
    }
    if (!v.ruw_ok) { v.ruw.clear(); v.zones.clear(); }
}

// ---------------------------------------------------------------- de boom van dozen
struct Boom {
    struct Knoop { Doos64 doos; int links=-1,rechts=-1,eerste=0,aantal=0; };
    std::vector<Knoop> knopen;
    std::vector<int> volgorde; // elementnummers in de bladeren
    const std::vector<Doos64>* dozen=nullptr;

    int bouw(int a,int b) {
        Knoop k;
        for (int i=a;i<b;++i) k.doos.neem((*dozen)[volgorde[i]]);
        const int id=int(knopen.size());
        knopen.push_back(k);
        if (b-a<=4) { knopen[id].eerste=a; knopen[id].aantal=b-a; return id; }
        // Splits op het midden langs de langste as (stabiel gesorteerd: dezelfde boom op elk platform).
        int as=0;
        I64 lang=-1;
        for (int j=0;j<3;++j) if (k.doos.hi[j]-k.doos.lo[j]>lang) { lang=k.doos.hi[j]-k.doos.lo[j]; as=j; }
        std::stable_sort(volgorde.begin()+a,volgorde.begin()+b,[&](int x,int y) {
            const auto& p=(*dozen)[x];
            const auto& q=(*dozen)[y];
            return p.lo[as]+p.hi[as]<q.lo[as]+q.hi[as];
        });
        const int m=(a+b)/2;
        const int l=bouw(a,m),r=bouw(m,b);
        knopen[id].links=l;
        knopen[id].rechts=r;
        return id;
    }
    void maak(const std::vector<Doos64>& d,const std::vector<char>& mee) {
        dozen=&d;
        knopen.clear();
        volgorde.clear();
        for (int i=0;i<int(d.size());++i) if (mee[i]) volgorde.push_back(i);
        if (!volgorde.empty()) bouw(0,int(volgorde.size()));
    }
    template<class F> void zoek(const Doos64& q,F f,long long& toetsen) const {
        if (knopen.empty()) return;
        std::vector<int> stapel{0};
        while (!stapel.empty()) {
            const Knoop& k=knopen[stapel.back()];
            stapel.pop_back();
            ++toetsen;
            if (!raken(k.doos,q)) continue;
            if (k.links<0) {
                for (int i=0;i<k.aantal;++i) {
                    const int e=volgorde[k.eerste+i];
                    ++toetsen;
                    if (raken((*dozen)[e],q)) f(e);
                }
            } else { stapel.push_back(k.rechts); stapel.push_back(k.links); }
        }
    }
};

} // namespace

struct Project::Binnen {
    Instelling inst;
    std::vector<SoortData> soorten;
    std::map<std::string,int> soort_index;
    std::vector<ElementData> elementen;
    std::map<std::string,int> element_index;
    mutable bool vuil=true;
    mutable std::map<std::string,std::shared_ptr<Vorm>> vormen;
    mutable std::uint64_t volgende_id=1;
    mutable Meting meting;
    mutable std::vector<Doos64> wereld; // per element (kopie voor de boom)
    mutable std::vector<char> in_boom;
    mutable Boom boom;
    // Oordelen van vorige botsingen(), per paar vormen en onderlinge ligging (vormnummers worden nooit hergebruikt).
    mutable std::map<std::string,std::pair<Oordeel,std::string>> oordelen;

    int soort_nr(const std::string& n) const {
        auto it=soort_index.find(n);
        eis(it!=soort_index.end(),"onbekende soort "+n);
        return it->second;
    }
    int element_nr(const std::string& n) const {
        auto it=element_index.find(n);
        eis(it!=element_index.end(),"onbekend element "+n);
        return it->second;
    }
    const ElementData& el(int i) const {
        eis(i>=0 && i<int(elementen.size()),"onbekend element "+std::to_string(i));
        return elementen[std::size_t(i)];
    }
    // De ingevulde variabelen van een element (soort met eigen waarden).
    std::vector<std::pair<std::string,double>> waarden(const ElementData& e) const {
        auto v=soorten[std::size_t(e.soort)].model.variabelen();
        for (auto& [n,x]:e.eigen) for (auto& [m,y]:v) if (m==n) y=x;
        return v;
    }
    std::string sleutel(const ElementData& e) const {
        const auto& s=soorten[std::size_t(e.soort)];
        std::string k=inst.instanties?"":"#"+e.naam+"|";
        k+=std::to_string(e.soort)+"/"+std::to_string(s.versie)+":";
        for (auto& [n,x]:waarden(e)) k+=n+"="+getal(x)+";";
        return k;
    }
    void controleer(int soort,const std::string& var,double x) const {
        const Model& m=soorten[std::size_t(soort)].model;
        (void)m.variabele(var); // onbekend: Fout
        const auto [lo,hi]=m.bereik(var);
        eis(x>=lo && x<=hi,var+" = "+getal(x)+" buiten het bereik ["+getal(lo)+", "+getal(hi)+"]");
    }
    void bereken() const;
    std::pair<Oordeel,std::string> vergelijk(const Vorm& A,const Vorm& B,const Mat& M,const I64 d[3],int& exact) const;
};

void Project::Binnen::bereken() const {
    if (!vuil) return;
    const auto t0=Klok::now();
    Meting m;
    m.draden=wkern::draden::aantal();
    m.elementen=int(elementen.size());
    // 1. Sleutels en vormen.
    auto& els=const_cast<std::vector<ElementData>&>(elementen);
    std::map<std::string,std::shared_ptr<Vorm>> nieuw;
    std::vector<std::shared_ptr<Vorm>> bouwen;
    std::set<const Vorm*> geclaimd;
    for (auto& e:els) {
        const std::string k=sleutel(e);
        if (auto it=nieuw.find(k);it!=nieuw.end()) { e.vorm=it->second; continue; }
        if (auto it=vormen.find(k);it!=vormen.end()) { nieuw[k]=it->second; e.vorm=it->second; continue; }
        auto v=std::make_shared<Vorm>();
        v->id=volgende_id++;
        v->sleutel=k;
        v->soort=e.soort;
        const auto& s=soorten[std::size_t(e.soort)];
        v->soort_versie=s.versie;
        const auto w=waarden(e);
        try {
            // De cache van de vorige vorm van dit element (één keer per ronde: twee modellen met dezelfde cache
            // rekenen anders na elkaar), anders een eigen lege cache.
            if (e.vorm && e.vorm->soort==e.soort && e.vorm->soort_versie==s.versie && !geclaimd.count(e.vorm.get())) {
                geclaimd.insert(e.vorm.get());
                v->model=e.vorm->model;
            } else v->model=s.model.apart();
            for (auto& [n,x]:w) if (v->model.variabele(n)!=x) v->model.zet_variabele(n,x);
        } catch (const std::exception& f) { v->fout=f.what(); }
        nieuw[k]=v;
        e.vorm=v;
        if (v->fout.empty()) bouwen.push_back(v);
    }
    vormen.swap(nieuw);
    m.vormen=int(vormen.size());
    m.gebouwd=int(bouwen.size());
    m.ms_sleutels=ms_sinds(t0);

    // 2. Bouwen (verdeeld over de draden; elke taak alleen haar eigen vorm).
    auto t1=Klok::now();
    wkern::draden::voor(bouwen.size(),[&](std::size_t i) {
        Vorm& v=*bouwen[i];
        try { v.lichaam=v.model.lichaam(); v.meting=v.model.meting(); }
        catch (const std::exception& f) { v.fout=f.what(); v.meting=v.model.meting(); }
    });
    m.ms_bouw=ms_sinds(t1);
    for (auto& v:bouwen) {
        const auto& x=v->meting;
        m.model.ms+=x.ms; m.model.gebouwd+=x.gebouwd; m.model.hergebruikt+=x.hergebruikt; m.model.benoemd+=x.benoemd;
        m.model.ms_bouw+=x.ms_bouw; m.model.ms_schil+=x.ms_schil; m.model.ms_net+=x.ms_net; m.model.ms_namen+=x.ms_namen;
    }

    // 3. Net, massa, recept en doos per lichaam. Twee vormen met hetzelfde lichaam (zelfde cache, zelfde opgelost
    // recept) worden één taak: een lichaam rekent nooit in twee draden tegelijk.
    t1=Klok::now();
    std::vector<Vorm*> eerste;
    std::vector<std::pair<Vorm*,Vorm*>> kopie;
    std::map<const Toestand*,Vorm*> gezien;
    for (auto& v:bouwen) {
        if (!v->fout.empty()) continue;
        const Toestand* t=v->lichaam.toestand().get();
        if (auto it=gezien.find(t);it!=gezien.end()) { kopie.push_back({v.get(),it->second}); continue; }
        gezien[t]=v.get();
        eerste.push_back(v.get());
    }
    const double koorde=inst.koorde;
    wkern::draden::voor(eerste.size(),[&](std::size_t i) {
        Vorm& v=*eerste[i];
        try {
            v.lichaam.weergave(koorde);
            v.net=v.lichaam.toestand()->weergave;
            v.massa=v.lichaam.massa();
            lees_recept(v);
            if (!v.doos_exact) {
                Doos64 d;
                if (!doos_uit_schil(*v.lichaam.toestand(),d)) throw Fout("geen omhullende doos (gewicht niet positief)");
                v.doos=d;
            }
        } catch (const std::exception& f) { v.fout=f.what(); }
    });
    for (auto& [v,bron]:kopie) {
        v->fout=bron->fout; v->net=bron->net; v->massa=bron->massa; v->ops=bron->ops; v->ops_tekst=bron->ops_tekst;
        v->rijgbaar=bron->rijgbaar; v->doos=bron->doos; v->doos_exact=bron->doos_exact;
        v->ruw_ok=bron->ruw_ok; v->ruw=bron->ruw; v->zones=bron->zones;
    }
    m.ms_net=ms_sinds(t1);

    // 4. Plaatsing, dozen in wereldassen, de boom.
    t1=Klok::now();
    wereld.assign(els.size(),Doos64{});
    in_boom.assign(els.size(),0);
    for (std::size_t i=0;i<els.size();++i) {
        auto& e=els[i];
        e.draai=draaiing_van(e.plaats);
        const I64 v[3]={um_van(e.plaats.verschuiving.x),um_van(e.plaats.verschuiving.y),um_van(e.plaats.verschuiving.z)};
        e.wereld=Doos64{};
        e.wereld_exact=false;
        if (e.draai.kwart) e.draai.q.maal(v,e.t);
        else for (int k=0;k<3;++k) e.t[k]=v[k];
        if (!e.vorm || !e.vorm->fout.empty() || e.vorm->doos.leeg) continue;
        const Doos64& d=e.vorm->doos;
        if (e.draai.kwart) {
            e.wereld=beweeg(d,e.draai.q,e.t);
            e.wereld_exact=e.vorm->doos_exact;
        } else {
            // Schuin: de hoeken gedraaid (drijvende komma), naar buiten afgerond met één µm extra.
            double lo[3],hi[3];
            for (int k=0;k<3;++k) { lo[k]=std::numeric_limits<double>::infinity(); hi[k]=-lo[k]; }
            for (int c=0;c<8;++c) {
                const double p[3]={double((c&1)?d.hi[0]:d.lo[0])+double(e.t[0]),double((c&2)?d.hi[1]:d.lo[1])+double(e.t[1]),
                                   double((c&4)?d.hi[2]:d.lo[2])+double(e.t[2])};
                for (int k=0;k<3;++k) {
                    const double x=e.draai.r[k][0]*p[0]+e.draai.r[k][1]*p[1]+e.draai.r[k][2]*p[2];
                    lo[k]=std::min(lo[k],x); hi[k]=std::max(hi[k],x);
                }
            }
            for (int k=0;k<3;++k) { e.wereld.lo[k]=I64(std::floor(lo[k]))-1; e.wereld.hi[k]=I64(std::ceil(hi[k]))+1; }
            e.wereld.leeg=false;
        }
        wereld[i]=e.wereld;
        in_boom[i]=1;
    }
    m.ms_dozen=ms_sinds(t1);
    t1=Klok::now();
    boom.maak(wereld,in_boom);
    m.ms_index=ms_sinds(t1);
    m.ms=ms_sinds(t0);
    meting=m;
    vuil=false;
}

// Oordeel over A (eigen assenstelsel) en B, geplaatst in A met x -> M x + d (gehele µm).
std::pair<Project::Oordeel,std::string> Project::Binnen::vergelijk(const Vorm& A,const Vorm& B,const Mat& M,
                                                                     const I64 d[3],int& exact) const {
    std::string reden;
    auto noteer=[&](const char* wat,const std::exception& e) { if (reden.empty()) reden=std::string(wat)+": "+e.what(); };
    auto doos_op=[](const Doos64& b) {
        I64 maat[3];
        for (int k=0;k<3;++k) maat[k]=b.hi[k]-b.lo[k];
        return "[\"snij\",[\"box\","+punt_tekst(b.lo)+","+punt_tekst(maat)+"]]";
    };
    // A met de doos van B, en B met de doos van A: leeg = geen overlap (de doos bevat het lichaam). Na een
    // afschuining of afronding bouwt de exacte kern geen snede meer ("combinatie van vrije dragers"): dan meteen
    // de ruwe vormen met hun zones hieronder (kern en omhulsel), zonder een poging die toch geweigerd wordt.
    const bool zones=A.ruw_ok && B.ruw_ok && (!A.zones.empty() || !B.zones.empty());
    const Doos64 bb=beweeg(B.doos,M,d);
    if (!zones || A.zones.empty()) {
        try { ++exact; if (bouw_ops(A.ops_tekst+","+doos_op(bb)).leeg) return {Oordeel::los,""}; }
        catch (const std::exception& e) { noteer("A met de doos van B",e); }
    }
    const Mat Mt=M.t();
    I64 dt[3];
    Mt.maal(d,dt);
    for (int k=0;k<3;++k) dt[k]=-dt[k];
    const Doos64 ab=beweeg(A.doos,Mt,dt);
    if (!zones || B.zones.empty()) {
        try { ++exact; if (bouw_ops(B.ops_tekst+","+doos_op(ab)).leeg) return {Oordeel::los,""}; }
        catch (const std::exception& e) { noteer("B met de doos van A",e); }
    }
    if (!M.een()) {
        if (reden.empty()) reden="verschillend gedraaid (kwartslagen): alleen dozen vergeleken";
        return {Oordeel::onbeslist,reden};
    }
    // Hulpjes: een bewerking met een vorm van Y, verschoven over v; een doos als bewerking.
    auto verschoven=[](const std::string& soort,const W& vorm,const I64 v[3]) {
        return "[\""+soort+"\",[\"draai\","+tekst(vorm)+",[0,0,1],0,[0,0,0],"+punt_tekst(v)+"]]";
    };
    auto doos_bew=[](const std::string& soort,const Doos64& z,const I64 v[3]) {
        I64 lo[3],maat[3];
        for (int k=0;k<3;++k) { lo[k]=z.lo[k]+v[k]; maat[k]=z.hi[k]-z.lo[k]; }
        return "[\""+soort+"\",[\"box\","+punt_tekst(lo)+","+punt_tekst(maat)+"]]";
    };
    // De ruwe vorm van Y als doorsnede: snij met de basisvorm, dan de min- en snijvormen (A n (Y0 - Y1 ...) =
    // ((A n Y0) - Y1) ...); met kern = true ook min de zones.
    // S: de doorsnede van de twee dozen (assenstelsel van A). Elke overlap ligt erin; zones erbuiten doen niet mee.
    Doos64 s;
    for (int k=0;k<3;++k) { s.lo[k]=std::max(A.doos.lo[k],bb.lo[k]); s.hi[k]=std::min(A.doos.hi[k],bb.hi[k]); }
    s.leeg=false;
    auto als_snede=[&](const Vorm& Y,const I64 v[3],bool kern) {
        std::string u;
        for (std::size_t i=0;i<Y.ruw.size();++i) u+=","+verschoven(i==0?"snij":Y.ruw[i].a[0].s,Y.ruw[i].a[1],v);
        if (kern) for (auto& z:Y.zones) if (binnen_overlap(beweeg(z,Mat{},v),s)) u+=","+doos_bew("min",z,v);
        return u;
    };
    // De ruwe vorm van X in zijn eigen assenstelsel (v: van A naar X), meteen beperkt tot S (de exacte dozen bevatten
    // ook de ruwe vormen, dus elke doorsnede van de twee ligt in S).
    auto ruw_tekst=[&](const Vorm& X,bool kern,const I64 v[3]) {
        std::string u;
        for (std::size_t i=0;i<X.ruw.size();++i) u+=(i?",":"")+tekst(X.ruw[i]);
        const Doos64 sx=beweeg(s,Mat{},v);
        const I64 nul[3]={0,0,0};
        if (A.doos_exact && B.doos_exact) u+=","+doos_bew("snij",sx,nul);
        if (kern) for (auto& z:X.zones) if (binnen_overlap(z,sx)) u+=","+doos_bew("min",z,nul);
        return u;
    };
    const I64 nul[3]={0,0,0};
    I64 md[3];
    for (int k=0;k<3;++k) md[k]=-d[k];
    // A met B zelf, als een van beide alleen uit een basisvorm met min- en snijvormen bestaat: één recept.
    for (int kant=0;kant<2;++kant) {
        const Vorm& X=kant?B:A;
        const Vorm& Y=kant?A:B;
        if (!Y.rijgbaar || (zones && !X.zones.empty())) continue;
        try {
            ++exact;
            return {bouw_ops(X.ops_tekst+als_snede(Y,kant?md:d,false)).leeg?Oordeel::los:Oordeel::overlap,""};
        } catch (const std::exception& e) { noteer("A met B",e); }
    }
    if (A.ruw_ok && B.ruw_ok) {
        // Overlap: de kernen (ruw min zones) liggen binnen de lichamen; overlappen ze, dan de lichamen ook.
        try {
            ++exact;
            if (!bouw_ops(ruw_tekst(A,true,nul)+als_snede(B,d,true)).leeg) return {Oordeel::overlap,""};
        } catch (const std::exception& e) { noteer("kernen",e); }
        // Los: de omhulsels (ruw plus zones) bevatten de lichamen; elk paar delen leeg, dan geen overlap.
        bool los=true;
        try {
            ++exact;
            los=bouw_ops(ruw_tekst(A,false,nul)+als_snede(B,d,false)).leeg;
            for (std::size_t j=0;los && j<B.zones.size();++j) {
                Doos64 z=beweeg(B.zones[j],Mat{},d);
                if (A.doos_exact && !binnen_overlap(z,A.doos)) continue; // de exacte doos bevat ook de ruwe vorm
                ++exact;
                los=bouw_ops(ruw_tekst(A,false,nul)+","+doos_bew("snij",z,nul)).leeg;
            }
            for (std::size_t i=0;los && i<A.zones.size();++i) {
                Doos64 z=beweeg(A.zones[i],Mat{},md);
                if (B.doos_exact && !binnen_overlap(z,B.doos)) continue;
                ++exact;
                los=bouw_ops(ruw_tekst(B,false,md)+","+doos_bew("snij",z,nul)).leeg;
            }
            for (std::size_t i=0;los && i<A.zones.size();++i)
                for (std::size_t j=0;los && j<B.zones.size();++j)
                    if (binnen_overlap(A.zones[i],beweeg(B.zones[j],Mat{},d))) los=false;
            if (los) return {Oordeel::los,""};
            if (reden.empty()) reden="de lichamen komen elkaar alleen binnen de zones van hun randbewerkingen na";
        } catch (const std::exception& e) { noteer("omhulsels",e); }
    }
    if (reden.empty()) reden="geen van beide uit basisvormen met min en snij";
    return {Oordeel::onbeslist,reden};
}

// ---------------------------------------------------------------- Project
Project::Project():b_(std::make_shared<Binnen>()) {}

void Project::instelling(const Instelling& i) {
    eis(i.koorde>0 && std::isfinite(i.koorde),"koorde moet positief zijn");
    b_->inst=i;
    b_->vuil=true;
}
Project::Instelling Project::instelling() const { return b_->inst; }

void Project::soort(const std::string& naam,const Model& model) {
    auto& b=*b_;
    auto it=b.soort_index.find(naam);
    if (it==b.soort_index.end()) {
        b.soort_index[naam]=int(b.soorten.size());
        b.soorten.push_back({naam,model.apart(),1});
    } else {
        auto& s=b.soorten[std::size_t(it->second)];
        s.model=model.apart();
        ++s.versie;
    }
    b.vuil=true;
}
const Model& Project::soort(const std::string& naam) const { return b_->soorten[std::size_t(b_->soort_nr(naam))].model; }
std::vector<std::string> Project::soorten() const {
    std::vector<std::string> u;
    for (auto& s:b_->soorten) u.push_back(s.naam);
    return u;
}
void Project::zet_soort_parameter(const std::string& soort,const std::string& var,double x) {
    auto& b=*b_;
    const int s=b.soort_nr(soort);
    b.controleer(s,var,x);
    b.soorten[std::size_t(s)].model.zet_variabele(var,x);
    b.vuil=true;
}

void Project::plaats(const std::string& element,const std::string& soort,const Plaatsing& p) {
    auto& b=*b_;
    eis(!element.empty(),"element zonder naam");
    eis(!b.element_index.count(element),"dubbel element "+element);
    ElementData e;
    e.naam=element;
    e.soort=b.soort_nr(soort);
    e.plaats=p;
    (void)draaiing_van(p);
    (void)um_van(p.verschuiving.x); (void)um_van(p.verschuiving.y); (void)um_van(p.verschuiving.z);
    b.element_index[element]=int(b.elementen.size());
    b.elementen.push_back(std::move(e));
    b.vuil=true;
}
void Project::verplaats(const std::string& element,const Plaatsing& p) {
    auto& b=*b_;
    (void)draaiing_van(p);
    (void)um_van(p.verschuiving.x); (void)um_van(p.verschuiving.y); (void)um_van(p.verschuiving.z);
    b.elementen[std::size_t(b.element_nr(element))].plaats=p;
    b.vuil=true;
}
void Project::zet_parameter(const std::string& element,const std::string& var,double x) {
    auto& b=*b_;
    auto& e=b.elementen[std::size_t(b.element_nr(element))];
    b.controleer(e.soort,var,x);
    bool gezet=false;
    for (auto& [n,y]:e.eigen) if (n==var) { y=x; gezet=true; }
    if (!gezet) e.eigen.push_back({var,x});
    b.vuil=true;
}
void Project::verwijder(const std::string& element) {
    auto& b=*b_;
    const int i=b.element_nr(element);
    b.elementen.erase(b.elementen.begin()+i);
    b.element_index.clear();
    for (std::size_t j=0;j<b.elementen.size();++j) b.element_index[b.elementen[j].naam]=int(j);
    b.vuil=true;
}
int Project::aantal() const { return int(b_->elementen.size()); }
int Project::index(const std::string& element) const {
    auto it=b_->element_index.find(element);
    return it==b_->element_index.end()?-1:it->second;
}
std::string Project::naam(int i) const { return b_->el(i).naam; }
std::string Project::soort_van(int i) const { return b_->soorten[std::size_t(b_->el(i).soort)].naam; }
Plaatsing Project::plaatsing(int i) const { return b_->el(i).plaats; }

void Project::bereken() const { b_->bereken(); }

namespace {
const Vorm& vorm_van(const Project::Binnen& b,int i) {
    const auto& e=b.el(i);
    eis(e.vorm!=nullptr,"element "+e.naam+" niet berekend");
    return *e.vorm;
}
const Vorm& gebouwd(const Project::Binnen& b,int i) {
    const Vorm& v=vorm_van(b,i);
    eis(v.fout.empty(),b.el(i).naam+": "+v.fout);
    return v;
}
} // namespace

std::string Project::fout(int i) const { bereken(); return vorm_van(*b_,i).fout; }
const Model& Project::model(int i) const { bereken(); return vorm_van(*b_,i).model; }
Lichaam Project::lichaam(int i) const { bereken(); return gebouwd(*b_,i).lichaam; }
const Weergave& Project::weergave(int i) const {
    bereken();
    const Vorm& v=gebouwd(*b_,i);
    eis(v.net!=nullptr,b_->el(i).naam+": geen net");
    return *v.net;
}
std::uint64_t Project::vorm(int i) const { bereken(); return vorm_van(*b_,i).id; }
int Project::aantal_vormen() const { bereken(); return int(b_->vormen.size()); }

Massa Project::massa(int i) const {
    bereken();
    const Vorm& v=gebouwd(*b_,i);
    const auto& e=b_->el(i);
    Massa m=v.massa;
    const double c[3]={m.zwaartepunt.x+um_van(e.plaats.verschuiving.x)/1000.,m.zwaartepunt.y+um_van(e.plaats.verschuiving.y)/1000.,
                       m.zwaartepunt.z+um_van(e.plaats.verschuiving.z)/1000.};
    const auto& r=e.draai.r;
    double z[3];
    for (int k=0;k<3;++k) z[k]=r[k][0]*c[0]+r[k][1]*c[1]+r[k][2]*c[2];
    m.zwaartepunt={z[0],z[1],z[2]};
    // Traagheid (centraal): R I R^T.
    std::array<std::array<double,3>,3> t{};
    for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
        double s=0;
        for (int p=0;p<3;++p) for (int q=0;q<3;++q) s+=r[a][p]*m.traagheid[p][q]*r[b][q];
        t[a][b]=s;
    }
    m.traagheid=t;
    return m;
}
Doos Project::doos(int i) const {
    bereken();
    const auto& e=b_->el(i);
    eis(!e.wereld.leeg,e.naam+": geen doos");
    return {{e.wereld.lo[0]/1000.,e.wereld.lo[1]/1000.,e.wereld.lo[2]/1000.},
            {e.wereld.hi[0]/1000.,e.wereld.hi[1]/1000.,e.wereld.hi[2]/1000.}};
}
bool Project::doos_exact(int i) const { bereken(); return b_->el(i).wereld_exact; }

std::vector<Project::Paar> Project::botsingen() const {
    bereken();
    auto& b=*b_;
    const auto t0=Klok::now();
    auto& m=b.meting;
    const int n=int(b.elementen.size());
    m.paren=(long long)n*(n-1)/2;
    m.dozentoetsen=0;
    // Kandidaten: paren waarvan de dozen elkaar raken of overlappen.
    std::vector<std::pair<int,int>> kand;
    if (b.inst.index) {
        for (int i=0;i<n;++i) if (b.in_boom[i])
            b.boom.zoek(b.wereld[i],[&](int j) { if (j>i) kand.push_back({i,j}); },m.dozentoetsen);
        std::stable_sort(kand.begin(),kand.end());
    } else {
        for (int i=0;i<n;++i) if (b.in_boom[i]) for (int j=i+1;j<n;++j) if (b.in_boom[j]) {
            ++m.dozentoetsen;
            if (raken(b.wereld[i],b.wereld[j])) kand.push_back({i,j});
        }
    }
    m.kandidaten=int(kand.size());
    std::vector<Paar> uit(kand.size());
    // Per paar: hetzelfde assenstelsel, B in het assenstelsel van A, eerst de exacte dozen.
    struct Taak { const Vorm* A; const Vorm* B; Mat M; I64 d[3]; Oordeel o=Oordeel::onbeslist; std::string reden; int exact=0;
                  bool bekend=false; std::string sleutel; };
    std::vector<Taak> taken;
    std::map<std::string,int> uniek;
    std::vector<int> taak_van(kand.size(),-1);
    for (std::size_t p=0;p<kand.size();++p) {
        const auto [i,j]=kand[p];
        uit[p].a=i; uit[p].b=j;
        const auto& ea=b.elementen[std::size_t(i)];
        const auto& eb=b.elementen[std::size_t(j)];
        if (ea.draai.raam!=eb.draai.raam) {
            uit[p].reden="verschillende schuine draaiingen: geen gedeeld assenstelsel";
            continue;
        }
        const Vorm& A=*ea.vorm;
        const Vorm& B=*eb.vorm;
        // x_A = Qa^T (Qb x_B + tb - ta): M = Qa^T Qb, d = Qa^T (tb - ta).
        const Mat Mt=ea.draai.q.t();
        const Mat M=maal(Mt,eb.draai.q);
        const I64 dt[3]={eb.t[0]-ea.t[0],eb.t[1]-ea.t[1],eb.t[2]-ea.t[2]};
        I64 d[3];
        Mt.maal(dt,d);
        if (A.doos_exact && B.doos_exact && !binnen_overlap(A.doos,beweeg(B.doos,M,d))) {
            uit[p].oordeel=Oordeel::los;
            continue;
        }
        std::string k=std::to_string(A.id)+"/"+std::to_string(B.id);
        for (int x=0;x<3;++x) for (int y=0;y<3;++y) k+=" "+std::to_string(M.q[x][y]);
        for (int x=0;x<3;++x) k+=" "+std::to_string(d[x]);
        auto it=uniek.find(k);
        if (it==uniek.end()) {
            Taak t{&A,&B,M,{d[0],d[1],d[2]}};
            t.sleutel=k;
            if (auto o=b.oordelen.find(k);o!=b.oordelen.end()) { t.bekend=true; t.o=o->second.first; t.reden=o->second.second; }
            it=uniek.emplace(k,int(taken.size())).first;
            taken.push_back(t);
        }
        taak_van[p]=it->second;
    }
    m.uniek=int(taken.size());
    std::vector<Taak*> open;
    for (auto& t:taken) if (!t.bekend) open.push_back(&t);
    wkern::draden::voor(open.size(),[&](std::size_t i) {
        auto& t=*open[i];
        auto r=b.vergelijk(*t.A,*t.B,t.M,t.d,t.exact);
        t.o=r.first;
        t.reden=r.second;
    });
    m.exact=0;
    b.oordelen.clear();
    for (auto& t:taken) { m.exact+=t.exact; b.oordelen[t.sleutel]={t.o,t.reden}; }
    m.los=m.overlap=m.onbeslist=0;
    for (std::size_t p=0;p<kand.size();++p) {
        if (taak_van[p]>=0) { uit[p].oordeel=taken[std::size_t(taak_van[p])].o; uit[p].reden=taken[std::size_t(taak_van[p])].reden; }
        (uit[p].oordeel==Oordeel::los?m.los:uit[p].oordeel==Oordeel::overlap?m.overlap:m.onbeslist)+=1;
    }
    m.ms_botsing=ms_sinds(t0);
    return uit;
}

Project::Treffer Project::raak(P o,P r) const {
    bereken();
    auto& b=*b_;
    Treffer best;
    const double l=std::sqrt(r.x*r.x+r.y*r.y+r.z*r.z);
    eis(l>0 && std::isfinite(l),"straal: richting nul");
    const double ow[3]={o.x,o.y,o.z},rw[3]={r.x/l,r.y/l,r.z/l};
    double beste=std::numeric_limits<double>::infinity();
    // De boom: alleen knopen waarvan de doos op de straal ligt (platenproef in µm).
    auto op_straal=[&](const Doos64& d,double tmax) {
        double t0=0,t1=tmax;
        for (int k=0;k<3;++k) {
            const double lo=d.lo[k]/1000.,hi=d.hi[k]/1000.;
            if (rw[k]==0) { if (ow[k]<lo || ow[k]>hi) return false; continue; }
            double a=(lo-ow[k])/rw[k],c=(hi-ow[k])/rw[k];
            if (a>c) std::swap(a,c);
            t0=std::max(t0,a); t1=std::min(t1,c);
            if (t0>t1) return false;
        }
        return true;
    };
    std::vector<int> kandidaten;
    if (!b.boom.knopen.empty()) {
        std::vector<int> stapel{0};
        while (!stapel.empty()) {
            const auto& k=b.boom.knopen[std::size_t(stapel.back())];
            stapel.pop_back();
            if (!op_straal(k.doos,std::numeric_limits<double>::infinity())) continue;
            if (k.links<0) for (int i=0;i<k.aantal;++i) kandidaten.push_back(b.boom.volgorde[std::size_t(k.eerste+i)]);
            else { stapel.push_back(k.rechts); stapel.push_back(k.links); }
        }
    }
    std::stable_sort(kandidaten.begin(),kandidaten.end());
    for (int e:kandidaten) {
        const auto& el=b.elementen[std::size_t(e)];
        if (!op_straal(el.wereld,beste)) continue;
        const Vorm& v=*el.vorm;
        if (!v.net) continue;
        // De straal in het eigen assenstelsel: x = R^T w - verschuiving.
        const auto& R=el.draai.r;
        double ol[3],rl[3];
        const double vs[3]={um_van(el.plaats.verschuiving.x)/1000.,um_van(el.plaats.verschuiving.y)/1000.,
                            um_van(el.plaats.verschuiving.z)/1000.};
        for (int k=0;k<3;++k) {
            ol[k]=R[0][k]*ow[0]+R[1][k]*ow[1]+R[2][k]*ow[2]-vs[k];
            rl[k]=R[0][k]*rw[0]+R[1][k]*rw[1]+R[2][k]*rw[2];
        }
        const auto& w=*v.net;
        const auto per=w.vlak_per_driehoek();
        for (std::size_t t=0;t+2<w.driehoeken.size();t+=3) {
            double p[3][3];
            for (int c=0;c<3;++c) for (int k=0;k<3;++k) p[c][k]=w.punten[3*std::size_t(w.driehoeken[t+std::size_t(c)])+std::size_t(k)];
            const double e1[3]={p[1][0]-p[0][0],p[1][1]-p[0][1],p[1][2]-p[0][2]};
            const double e2[3]={p[2][0]-p[0][0],p[2][1]-p[0][1],p[2][2]-p[0][2]};
            const double h[3]={rl[1]*e2[2]-rl[2]*e2[1],rl[2]*e2[0]-rl[0]*e2[2],rl[0]*e2[1]-rl[1]*e2[0]};
            const double a=e1[0]*h[0]+e1[1]*h[1]+e1[2]*h[2];
            if (a==0) continue;
            const double s[3]={ol[0]-p[0][0],ol[1]-p[0][1],ol[2]-p[0][2]};
            const double u=(s[0]*h[0]+s[1]*h[1]+s[2]*h[2])/a;
            if (u<0 || u>1) continue;
            const double q[3]={s[1]*e1[2]-s[2]*e1[1],s[2]*e1[0]-s[0]*e1[2],s[0]*e1[1]-s[1]*e1[0]};
            const double vv=(rl[0]*q[0]+rl[1]*q[1]+rl[2]*q[2])/a;
            if (vv<0 || u+vv>1) continue;
            const double tt=(e2[0]*q[0]+e2[1]*q[1]+e2[2]*q[2])/a;
            if (tt>0 && tt<beste) {
                beste=tt;
                best.element=e;
                best.vlak=per[t/3];
                best.afstand=tt;
                best.punt={ow[0]+tt*rw[0],ow[1]+tt*rw[1],ow[2]+tt*rw[2]};
            }
        }
    }
    return best;
}

Project::Meting Project::meting() const { return b_->meting; }

} // namespace concrete
