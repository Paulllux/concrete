#include "nurbs.h"
#include "randnet.h"
#include "wis.h"
#include <unordered_map>
#include <cstdio>
#include <stdexcept>

namespace wkern::detail { void kaartnet(Net&,const std::vector<std::array<Id,2>>&); }

namespace wkern::nurbs {
namespace {
using Reeks=std::vector<Id>;
using Monster=vrij::Monster6;

// Blijft elke driehoek een echte driehoek met dezelfde richting als de punten (mm) als binary32 in
// de STL staan? Zoals schrijf_stl: de net-punten in µm (maal 1000 hieronder), in de STL gedeeld door
// 1000 en afgerond. Twee gelijke punten zijn geen fout: schrijf_stl voegt die samen.
template<class F> bool houdt_binary32(const std::vector<std::array<Id,3>>& driehoeken,const F& punt) {
    auto um=[](const Monster& p) { return Monster{p[0]*1000,p[1]*1000,p[2]*1000}; };
    auto rond=[](const Monster& p) {
        Monster q;
        for (int i=0;i<3;++i) q[i]=double(float(p[i]/1000));
        return q;
    };
    auto normaal=[](const Monster& a,const Monster& b,const Monster& c) {
        const P u{b[0]-a[0],b[1]-a[1],b[2]-a[2]},w{c[0]-a[0],c[1]-a[1],c[2]-a[2]};
        return kruis(u,w);
    };
    for (auto& t:driehoeken) {
        const Monster a=um(punt(t[0])),b=um(punt(t[1])),c=um(punt(t[2]));
        const Monster x=rond(a),y=rond(b),z=rond(c);
        if (x==y || y==z || z==x) continue;
        bool recht=true;
        for (int i=0;i<3 && recht;++i) {
            const int j=(i+1)%3;
            recht=(y[i]-x[i])*(z[j]-x[j])==(z[i]-x[i])*(y[j]-x[j]);
        }
        if (recht || !(dot(normaal(x,y,z),normaal(a,b,c))>0)) return false;
    }
    return true;
}

int aantal(int graad,const Rij& knopen) {
    int n=0;
    for (std::size_t i=1;i<knopen.size();++i) if (knopen[i]>knopen[i-1]) ++n;
    return graad==1 && n==1 ? 1 : std::clamp(48*n,64,256);
}
// Een net van meer dan NET_BUDGET punten (een STL van ruim een miljoen driehoeken, bv. door duizenden
// kleine vlakken met fijn gepaste ribben) wordt zuiniger: kleine ribben niet dichter bemonsterd dan FIJN mm
// en een binnenrooster niet fijner dan ROOSTER mm. Een kleiner net houdt zijn bemonstering.
constexpr std::size_t NET_BUDGET=std::size_t(1)<<19;
constexpr double FIJN=0.005,ROOSTER=0.05;
int aantal(const Kromme& k,bool zuinig) {
    const int n=aantal(k.g,k.k);
    if (!zuinig || n<=8) return n;
    double l=0;
    P a=k(0);
    for (int i=1;i<=16;++i) { const P b=k(i/16.); l+=norm(b-a); a=b; }
    return l>=n*FIJN ? n : std::max(8,int(std::ceil(l/FIJN)));
}

// Een driehoek die in binary32 op een rechte valt of omklapt (een spits van drie randmonsters op een bijna
// rechte rand): zijn kant met een buur omklappen als beide nieuwe driehoeken in binary32 houden en in de
// kaart dezelfde zin hebben. Alleen voor een vlak dat anders de STL zou doen weigeren.
template<class F> void herstel_binary32(Net& kaart,const F& punt) {
    auto& d=kaart.driehoeken;
    const auto& q=kaart.monsters;
    auto houdt=[&](const std::array<Id,3>& t) { return houdt_binary32(std::vector<std::array<Id,3>>{t},punt); };
    auto zin=[&](Id a,Id b,Id c) {
        const double z=(q[b][0]-q[a][0])*(q[c][1]-q[a][1])-(q[b][1]-q[a][1])*(q[c][0]-q[a][0]);
        return z>0?1:z<0?-1:0;
    };
    for (int poging=0;poging<1000;++poging) {
        std::unordered_map<std::uint64_t,std::size_t> kant;
        for (std::size_t j=0;j<d.size();++j) for (int k=0;k<3;++k)
            kant[std::uint64_t(d[j][k])<<32|d[j][(k+1)%3]]=j;
        bool klaar=true,gedraaid=false;
        for (std::size_t j=0;j<d.size() && !gedraaid;++j) {
            if (houdt(d[j])) continue;
            klaar=false;
            for (int k=0;k<3 && !gedraaid;++k) {
                const Id a=d[j][k],b=d[j][(k+1)%3],c=d[j][(k+2)%3];
                const auto t=kant.find(std::uint64_t(b)<<32|a);
                if (t==kant.end()) continue;
                auto& n=d[t->second];
                const Id x=n[0]!=a && n[0]!=b ? n[0] : n[1]!=a && n[1]!=b ? n[1] : n[2];
                const std::array<Id,3> t1{a,x,c},t2{x,b,c};
                const int s=zin(a,b,c);
                if (!s || zin(a,x,c)!=s || zin(x,b,c)!=s || !houdt(t1) || !houdt(t2)) continue;
                d[j]=t1;
                n=t2;
                gedraaid=true;
            }
        }
        if (klaar || !gedraaid) return;
    }
}
}

Net trianguleer(const Lichaam& g) {
    Net net;
    auto voeg=[&](P p) {
        net.monsters.push_back({p.x,p.y,p.z});
        return Id(net.monsters.size()-1);
    };
    for (P p:g.punten) voeg(p);
    // Eén rij per gedeelde ribbe. Verdeel overstaande zijden van een
    // tensorproduct even fijn, ook over de naad van gesloten lappen.
    std::vector<int> n;
    auto stappen=[&](const Veld& v,int as) {
        const auto& l=v.lap;
        const int lap=as ? aantal(l.gv,l.kv) : aantal(l.gu,l.ku);
        return std::max({16,lap,n[std::abs(v.zijde[as])],n[std::abs(v.zijde[as+2])]});
    };
    auto bemonster=[&](bool zuinig) {
        n.assign(1,0);
        for (const auto& e:g.ribben) n.push_back(aantal(e.kromme,zuinig));
        bool wijzig=true;
        while (wijzig) {
            wijzig=false;
            for (auto& v:g.velden) if (v.volledig) for (int as:{0,1}) {
                const int m=stappen(v,as);
                for (int i:{as,as+2}) if (auto id=std::abs(v.zijde[i]))
                    if (n[id]<m) {n[id]=m; wijzig=true;}
            }
        }
    };
    bemonster(false);
    // Grootte van het net: de randmonsters, de roosters van de volledige lappen en de binnenroosters.
    std::size_t punten=0;
    for (int x:n) punten+=std::size_t(x);
    for (auto& v:g.velden)
        punten+=v.volledig ? std::size_t(stappen(v,0))*std::size_t(stappen(v,1)) : v.straal>0 || !v.lap.p.empty() ? 36*36 : 0;
    const bool zuinig=punten>NET_BUDGET;
    if (zuinig) bemonster(true);
    std::vector<Reeks> rijen(1);
    for (const auto& e:g.ribben) {
        const int m=n[rijen.size()];
        auto& r=rijen.emplace_back();
        r.push_back(e.a);
        for (int i=1;i<m;++i) r.push_back(voeg(e.kromme(double(i)/m)));
        r.push_back(e.b);
    }
    auto randrij=[&](int id) {
        auto r=rijen[std::abs(id)];
        if (id<0) std::reverse(r.begin(),r.end());
        return r;
    };
    for (auto& v:g.velden) if (v.volledig) {
        const int nu=stappen(v,0),nv=stappen(v,1);
        std::array<Reeks,4> zijde;
        for (int i=0;i<4;++i) zijde[i]=randrij(v.zijde[i]);
        for (int i=0;i<4;++i) if (zijde[i].empty()) {
            int j=(i+1)%4;
            while (zijde[j].empty()) j=(j+1)%4;
            zijde[i].assign(1+(i%2?nv:nu),zijde[j].front());
        }
        auto drie=[&](Id a,Id b,Id c) {
            if (v.om) std::swap(b,c);
            if (a!=b && b!=c && a!=c) net.driehoeken.push_back({a,b,c});
        };
        Reeks vorige=zijde[0],r(nu+1);
        for (int j=1;j<=nv;++j) {
            r[0]=zijde[3][nv-j];
            r[nu]=zijde[1][j];
            for (int i=1;i<nu;++i) r[i]=j==nv ? zijde[2][nu-i] :
                voeg(v.lap(double(i)/nu,double(j)/nv).p);
            for (int i=1;i<=nu;++i) {
                Id a=vorige[i-1],b=vorige[i],c=r[i],d=r[i-1];
                // De even stapgetallen leggen in alle vier de hoeken
                // de diagonaal van de hoek naar het binnenrooster.
                // Een koorde tussen twee randmonsters zou ook in de
                // aangrenzende kap kunnen liggen, vooral bij een raakpunt.
                if ((i+j)%2==0) {drie(a,b,c); drie(a,c,d);}
                else {drie(a,b,d); drie(b,c,d);}
            }
            r.swap(vorige);
        }
    } else {
        const int id=std::abs(v.lussen.front().front());
        Kaart k(v,g.ribben[id-1].kromme(.5));
        const int zin=v.om?-1:1;
        // De kaart nummert alleen de randmonsters van dit vlak, oplopend in dezelfde volgorde als in het
        // net (de bedekking hangt alleen van die volgorde af), daarna de binnenpunten: geen kaart ter
        // grootte van het hele net per vlak.
        std::vector<Id> rand;
        for (auto& lus:v.lussen) for (int e:lus) { auto r=randrij(e); rand.insert(rand.end(),r.begin(),r.end()); }
        std::stable_sort(rand.begin(),rand.end());
        rand.erase(std::unique(rand.begin(),rand.end()),rand.end());
        const Id m0=Id(rand.size());
        auto lokaal=[&](Id j) { return Id(std::lower_bound(rand.begin(),rand.end(),j)-rand.begin()); };
        auto bedek=[&](bool rooster,const std::vector<Monster>& weg) {
            Net kaart;
            kaart.monsters.resize(m0);
            std::vector<std::array<Id,2>> kanten;
            for (auto& lus:v.lussen) for (int e:lus) {
                auto r=randrij(e);
                for (Id& j:r) {
                    auto p=net.monsters[j];
                    P q;
                    // Zoals bij het meten: een randpunt tot 1e-6 naast de lap (passingsfout van een
                    // benaderd rolbalvlak) alleen als tweede poging.
                    try { q=k.uv({p[0],p[1],p[2]}); }
                    catch (const NietOndersteund&) { k.tol=1e-6; q=k.uv({p[0],p[1],p[2]}); k.tol=1e-7; }
                    j=lokaal(j);
                    kaart.monsters[j]={q.x,zin*q.y,0};
                }
                for (std::size_t i=1;i<r.size();++i) kanten.push_back({r[i-1],r[i]});
            }
            try { detail::kaartnet(kaart,kanten); }
            catch (const std::runtime_error& e) {
                // Spoor: welk vlak een rand heeft die zichzelf snijdt of verkeerd om loopt.
                if (omgeving_gezet("WKERN_ROND_SPOOR")) {
                    Monster lo=net.monsters[rand.front()],hi=lo;
                    for (Id j:rand) for (int c=0;c<3;++c) { lo[c]=std::min(lo[c],net.monsters[j][c]); hi[c]=std::max(hi[c],net.monsters[j][c]); }
                    std::fprintf(stderr,"net: %s op een vlak met %zu lussen, %zu randmonsters, doos (%g,%g,%g)-(%g,%g,%g)\n",e.what(),
                                 v.lussen.size(),rand.size(),lo[0],lo[1],lo[2],hi[0],hi[1],hi[2]);
                    for (auto& lus:v.lussen) {
                        std::fprintf(stderr,"   lus met %zu ribben:",lus.size());
                        for (int e2:lus) {
                            auto r2=randrij(e2);
                            const auto& a=net.monsters[r2.front()];
                            const auto& m=net.monsters[r2[r2.size()/2]];
                            std::fprintf(stderr," [%d: %zu, (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g)]",e2,r2.size(),a[0],a[1],a[2],m[0],m[1],m[2]);
                        }
                        std::fprintf(stderr,"\n");
                    }
                }
                throw;
            }
            std::vector<Monster> binnen;
            if (rooster) {
                auto a=kaart.monsters[kanten.front()[0]],z=a;
                for (auto e:kanten) for (int i:{0,1}) {
                    a[i]=std::min(a[i],kaart.monsters[e[0]][i]);
                    z[i]=std::max(z[i],kaart.monsters[e[0]][i]);
                }
                // Het rooster op de maat van het vlak (de omhullende van zijn randmonsters).
                auto lo=net.monsters[rand[kanten.front()[0]]],hi=lo;
                for (auto e:kanten) for (int i:{0,1,2}) {
                    lo[i]=std::min(lo[i],net.monsters[rand[e[0]]][i]);
                    hi[i]=std::max(hi[i],net.monsters[rand[e[0]]][i]);
                }
                const double maat=wis::hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]);
                const int m=!zuinig || maat>=36*ROOSTER ? 36 : std::max(4,int(std::ceil(maat/ROOSTER)));
                for (int i=0;i<m;++i) for (int j=0;j<m;++j) {
                    const Monster q{a[0]+(z[0]-a[0])*(i+.47)/m,a[1]+(z[1]-a[1])*(j+.53)/m,0};
                    if (std::find(weg.begin(),weg.end(),q)==weg.end()) binnen.push_back(q);
                }
            }
            vrij::verfijn_kaart(kaart,binnen);
            return kaart;
        };
        auto ruimte=[&](const Net& kaart,Id i)->Monster {
            if (i<m0) return net.monsters[rand[i]];
            auto q=kaart.monsters[i];
            P p=k.oppervlak(q[0],zin*q[1]).p;
            return {p.x,p.y,p.z};
        };
        const bool rooster=v.straal>0 || !v.lap.p.empty();
        Net kaart=bedek(rooster,{});
        // Een vlak met alleen randmonsters kan lange smalle waaiers geven die in binary32 (STL) op een
        // rechte vallen of omklappen. Dan het vlak opnieuw, met een rooster van binnenpunten.
        if (!rooster && !houdt_binary32(kaart.driehoeken,[&](Id i){return ruimte(kaart,i);}))
            kaart=bedek(true,{});
        std::vector<Monster> binnen;
        auto ruimtelijk=[&] {
            binnen.clear();
            for (std::size_t i=m0;i<kaart.monsters.size();++i) binnen.push_back(ruimte(kaart,Id(i)));
        };
        auto punt=[&](Id i) { return i<m0 ? net.monsters[rand[i]] : binnen[i-m0]; };
        ruimtelijk();
        // Valt een driehoek in binary32 nog op een rechte of klapt hij om, dan ligt een roosterpunt vlak bij
        // de rand (of een spits van drie randmonsters): die roosterpunten weg en opnieuw; blijft er een
        // spits van randmonsters, dan een kant omklappen.
        if (!houdt_binary32(kaart.driehoeken,punt)) {
            std::vector<Monster> weg;
            for (int poging=0;poging<4;++poging) {
                std::size_t voor=weg.size();
                for (auto& t:kaart.driehoeken)
                    if (!houdt_binary32(std::vector<std::array<Id,3>>{t},punt))
                        for (Id i:t) if (i>=m0) weg.push_back(kaart.monsters[i]);
                if (weg.size()==voor) break;
                kaart=bedek(true,weg);
                ruimtelijk();
                if (houdt_binary32(kaart.driehoeken,punt)) break;
            }
            if (!houdt_binary32(kaart.driehoeken,punt)) herstel_binary32(kaart,punt);
        }
        const Id n0=Id(net.monsters.size());
        for (auto& m:binnen) voeg({m[0],m[1],m[2]});
        for (auto t:kaart.driehoeken) {
            for (Id& i:t) i=i<m0 ? rand[i] : n0+(i-m0);
            net.driehoeken.push_back(t);
        }
    }
    for (auto& p:net.monsters) for (double& x:p) x*=1000;
    if (!gesloten(net)) vrij::scheid_waaiers(net);
    return net;
}
}
