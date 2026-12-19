#include "nurbs.h"
#include "randnet.h"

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
    std::vector<int> n{0};
    for (const auto& e:g.ribben) n.push_back(aantal(e.kromme.g,e.kromme.k));
    auto stappen=[&](const Veld& v,int as) {
        const auto& l=v.lap;
        const int lap=as ? aantal(l.gv,l.kv) : aantal(l.gu,l.ku);
        return std::max({16,lap,n[std::abs(v.zijde[as])],n[std::abs(v.zijde[as+2])]});
    };
    bool wijzig=true;
    while (wijzig) {
        wijzig=false;
        for (auto& v:g.velden) if (v.volledig) for (int as:{0,1}) {
            const int m=stappen(v,as);
            for (int i:{as,as+2}) if (auto id=std::abs(v.zijde[i]))
                if (n[id]<m) {n[id]=m; wijzig=true;}
        }
    }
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
        auto bedek=[&](bool rooster) {
            Net kaart;
            kaart.monsters.resize(net.monsters.size());
            std::vector<std::array<Id,2>> kanten;
            for (auto& lus:v.lussen) for (int e:lus) {
                auto r=randrij(e);
                for (Id j:r) {
                    auto p=net.monsters[j];
                    P q;
                    // Zoals bij het meten: een randpunt tot 1e-6 naast de lap (passingsfout van een
                    // benaderd rolbalvlak) alleen als tweede poging.
                    try { q=k.uv({p[0],p[1],p[2]}); }
                    catch (const NietOndersteund&) { k.tol=1e-6; q=k.uv({p[0],p[1],p[2]}); k.tol=1e-7; }
                    kaart.monsters[j]={q.x,zin*q.y,0};
                }
                for (std::size_t i=1;i<r.size();++i) kanten.push_back({r[i-1],r[i]});
            }
            detail::kaartnet(kaart,kanten);
            std::vector<Monster> binnen;
            if (rooster) {
                auto a=kaart.monsters[kanten.front()[0]],z=a;
                for (auto e:kanten) for (int i:{0,1}) {
                    a[i]=std::min(a[i],kaart.monsters[e[0]][i]);
                    z[i]=std::max(z[i],kaart.monsters[e[0]][i]);
                }
                for (int i=0;i<36;++i) for (int j=0;j<36;++j)
                    binnen.push_back({a[0]+(z[0]-a[0])*(i+.47)/36,a[1]+(z[1]-a[1])*(j+.53)/36,0});
            }
            vrij::verfijn_kaart(kaart,binnen);
            return kaart;
        };
        auto ruimte=[&](const Net& kaart,Id i)->Monster {
            if (i<net.monsters.size()) return net.monsters[i];
            auto q=kaart.monsters[i];
            P p=k.oppervlak(q[0],zin*q[1]).p;
            return {p.x,p.y,p.z};
        };
        const bool rooster=v.straal>0 || !v.lap.p.empty();
        Net kaart=bedek(rooster);
        // Een vlak met alleen randmonsters kan lange smalle waaiers geven die in binary32 (STL) op een
        // rechte vallen of omklappen. Dan het vlak opnieuw, met een rooster van binnenpunten.
        if (!rooster && !houdt_binary32(kaart.driehoeken,[&](Id i){return ruimte(kaart,i);}))
            kaart=bedek(true);
        for (std::size_t i=net.monsters.size();i<kaart.monsters.size();++i) { auto m=ruimte(kaart,Id(i)); voeg({m[0],m[1],m[2]}); }
        net.driehoeken.insert(net.driehoeken.end(),kaart.driehoeken.begin(),kaart.driehoeken.end());
    }
    for (auto& p:net.monsters) for (double& x:p) x*=1000;
    if (!gesloten(net)) vrij::scheid_waaiers(net);
    return net;
}
}
