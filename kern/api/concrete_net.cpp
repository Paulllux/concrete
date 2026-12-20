// Net voor de viewport: driehoeken per vlak met een vaste ID per vlak en per ribbe, normalen naar buiten,
// en de ribben als polylijnen. Zelfde opbouw als nurbs::trianguleer (nnet.cpp): gedeelde randmonsters,
// per vlak een vlakke kaart (N::Kaart), een begrensde triangulatie (kaartnet) en binnenpunten
// (verfijn_kaart). Hier bemonsterd op een koorde in mm in plaats van een vast aantal per ribbe.
#include "concrete_intern.h"
#include "../src/randnet.h"
#include <algorithm>
#include <cmath>
#include <map>

namespace wkern::detail { void kaartnet(Net&,const std::vector<std::array<Id,2>>&); }

namespace concrete {
namespace {
namespace N=wkern::nurbs;
using NP=wkern::vrij11::P;
using wkern::vrij11::norm;
using wkern::Id;
using wkern::Net;

double afstand_tot_lijn(NP p,NP a,NP b) {
    const NP ab=b-a;
    const double l=dot(ab,ab);
    if (!(l>0)) return norm(p-a);
    return norm(p-(a+ab*(dot(p-a,ab)/l)));
}
bool recht(const N::Kromme& k) {
    if (k.p.size()<=2) return true;
    const NP a=k.p.front(),b=k.p.back();
    const double l=norm(b-a);
    if (!(l>0)) return false;
    for (auto& q:k.p) if (afstand_tot_lijn(q,a,b)>1e-9*l) return false;
    return true;
}
void deel(const N::Kromme& k,double t0,NP p0,double t1,NP p1,double tol,int diepte,int min_diepte,std::vector<NP>& uit) {
    const double tm=(t0+t1)/2;
    const NP pm=k(tm);
    if (diepte<min_diepte || (diepte<14 && norm(pm-(p0+p1)/2)>tol)) {
        deel(k,t0,p0,tm,pm,tol,diepte+1,min_diepte,uit);
        uit.push_back(pm);
        deel(k,tm,pm,t1,p1,tol,diepte+1,min_diepte,uit);
    }
}
VlakSoort soort(const N::Veld& v) {
    if (v.analytisch) {
        static const VlakSoort s[]={VlakSoort::vlak,VlakSoort::cilinder,VlakSoort::kegel,VlakSoort::bol,VlakSoort::torus};
        const int i=v.analytisch->soort;
        return i>=0 && i<5?s[i]:VlakSoort::bspline;
    }
    if (v.lap.gu) return VlakSoort::bspline;
    return v.straal?VlakSoort::cilinder:VlakSoort::vlak;
}
NP eenheid(NP p) { const double l=norm(p); return l>0?p/l:NP{}; }
}

std::vector<NP> bemonster(const N::Kromme& k,double tol) {
    std::vector<NP> uit{k.p.front()};
    if (!recht(k)) {
        std::vector<double> breuk{0};
        for (double t:k.k) if (t>breuk.back() && t<1) breuk.push_back(t);
        breuk.push_back(1);
        for (std::size_t i=1;i<breuk.size();++i) {
            const double a=breuk[i-1],b=breuk[i];
            const NP pa=i==1?k.p.front():k(a),pb=i+1==breuk.size()?k.p.back():k(b);
            deel(k,a,pa,b,pb,tol,0,k.g>1?1:0,uit);
            if (i+1<breuk.size()) uit.push_back(pb);
        }
    }
    uit.push_back(k.p.back());
    return uit;
}

Weergave vernet(const N::Lichaam& g,double koorde) {
    Weergave w;
    // Gedeelde monsters: eerst de hoekpunten, dan per ribbe de tussenpunten.
    std::vector<NP> alle(g.punten);
    std::vector<std::vector<Id>> rijen(g.ribben.size());
    for (std::size_t i=0;i<g.ribben.size();++i) {
        const auto& e=g.ribben[i];
        auto p=bemonster(e.kromme,koorde);
        auto& r=rijen[i];
        r.push_back(e.a);
        for (std::size_t j=1;j+1<p.size();++j) { r.push_back(Id(alle.size())); alle.push_back(p[j]); }
        r.push_back(e.b);
    }
    std::vector<std::array<int,2>> buren(g.ribben.size(),{-1,-1});
    for (std::size_t f=0;f<g.velden.size();++f)
        for (auto& lus:g.velden[f].lussen) for (int e:lus) {
            auto& b=buren[std::abs(e)-1];
            (e>0?b[0]:b[1])=int(f);
        }
    for (std::size_t i=0;i<g.ribben.size();++i) {
        Weergave::Ribbe r{int(i),buren[i][0],buren[i][1],{}};
        for (Id j:rijen[i]) { const NP& p=alle[j]; r.punten.insert(r.punten.end(),{float(p.x),float(p.y),float(p.z)}); }
        w.ribben.push_back(std::move(r));
    }

    for (std::size_t f=0;f<g.velden.size();++f) {
        const N::Veld& v=g.velden[f];
        std::vector<NP> ruimte,normaal;
        std::vector<std::array<Id,3>> drie;
        NP binnen{};
        if (v.volledig) {
            // Volledige lap (ook met polen): een rooster op [0,1]², fijn genoeg voor de koorde.
            auto n_langs=[&](int as) {
                double dev=0;
                const int N=8;
                for (int i=1;i<N;++i) for (int j=0;j<=N;++j) {
                    const double a=double(i)/N,b=double(j)/N,s=1./N;
                    auto pt=[&](double x){ return as?v.lap(b,x).p:v.lap(x,b).p; };
                    dev=std::max(dev,norm(pt(a-s)+pt(a+s)-pt(a)*2)/2);
                }
                return std::clamp(int(std::ceil(N*std::sqrt(dev/koorde))),4,400);
            };
            const int nu=n_langs(0),nv=n_langs(1);
            for (int j=0;j<=nv;++j) for (int i=0;i<=nu;++i) {
                const auto jet=v.lap(double(i)/nu,double(j)/nv);
                ruimte.push_back(jet.p);
                normaal.push_back(eenheid(kruis(jet.du,jet.dv)));
            }
            auto id=[&](int i,int j){ return Id(j*(nu+1)+i); };
            for (int j=0;j<nv;++j) for (int i=0;i<nu;++i) {
                Id a=id(i,j),b=id(i+1,j),c=id(i+1,j+1),d=id(i,j+1);
                auto voeg=[&](Id x,Id y,Id z) {
                    if (v.om) std::swap(y,z);
                    if (norm(kruis(ruimte[y]-ruimte[x],ruimte[z]-ruimte[x]))>0) drie.push_back({x,y,z});
                };
                voeg(a,b,c); voeg(a,c,d);
            }
            binnen=v.lap(.5,.5).p;
        } else {
            const int eerste=std::abs(v.lussen.front().front());
            N::Kaart k(v,g.ribben[eerste-1].kromme(.5));
            const double zin=v.om?-1:1;
            // Schaal de kaart naar ongeveer mm in beide richtingen, voor goedgevormde driehoeken.
            double su=1,sv=1;
            if (v.lap.gu) {
                double lu=0,lv=0;
                for (int i=0;i<=4;++i) for (int j=0;j<=4;++j) {
                    const auto jet=v.lap(i/4.,j/4.);
                    lu+=norm(jet.du); lv+=norm(jet.dv);
                }
                su=std::max(lu/25,1e-9); sv=std::max(lv/25,1e-9);
            } else if (v.straal) su=v.straal;
            Net kaart;
            std::vector<std::array<Id,2>> kanten;
            std::map<Id,Id> lokaal;
            std::vector<NP> uv;
            auto plaats=[&](Id j) {
                auto [it,nieuw]=lokaal.emplace(j,Id(uv.size()));
                if (nieuw) {
                    const NP p=alle[j];
                    NP q;
                    try { q=k.uv(p); }
                    catch (const wkern::NietOndersteund&) { k.tol=1e-6; q=k.uv(p); k.tol=1e-7; }
                    uv.push_back(q);
                    ruimte.push_back(p);
                    kaart.monsters.push_back({q.x*su,zin*q.y*sv,0});
                }
                return it->second;
            };
            for (auto& lus:v.lussen) for (int e:lus) {
                auto r=rijen[std::abs(e)-1];
                if (e<0) std::reverse(r.begin(),r.end());
                for (std::size_t i=1;i<r.size();++i) kanten.push_back({plaats(r[i-1]),plaats(r[i])});
            }
            try { wkern::detail::kaartnet(kaart,kanten); }
            catch (const std::runtime_error& e) {
                if (wkern::omgeving_gezet("WKERN_NET_SPOOR")) {
                    std::fprintf(stderr,"vernet: %s op vlak %zu (lap %d straal %g om %d), %zu lussen\n",e.what(),f,
                                 v.lap.gu,v.straal,int(v.om),v.lussen.size());
                    for (auto& lus:v.lussen) for (int e2:lus) {
                        auto r=rijen[std::abs(e2)-1];
                        if (e2<0) std::reverse(r.begin(),r.end());
                        std::fprintf(stderr,"  ribbe %d g %d knopen",e2,g.ribben[std::abs(e2)-1].kromme.g);
                        for (double t:g.ribben[std::abs(e2)-1].kromme.k) std::fprintf(stderr," %.17g",t);
                        std::fprintf(stderr,"\n  polen");
                        for (auto& q:g.ribben[std::abs(e2)-1].kromme.p) std::fprintf(stderr," (%.17g,%.17g,%.17g)",q.x,q.y,q.z);
                        std::fprintf(stderr,"\n");
                        for (Id j:r) { const NP p=alle[j]; const NP q=uv[lokaal.at(j)];
                            std::fprintf(stderr," (%.9g,%.9g,%.9g|%.12g,%.12g)",p.x,p.y,p.z,q.x,q.y); }
                        std::fprintf(stderr,"\n");
                    }
                }
                throw;
            }
            const std::size_t rand=kaart.monsters.size();
            if (v.lap.gu || v.straal) {
                // Binnenpunten waar het vlak krom is: tweede differenties op een grof rooster geven per
                // richting het aantal vakken waarbij de koorde binnen de grens blijft.
                double u0=1e300,u1=-1e300,v0=1e300,v1=-1e300;
                for (auto& q:uv) { u0=std::min(u0,q.x); u1=std::max(u1,q.x); v0=std::min(v0,q.y); v1=std::max(v1,q.y); }
                const int N=8;
                double du=0,dv=0;
                for (int i=0;i<=N;++i) for (int j=0;j<=N;++j) {
                    auto pt=[&](int a,int b){ return k.oppervlak(u0+(u1-u0)*a/N,v0+(v1-v0)*b/N).p; };
                    if (i>0 && i<N) du=std::max(du,norm(pt(i-1,j)+pt(i+1,j)-pt(i,j)*2)/2);
                    if (j>0 && j<N) dv=std::max(dv,norm(pt(i,j-1)+pt(i,j+1)-pt(i,j)*2)/2);
                }
                const int nu=std::clamp(int(std::ceil(N/2.*std::sqrt(du/koorde))),1,300);
                const int nv=std::clamp(int(std::ceil(N/2.*std::sqrt(dv/koorde))),1,300);
                if (nu*nv>1) {
                    std::vector<wkern::vrij::Monster6> extra;
                    for (int i=0;i<nu;++i) for (int j=0;j<nv;++j) {
                        const double a=u0+(u1-u0)*(i+.47)/nu,b=v0+(v1-v0)*(j+.53)/nv;
                        extra.push_back({a*su,zin*b*sv,0});
                    }
                    wkern::vrij::verfijn_kaart(kaart,extra);
                }
            }
            for (std::size_t i=rand;i<kaart.monsters.size();++i) {
                const auto& m=kaart.monsters[i];
                const NP q{m[0]/su,zin*m[1]/sv,0};
                uv.push_back(q);
                ruimte.push_back(k.oppervlak(q.x,q.y).p);
            }
            for (auto& q:uv) {
                const auto jet=k.oppervlak(q.x,q.y);
                normaal.push_back(eenheid(kruis(jet.du,jet.dv)));
            }
            double grootst=-1;
            for (auto& t:kaart.driehoeken) {
                drie.push_back(t);
                const auto &a=kaart.monsters[t[0]],&b=kaart.monsters[t[1]],&c=kaart.monsters[t[2]];
                const double opp=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
                if (std::abs(opp)>grootst) {
                    grootst=std::abs(opp);
                    const NP z=(uv[t[0]]+uv[t[1]]+uv[t[2]])/3;
                    binnen=k.oppervlak(z.x,z.y).p;
                }
            }
        }
        // Normalen in de zin van de driehoeken (naar buiten); ontaard (pool): die van de driehoeken.
        std::vector<NP> som(ruimte.size());
        double eens=0;
        for (auto& t:drie) {
            const NP n=kruis(ruimte[t[1]]-ruimte[t[0]],ruimte[t[2]]-ruimte[t[0]]);
            for (Id i:t) { som[i]=som[i]+n; eens+=dot(n,normaal[i]); }
        }
        const double teken=eens<0?-1:1;
        for (std::size_t i=0;i<normaal.size();++i)
            normaal[i]=norm(normaal[i])>0?normaal[i]*teken:eenheid(som[i]);
        Weergave::Vlak vl{int(f),soort(v),std::uint32_t(w.driehoeken.size()/3),std::uint32_t(drie.size()),
                          {binnen.x,binnen.y,binnen.z}};
        const auto basis=std::uint32_t(w.punten.size()/3);
        for (std::size_t i=0;i<ruimte.size();++i) {
            w.punten.insert(w.punten.end(),{float(ruimte[i].x),float(ruimte[i].y),float(ruimte[i].z)});
            w.normalen.insert(w.normalen.end(),{float(normaal[i].x),float(normaal[i].y),float(normaal[i].z)});
        }
        for (auto& t:drie) for (Id i:t) w.driehoeken.push_back(basis+i);
        w.vlakken.push_back(vl);
    }
    return w;
}

} // namespace concrete
