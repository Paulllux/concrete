// Van doorsnede-uitdrukking naar romp (zie noffset.h): kritieke hoogten en gebeurtenissen, per plak
// de stroken (een vlak per stuk van de doorsnede) met de hoekpuntkrommen als zijranden, en de kappen
// uit het symmetrisch verschil van de doorsneden aan weerszijden van elke grenshoogte.
#include "noffset_in.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <optional>
#include <string>
#include "wis.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
using vrij11::norm;
using Kromme=nurbs::Kromme;
using Teken=std::vector<std::vector<long long>>;

P eenheid(P a) { double l=norm(a); eis(l>0,"offset: nulrichting"); return a/l; }

// Opeenvolgende stukken van dezelfde voortbrenger (gesplitst door een kandidaat die niet blijft) samen.
void voeg_samen(std::vector<Lus>& ls) {
    for (auto& l:ls) {
        for (bool meer=true;meer && l.size()>1;) {
            meer=false;
            for (std::size_t i=0;i<l.size();++i) {
                std::size_t j=(i+1)%l.size();
                if (l[i].sleutel!=l[j].sleutel || l[i].om!=l[j].om || l[i].boog!=l[j].boog) continue;
                El e=l[i];
                e.b=l[j].b;
                if (e.boog) e.dh=l[i].dh+l[j].dh;
                l[i]=e;
                l.erase(l.begin()+std::ptrdiff_t(j));
                meer=true;
                break;
            }
        }
    }
}
Teken teken(const std::vector<Lus>& ls) {
    Teken t;
    for (auto& l:ls) {
        std::vector<long long> s;
        for (auto& e:l) s.push_back(e.sleutel*2+(e.om?1:0));
        std::vector<long long> best=s;
        for (std::size_t r=1;r<s.size();++r) {
            std::vector<long long> x(s.begin()+std::ptrdiff_t(r),s.end());
            x.insert(x.end(),s.begin(),s.begin()+std::ptrdiff_t(r));
            if (x<best) best=x;
        }
        t.push_back(best);
    }
    std::stable_sort(t.begin(),t.end());
    return t;
}

// Lijn of cirkelboog uit monsters (exact), anders niets.
struct Vorm { int soort=-1; P c,n; };
Vorm herken(const std::vector<P>& m,double tol) {
    Vorm v;
    P a=m.front(),b=m.back();
    if (norm(b-a)>tol) {
        P u=eenheid(b-a);
        bool lijn=true;
        for (P p:m) lijn=lijn && norm(vrij11::kruis(p-a,u))<=tol;
        if (lijn) { v.soort=1; return v; }
    }
    P p=m.front(),q=m[m.size()/3],s=m[2*m.size()/3];
    P n=vrij11::kruis(q-p,s-p);
    if (norm(n)<1e-300) return v;
    n=eenheid(n);
    P u=q-p,w=s-p;
    double uu=vrij11::dot(u,u),ww=vrij11::dot(w,w),uw=vrij11::dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return v;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    P c=p+u*al+w*be;
    double R=norm(p-c);
    for (P x:m) if (std::abs(norm(x-c)-R)>tol || std::abs(vrij11::dot(x-c,n))>tol) return v;
    v.soort=2; v.c=c; v.n=n;
    return v;
}

struct Bouwer {
    const Uitdr& U;
    const Lagen& L;
    double maat,tol,tolp,proef,tolz,pastol;
    double afwijking=0;
    Bouwer(const Uitdr& u,const Lagen& l):U(u),L(l) {
        maat=L.maat; tol=1e-12*maat; tolp=1e-10*maat; proef=1e-7*maat; tolz=1e-12*maat; pastol=1e-10*maat;
    }
    std::vector<Lus> doorsnede(double z,int zijde) const {
        std::vector<El> r;
        U.rauw(z,zijde,r);
        auto st=orden(r,[&](const El& e,double t0,double t1) { return U.rand(e,t0,t1,z,zijde); },tol);
        if (omgeving_gezet("WKERN_OFFSET_SPOOR")) {
            std::fprintf(stderr,"doorsnede z=%.15g zijde %d: %zu kandidaten, %zu stukken\n",z,zijde,r.size(),st.size());
            for (auto& e:st) std::fprintf(stderr,"  %s %lld%s (%.15g,%.15g)->(%.15g,%.15g)\n",e.boog?"boog":"lijn",
                                          e.sleutel,e.om?" om":"",e.a.x,e.a.y,e.b.x,e.b.y);
        }
        auto ls=lussen(st,tol);
        voeg_samen(ls);
        return ls;
    }
    // ------------------------------------------------------------ plakken en gebeurtenissen
    void zoek(double lo,const Teken& tlo,double hi,const Teken& thi,std::vector<double>& uit,int diepte) const {
        if (tlo==thi) return;
        if (hi-lo<=1e-13*maat || diepte>80) { uit.push_back((lo+hi)/2); return; }
        double mid=(lo+hi)/2;
        Teken tm;
        try { tm=teken(doorsnede(mid,0)); }
        catch (const NietOndersteund&) { uit.push_back(mid); return; } // vlak bij de gebeurtenis
        zoek(lo,tlo,mid,tm,uit,diepte+1);
        zoek(mid,tm,hi,thi,uit,diepte+1);
    }
    static double kaart(double za,double zb,double tau) { return za+(zb-za)*(1-wis::cos(pi*tau))/2; }

    struct Hoek {
        bool naad=false,eind=true;
        long long g1=0,g2=0;
        std::vector<std::pair<double,Q>> spoor;
    };
    struct Plak {
        double za=0,zb=0,zm=0;
        std::vector<Lus> mid;
        std::vector<std::vector<Hoek>> hoek; // hoek[l][k]: na stuk k
    };
    Q punt(const Hoek& h,double z) const {
        El e1=U.element(h.g1,z);
        if (h.naad) return h.eind?e1.b:e1.a;
        El e2=U.element(h.g2,z);
        std::vector<Snij> x;
        snijpunten(e1,e2,x,tol,true);
        eis(!x.empty(),"offset: snijpunt van twee wanden verdwijnt binnen een plak");
        Q ref=h.spoor.front().second;
        double dz=1e300;
        for (auto& [zz,q]:h.spoor) if (std::abs(zz-z)<dz) { dz=std::abs(zz-z); ref=q; }
        std::size_t b=0;
        for (std::size_t i=1;i<x.size();++i) if (lengte(x[i].p-ref)<lengte(x[b].p-ref)) b=i;
        return x[b].p;
    }
    Hoek maak_hoek(const El& s1,const El& s2,double zm,double za,double zb) const {
        Hoek h;
        h.g1=s1.sleutel; h.g2=s2.sleutel;
        El r1=U.element(s1.sleutel,zm),r2=U.element(s2.sleutel,zm);
        Q e1=s1.om?r1.a:r1.b,b2=s2.om?r2.b:r2.a;
        if (lengte(s1.b-e1)<=tolp && lengte(s1.b-b2)<=tolp) { h.naad=true; h.eind=!s1.om; return h; }
        h.spoor.push_back({zm,s1.b});
        for (double doel:{za,zb}) {
            Q vorige=s1.b;
            const int n=64;
            for (int i=1;i<=n;++i) {
                double z=zm+(doel-zm)*i/double(n);
                El a=U.element(h.g1,z),b=U.element(h.g2,z);
                std::vector<Snij> x;
                snijpunten(a,b,x,tol,true);
                if (x.empty()) break;
                std::size_t k=0;
                for (std::size_t q=1;q<x.size();++q) if (lengte(x[q].p-vorige)<lengte(x[k].p-vorige)) k=q;
                vorige=x[k].p;
                h.spoor.push_back({z,vorige});
            }
        }
        return h;
    }
    // ------------------------------------------------------------ krommen in de ruimte
    Kromme kromme3(const El& e,double z) const {
        if (!e.boog) return nurbs::lijn(L.drie(e.a,z),L.drie(e.b,z));
        return rolbal::boog(L.drie(e.c,z),L.a*(e.dh>0?1.:-1.),L.drie(e.a,z),L.drie(e.b,z));
    }
    Kromme hoekkromme(const Hoek& h,double za,double zb) {
        auto f=[&](double tau) { double z=kaart(za,zb,tau); return L.drie(punt(h,z),z); };
        std::vector<P> m;
        for (int i=0;i<=32;++i) m.push_back(f(i/32.));
        P A=m.front(),B=m.back();
        bool recht=true;
        for (P p:m) recht=recht && lengte(L.twee(p)-L.twee(A))<=tolp;
        if (recht) return nurbs::lijn(A,B);
        Vorm v=herken(m,1e-11*maat);
        if (v.soort==1) return nurbs::lijn(A,B);
        if (v.soort==2) {
            P n=v.n,mid=m[16];
            P ex=eenheid(A-v.c),ey=vrij11::kruis(n,ex);
            double hm=wis::atan2(vrij11::dot(mid-v.c,ey),vrij11::dot(mid-v.c,ex));
            double hb=wis::atan2(vrij11::dot(B-v.c,ey),vrij11::dot(B-v.c,ex));
            if (hm<0) hm+=2*pi;
            if (hb<=1e-14) hb+=2*pi;
            if (hm>hb) n=n*-1.;
            return rolbal::boog(v.c,n,A,B);
        }
        auto pv=rolbal::pas_graad([&](double u) { P p=f(u); return std::vector<double>{p.x,p.y,p.z}; },
                                  [](const std::vector<double>& a,const std::vector<double>& b) {
                                      return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]});
                                  },pastol,7,2,512);
        if (!(pv.fout<=pastol)) throw NietOndersteund("offset: snijlijn niet binnen de grens benaderd");
        afwijking=std::max(afwijking,pv.fout);
        Kromme k;
        k.g=pv.g; k.k=pv.knopen;
        for (auto& v2:pv.polen) k.p.push_back({v2[0],v2[1],v2[2]});
        k.w.assign(k.p.size(),1.);
        k.p.front()=A; k.p.back()=B;
        return k;
    }

    Romp bouw() {
        // Kritieke hoogten.
        std::vector<double> H;
        U.hoogtes(H);
        std::stable_sort(H.begin(),H.end());
        std::vector<double> h;
        for (double z:H) if (h.empty() || z-h.back()>tolz) h.push_back(z);
        // Plakken met gelijke opbouw.
        std::vector<Plak> plakken;
        std::vector<Teken> tekens;
        for (std::size_t i=0;i+1<h.size();++i) {
            const double h0=h[i],h1=h[i+1];
            const int m=8;
            std::vector<double> zs;
            std::vector<Teken> ts;
            for (int k=0;k<m;++k) {
                double z=kaart(h0,h1,(k+.5)/m);
                zs.push_back(z);
                ts.push_back(teken(doorsnede(z,0)));
            }
            std::vector<double> grens{h0};
            for (int k=0;k+1<m;++k) zoek(zs[k],ts[k],zs[k+1],ts[k+1],grens,0);
            grens.push_back(h1);
            std::stable_sort(grens.begin(),grens.end());
            // Grenzen binnen tolz van de vorige vallen samen, zodat de plakken aansluiten. Een stuk dunner dan tolz
            // weglaten liet een spleet tussen twee plakken: hun kappen werden dan elk apart gebouwd, met maar één kant
            // (een dunne plak waarin een gebeurtenis ligt, bv. een begraven paal net onder de offset van de plaat).
            {
                std::vector<double> samen{grens.front()};
                for (std::size_t q=1;q<grens.size();++q) {
                    if (grens[q]-samen.back()>tolz) { samen.push_back(grens[q]); continue; }
                    // h1 blijft (een grenshoogte van de buren); de grens ervoor schuift op, behalve h0 zelf.
                    if (q+1==grens.size() && samen.size()>1) samen.back()=grens[q];
                }
                grens=samen;
            }
            for (std::size_t q=0;q+1<grens.size();++q) {
                if (grens[q+1]-grens[q]<=tolz) continue;
                Plak p;
                p.za=grens[q]; p.zb=grens[q+1]; p.zm=kaart(p.za,p.zb,.5);
                p.mid=doorsnede(p.zm,0);
                Teken t=teken(p.mid);
                // Gelijke opbouw als de vorige plak: één plak (geen kap ertussen, want een kap verandert de opbouw).
                if (!plakken.empty() && std::abs(plakken.back().zb-p.za)<=tolz && tekens.back()==t) {
                    plakken.back().zb=p.zb;
                    plakken.back().zm=kaart(plakken.back().za,p.zb,.5);
                    plakken.back().mid=doorsnede(plakken.back().zm,0);
                    continue;
                }
                plakken.push_back(std::move(p));
                tekens.push_back(t);
            }
        }
        // Een plak dunner dan de resolutie van het naaien (1e-9 van de maat: twee punten dichterbij zijn één punt) kan
        // de romp meestal niet dragen: haar boven- en onderrand vallen samen. Sluit de schil daardoor niet, dan is dat de
        // reden van de weigering (een paal die net boven de offset van de plaat uitsteekt).
        std::string dun;
        for (auto& p:plakken)
            if (dun.empty() && p.zb-p.za<1e-9*maat) {
                char t[200];
                std::snprintf(t,sizeof t,"offset: een plak van %.3g mm hoog (op z = %.9g), dunner dan de resolutie van de romp (%.3g mm)",
                              p.zb-p.za,p.za,1e-9*maat);
                dun=t;
            }
        if (omgeving_gezet("WKERN_OFFSET_SPOOR"))
            for (auto& p:plakken) {
                std::fprintf(stderr,"plak %.12g .. %.12g: %zu lussen",p.za,p.zb,p.mid.size());
                for (auto& l:p.mid) std::fprintf(stderr," %zu",l.size());
                std::fprintf(stderr,"\n");
            }
        // Hoekpunten en hun krommen; stukken aan de plakeinden.
        struct Rand { std::vector<std::vector<El>> onder,boven; std::vector<std::vector<Kromme>> kr; };
        std::vector<Rand> randen(plakken.size());
        std::map<long long,std::vector<Q>> punten; // per hoogte (als sleutel afgerond)
        // De hoogte als sleutel: de index van haar grenshoogte (de grenzen van de plakken, binnen tolz samengenomen).
        // Een afgeronde hoogte (vroeger op 1e-9 van de maat) nam twee grenzen samen die dichter bij elkaar liggen dan dat
        // raster maar verder dan tolz (een dunne plak), en knipte dan randen op de hoekpunten van de andere hoogte.
        std::vector<double> sleutelhoogten;
        for (auto& p:plakken) { sleutelhoogten.push_back(p.za); sleutelhoogten.push_back(p.zb); }
        std::stable_sort(sleutelhoogten.begin(),sleutelhoogten.end());
        {
            std::vector<double> samen;
            for (double z:sleutelhoogten) if (samen.empty() || z-samen.back()>tolz) samen.push_back(z);
            sleutelhoogten=samen;
        }
        auto hsleutel=[&](double z) {
            auto it=std::lower_bound(sleutelhoogten.begin(),sleutelhoogten.end(),z-tolz);
            eis(it!=sleutelhoogten.end() && std::abs(*it-z)<=tolz,"offset: hoogte buiten de grenzen van de plakken");
            return (long long)(it-sleutelhoogten.begin());
        };
        for (std::size_t q=0;q<plakken.size();++q) {
            auto& p=plakken[q];
            auto& rd=randen[q];
            p.hoek.resize(p.mid.size());
            for (std::size_t l=0;l<p.mid.size();++l) {
                const auto& lus=p.mid[l];
                const std::size_t n=lus.size();
                if (n==1) {
                    // Een volle cirkel: een band zonder hoekpunten (aan een einde misschien een punt).
                    rd.kr.emplace_back();
                    auto& on=rd.onder.emplace_back();
                    auto& bo=rd.boven.emplace_back();
                    for (int z2=0;z2<2;++z2) {
                        double z=z2?p.zb:p.za;
                        El r=U.element(lus[0].sleutel,z);
                        El e=lus[0].om?r.keer():r;
                        eis(!e.boog || std::abs(std::abs(e.dh)-2*pi)<1e-9,"offset: lus van één stuk zonder volle cirkel");
                        (z2?bo:on).push_back(e.boog?e:lijnstuk(e.a,e.a));
                        if (e.boog) punten[hsleutel(z)].push_back(e.a);
                    }
                    continue;
                }
                for (std::size_t k=0;k<n;++k) p.hoek[l].push_back(maak_hoek(lus[k],lus[(k+1)%n],p.zm,p.za,p.zb));
                auto& kr=rd.kr.emplace_back();
                for (std::size_t k=0;k<n;++k) kr.push_back(hoekkromme(p.hoek[l][k],p.za,p.zb));
                auto& on=rd.onder.emplace_back();
                auto& bo=rd.boven.emplace_back();
                for (std::size_t k=0;k<n;++k) {
                    for (int z2=0;z2<2;++z2) {
                        double z=z2?p.zb:p.za;
                        Q A=punt(p.hoek[l][(k+n-1)%n],z),B=punt(p.hoek[l][k],z);
                        punten[hsleutel(z)].push_back(A);
                        El r=U.element(lus[k].sleutel,z);
                        El e=(lus[k].om?r.keer():r);
                        El s;
                        if (lengte(A-B)<=tolp) s=lijnstuk(A,A);
                        else if (!e.boog) { s=lijnstuk(A,B); s.sleutel=lus[k].sleutel; s.om=lus[k].om; }
                        else { s=e.deel(A,B); }
                        (z2?bo:on).push_back(s);
                    }
                }
            }
        }
        // Kappen: symmetrisch verschil van de doorsneden net onder en net boven elke grenshoogte.
        std::vector<rolbal::Stuk> stukken;
        std::vector<double> grenzen;
        for (auto& p:plakken) { grenzen.push_back(p.za); grenzen.push_back(p.zb); }
        std::stable_sort(grenzen.begin(),grenzen.end());
        std::vector<double> gh;
        for (double z:grenzen) if (gh.empty() || z-gh.back()>tolz) gh.push_back(z);
        auto echt=[&](const El& e) { return e.lengte()>tolp; };
        struct Kap { double z; std::vector<std::pair<std::vector<Lus>,bool>> vlakken; };
        std::vector<Kap> kappen;
        for (double z:gh) {
            Lus onder,boven;
            for (std::size_t q=0;q<plakken.size();++q) {
                if (std::abs(plakken[q].zb-z)<=tolz) for (auto& l:randen[q].boven) for (auto& e:l) if (echt(e)) onder.push_back(e);
                if (std::abs(plakken[q].za-z)<=tolz) for (auto& l:randen[q].onder) for (auto& e:l) if (echt(e)) boven.push_back(e);
            }
            std::vector<El> rauw=onder;
            rauw.insert(rauw.end(),boven.begin(),boven.end());
            if (rauw.empty()) continue;
            std::vector<Lus> O{onder},B{boven};
            Kap kap{z,{}};
            for (int soort=0;soort<2;++soort) {
                auto st=orden(rauw,[&](Q x) {
                    bool o=binnen(O,x),b=binnen(B,x);
                    return soort==0?(o && !b):(b && !o);
                },tol,proef);
                if (st.empty()) continue;
                for (auto& e:st) { punten[hsleutel(z)].push_back(e.a); punten[hsleutel(z)].push_back(e.b); }
                auto ls=lussen(st,tol);
                // Buitenlussen (linksom) met hun gaten.
                std::vector<std::size_t> buiten;
                for (std::size_t i=0;i<ls.size();++i) if (oppervlak(ls[i])>0) buiten.push_back(i);
                std::vector<std::vector<Lus>> vl(buiten.size());
                for (std::size_t b=0;b<buiten.size();++b) vl[b].push_back(ls[buiten[b]]);
                for (std::size_t i=0;i<ls.size();++i) {
                    if (oppervlak(ls[i])>0) continue;
                    Q x=ls[i].front().punt(.5);
                    std::size_t beste=buiten.size();
                    double opp=1e300;
                    for (std::size_t b=0;b<buiten.size();++b) {
                        double a=oppervlak(ls[buiten[b]]);
                        if (a<opp && binnen({ls[buiten[b]]},x)) { opp=a; beste=b; }
                    }
                    eis(beste<buiten.size(),"offset: gat in een kap zonder buitenlus");
                    vl[beste].push_back(ls[i]);
                }
                for (auto& v:vl) kap.vlakken.push_back({v,soort==0});
            }
            kappen.push_back(std::move(kap));
        }
        // Een volle cirkel blijft nooit één gesloten rand (naaien herkent haar richting niet): in tweeën.
        auto gesplitst=[&](const El& e,double z) {
            std::vector<El> uit;
            for (auto& d:splits(e,punten[hsleutel(z)],tolp)) {
                if (!(d.boog && std::abs(std::abs(d.dh)-2*pi)<1e-9)) { uit.push_back(d); continue; }
                Q m=d.punt(.5);
                El x=d,y=d;
                x.b=m; x.dh=d.dh/2;
                y.a=m; y.h0=d.h0+d.dh/2; y.dh=d.dh/2;
                uit.push_back(x); uit.push_back(y);
            }
            return uit;
        };
        for (auto& kap:kappen) for (auto& [ls,boven]:kap.vlakken) {
            rolbal::Stuk s;
            s.d.soort=Drager::vlak; s.d.o=L.drie({0,0},kap.z); s.d.z=L.a; s.d.x=L.e1;
            s.zin=boven;
            for (auto& l:ls) {
                auto& lus=s.lussen.emplace_back();
                std::vector<Kromme> k;
                for (auto& e:l) for (auto& d:gesplitst(e,kap.z)) k.push_back(kromme3(d,kap.z));
                if (!boven) {
                    std::reverse(k.begin(),k.end());
                    for (auto& x:k) x=nurbs::keer(x);
                }
                lus=k;
            }
            stukken.push_back(std::move(s));
        }
        // Stroken.
        for (std::size_t q=0;q<plakken.size();++q) {
            auto& p=plakken[q];
            auto& rd=randen[q];
            for (std::size_t l=0;l<p.mid.size();++l) {
                const auto& lus=p.mid[l];
                const std::size_t n=lus.size();
                for (std::size_t k=0;k<n;++k) {
                    rolbal::Stuk s;
                    s.d=U.drager(lus[k].sleutel);
                    Q m2=lus[k].punt(.5);
                    P m3=L.drie(m2,p.zm),N;
                    s.d.voet(m3,N,m3);
                    s.zin=vrij11::dot(N,L.richting(rechts(lus[k].raak(.5))))>0;
                    if (n==1) {
                        if (echt(rd.onder[l][0])) {
                            auto& kl=s.lussen.emplace_back();
                            for (auto& d:gesplitst(rd.onder[l][0],p.za)) kl.push_back(kromme3(d,p.za));
                        }
                        if (echt(rd.boven[l][0])) {
                            auto& kl=s.lussen.emplace_back();
                            auto bo=gesplitst(rd.boven[l][0],p.zb);
                            for (auto i=bo.size();i>0;--i) kl.push_back(kromme3(bo[i-1].keer(),p.zb));
                        }
                        stukken.push_back(std::move(s));
                        continue;
                    }
                    nurbs::Lus k3;
                    if (echt(rd.onder[l][k])) for (auto& d:gesplitst(rd.onder[l][k],p.za)) k3.push_back(kromme3(d,p.za));
                    k3.push_back(rd.kr[l][k]);
                    if (echt(rd.boven[l][k])) {
                        auto bo=gesplitst(rd.boven[l][k],p.zb);
                        for (auto i=bo.size();i>0;--i) k3.push_back(kromme3(bo[i-1].keer(),p.zb));
                    }
                    k3.push_back(nurbs::keer(rd.kr[l][(k+n-1)%n]));
                    s.lussen.push_back(std::move(k3));
                    stukken.push_back(std::move(s));
                }
            }
        }
        if (omgeving_gezet("WKERN_OFFSET_SPOOR"))
            for (std::size_t i=0;i<stukken.size();++i) {
                const auto& s=stukken[i];
                try { (void)rolbal::lichaam(rolbal::naai({s})); }
                catch (const std::exception& x) {
                    std::fprintf(stderr,"vlak %zu soort %d zin %d o(%g,%g,%g) z(%g,%g,%g) r %g R %g: %s\n",i,int(s.d.soort),int(s.zin),
                                 s.d.o.x,s.d.o.y,s.d.o.z,s.d.z.x,s.d.z.y,s.d.z.z,s.d.r,s.d.R,x.what());
                    for (auto& l:s.lussen) for (auto& k:l) {
                        P a=k(0),b=k(1),m=k(.5);
                        std::fprintf(stderr,"   g%d (%.6g,%.6g,%.6g)->(%.6g,%.6g,%.6g) m(%.6g,%.6g,%.6g)\n",k.g,a.x,a.y,a.z,b.x,b.y,b.z,m.x,m.y,m.z);
                    }
                }
            }
        Romp r=rolbal::naai(stukken);
        r.afwijking=afwijking;
        // Elke rand eenmaal in elke richting.
        std::vector<int> heen(r.randen.size()),terug(r.randen.size());
        for (auto& v:r.vlakken) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
        int fout=0;
        for (std::size_t i=0;i<r.randen.size();++i) if (heen[i]!=1 || terug[i]!=1) {
            ++fout;
            if (omgeving_gezet("WKERN_OFFSET_SPOOR")) {
                P a=r.punten[r.randen[i].a],b=r.punten[r.randen[i].b];
                std::fprintf(stderr,"rand %zu heen %d terug %d (%g,%g,%g)-(%g,%g,%g)\n",i,heen[i],terug[i],a.x,a.y,a.z,b.x,b.y,b.z);
            }
        }
        if (fout && !dun.empty()) throw NietOndersteund(dun);
        if (fout) throw NietOndersteund("offset: schil niet gesloten ("+std::to_string(fout)+" randen)");
        // Meer dan één samenhangend deel (een offset die het lichaam splitst): losse lichamen.
        std::vector<std::size_t> groep(r.vlakken.size()),eerste(r.randen.size(),r.vlakken.size());
        for (std::size_t j=0;j<groep.size();++j) groep[j]=j;
        auto vind=[&](std::size_t i) { while (groep[i]!=i) i=groep[i]; return i; };
        for (std::size_t j=0;j<r.vlakken.size();++j) for (auto& l:r.vlakken[j].lussen) for (int id:l) {
            auto& e=eerste[std::size_t(std::abs(id)-1)];
            if (e==r.vlakken.size()) e=j; else groep[vind(j)]=vind(e);
        }
        for (std::size_t j=0;j<groep.size();++j) if (vind(j)!=vind(0)) r.delen=true;
        // Een holte (een deel dat binnen een ander ligt) zou een eigen lichaam worden: weigeren. Een holte
        // heeft als hoogste kap een vlak dat naar beneden kijkt.
        if (r.delen) {
            std::map<std::size_t,std::pair<double,bool>> top;
            for (std::size_t j=0;j<r.vlakken.size();++j) {
                const auto& v=r.vlakken[j];
                if (v.d.soort!=Drager::vlak || std::abs(vrij11::dot(eenheid(v.d.z),L.a))<.5) continue;
                const double z=L.hoogte(v.d.o);
                const bool op=(vrij11::dot(v.d.z,L.a)>0)==v.zin;
                auto [it,nieuw]=top.insert({vind(j),{z,op}});
                if (!nieuw && z>it->second.first) it->second={z,op};
            }
            for (std::size_t j=0;j<groep.size();++j) {
                auto it=top.find(vind(j));
                eis(it!=top.end(),"offset: los deel zonder bovenkap");
                eis(it->second.second,"offset: het resultaat heeft een gesloten holte (BREP_WITH_VOIDS): nog niet ondersteund");
            }
        }
        return r;
    }
};

// Het vlak van de romp door punt p (binnen 1e-6 van de maat), anders -1.
int vind_vlak(const Romp& r,P p) {
    const double maat=std::max(1.,r.maat()),grens=1e-6*maat;
    int beste=-1;
    double bd=1e300;
    for (std::size_t f=0;f<r.vlakken.size();++f) {
        const auto& v=r.vlakken[f];
        P n;
        double d=norm(v.d.voet(p,n,p)-p);
        if (d>grens) continue;
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (auto& l:v.lussen) for (int id:l) {
            const auto& e=r.randen[std::abs(id)-1];
            for (int i=0;i<=8;++i) {
                P x=e.k(i/8.);
                lo={std::min(lo.x,x.x),std::min(lo.y,x.y),std::min(lo.z,x.z)};
                hi={std::max(hi.x,x.x),std::max(hi.y,x.y),std::max(hi.z,x.z)};
            }
        }
        if (p.x<lo.x-grens || p.y<lo.y-grens || p.z<lo.z-grens || p.x>hi.x+grens || p.y>hi.y+grens || p.z>hi.z+grens) continue;
        if (d<bd) { bd=d; beste=int(f); }
    }
    return beste;
}
// Een rand van een kap als vlak element.
El vlak_element(const Lagen& L,const Kromme& k,double tol) {
    Q A=L.twee(k(0)),B=L.twee(k(1)),M=L.twee(k(.5));
    if (lengte(A-B)>tol && std::abs(kruis(B-A,M-A))<=tol*lengte(B-A)) return lijnstuk(A,B);
    Q p=A,q=M,s=B;
    if (lengte(A-B)<=tol) { q=L.twee(k(1./3)); s=L.twee(k(2./3)); }
    double d=2*kruis(q-p,s-p);
    eis(std::abs(d)>1e-300,"schil: rand van een kap is geen lijn of boog");
    Q u=q-p,w=s-p;
    double uu=dot(u,u),ww=dot(w,w);
    Q c{p.x+(w.y*uu-u.y*ww)/d,p.y+(u.x*ww-w.x*uu)/d};
    return cirkelboog(c,lengte(A-c),A,B,kruis(q-p,s-q)>0?1:-1);
}
}

Romp bouw(const Uitdr& U,const Lagen& L) { return Bouwer(U,L).bouw(); }

Romp offset(const Romp& r,double d) {
    eis(d!=0,"offset: afstand nul");
    std::optional<Lagen> L0;
    try { L0.emplace(lagen_uit(r)); }
    catch (const NietOndersteund&) {
        // Geen 2,5D-lichaam: groeien van een bol lichaam (noffset_bol.cpp), anders de algemene offset
        // (noffset_alg.cpp); weigert ook die, dan met beide redenen.
        if (d>0) {
            std::string reden;
            try { return bolle_offset(r,d); }
            catch (const NietOndersteund& e) { reden=e.what(); }
            try { return algemene_offset(r,d); }
            catch (const std::exception& e) { throw NietOndersteund(reden+"; algemeen: "+e.what()); }
        }
        // Krimpen: de algemene offset (het lichaam min de vegen naar binnen, de buizen om de holle ribben en de bollen
        // in hun hoeken).
        return algemene_offset(r,d);
    }
    Lagen& L=*L0;
    auto U=afstand_blad(L,std::abs(d),d<0,0);
    return bouw(*U,L);
}

Romp schil(const Romp& r,const std::vector<P>& open,double t) {
    eis(t>0,"schil: dikte moet positief zijn");
    std::optional<Lagen> L0;
    try { L0.emplace(lagen_uit(r)); }
    catch (const NietOndersteund& e) {
        // Geen 2,5D-lichaam: de algemene schil (noffset_alg.cpp), de holte als het over de open vlakken verlengde
        // lichaam gekrompen met t.
        try { return algemene_schil(r,open,t); }
        catch (const std::exception& e2) { throw NietOndersteund(std::string(e.what())+"; algemeen: "+e2.what()); }
    }
    Lagen& L=*L0;
    const double tol=1e-9*L.maat;
    // Het lichaam verlengd over elke open kap (loodrecht op de as) met 2t.
    std::vector<Laag> extra;
    for (P p:open) {
        int f=vind_vlak(r,p);
        eis(f>=0,"schil: geen vlak door een gekozen punt");
        const auto& v=r.vlakken[f];
        eis(v.d.soort==Drager::vlak && std::abs(vrij11::dot(eenheid(v.d.z),L.a))>1-1e-12,
            "schil: open vlak niet loodrecht op de as van het 2,5D-lichaam");
        const bool op=vrij11::dot(v.d.z,L.a)*(v.zin?1:-1)>0;
        const double z=L.hoogte(v.d.o);
        Laag lg;
        lg.z0=op?z:z-2*t; lg.z1=op?z+2*t:z;
        for (auto& lus:v.lussen) {
            Lus l;
            for (int id:lus) {
                const auto& e=r.randen[std::abs(id)-1];
                El x=vlak_element(L,id>0?e.k:nurbs::keer(e.k),tol);
                l.push_back(x);
            }
            if (!op) {
                Lus y;
                for (auto i=l.size();i>0;--i) y.push_back(l[i-1].keer());
                l=y;
            }
            lg.lussen.push_back(l);
            lg.vlak.push_back(std::vector<int>(l.size(),-1));
        }
        extra.push_back(std::move(lg));
    }
    // Vereniging per laag.
    Lagen V;
    V.e1=L.e1; V.e2=L.e2; V.a=L.a; V.maat=L.maat;
    std::vector<double> z;
    for (auto& l:L.lagen) { z.push_back(l.z0); z.push_back(l.z1); }
    for (auto& l:extra) { z.push_back(l.z0); z.push_back(l.z1); }
    std::stable_sort(z.begin(),z.end());
    std::vector<double> h;
    for (double x:z) if (h.empty() || x-h.back()>tol) h.push_back(x);
    for (std::size_t i=0;i+1<h.size();++i) {
        const double mid=(h[i]+h[i+1])/2;
        std::vector<const Laag*> bron;
        for (auto& l:L.lagen) if (l.z0<mid && mid<l.z1) bron.push_back(&l);
        for (auto& l:extra) if (l.z0<mid && mid<l.z1) bron.push_back(&l);
        Laag lg;
        lg.z0=h[i]; lg.z1=h[i+1];
        if (bron.size()==1) { lg.lussen=bron[0]->lussen; lg.vlak=bron[0]->vlak; }
        else if (bron.size()>1) {
            std::vector<El> rauw;
            for (auto* b:bron) for (auto& l:b->lussen) for (auto& e:l) rauw.push_back(e);
            auto st=orden(rauw,[&](Q x) { for (auto* b:bron) if (binnen(b->lussen,x)) return true; return false; },
                          1e-12*L.maat,1e-7*L.maat);
            lg.lussen=lussen(st,1e-12*L.maat);
            for (auto& l:lg.lussen) lg.vlak.push_back(std::vector<int>(l.size(),-1));
        }
        V.lagen.push_back(std::move(lg));
    }
    // Twee lagen met hetzelfde gebied na elkaar: één laag.
    auto zelfde=[&](const Laag& a,const Laag& b) {
        std::size_t na=0,nb=0;
        for (auto& l:a.lussen) na+=l.size();
        for (auto& l:b.lussen) nb+=l.size();
        if (na!=nb) return false;
        for (auto& l:a.lussen) for (auto& e:l) {
            bool ok=false;
            for (auto& m:b.lussen) for (auto& f:m)
                ok=ok || (e.boog==f.boog && lengte(e.a-f.a)<=tol && lengte(e.b-f.b)<=tol && lengte(e.punt(.5)-f.punt(.5))<=tol);
            if (!ok) return false;
        }
        return true;
    };
    std::vector<Laag> samen;
    for (auto& l:V.lagen) {
        if (!samen.empty() && zelfde(samen.back(),l)) { samen.back().z1=l.z1; continue; }
        samen.push_back(l);
    }
    V.lagen=samen;
    auto U=verschil(lichaam_blad(L,0),afstand_blad(V,t,true,1),1);
    return bouw(*U,L);
}

Romp lossing(const Romp& r,const std::vector<P>& punten,P trek,P neutraal,double graden) {
    eis(norm(trek)>0,"lossing: trekrichting nul");
    P tr=eenheid(trek);
    Lagen L=lagen_uit(r,&tr);
    const double c=vrij11::dot(tr,L.a);
    eis(std::abs(c)>1-1e-12,"lossing: trekrichting niet langs de as van het 2,5D-lichaam");
    std::vector<char> gekozen(r.vlakken.size(),0);
    for (P p:punten) {
        int f=vind_vlak(r,p);
        eis(f>=0,"lossing: geen vlak door een gekozen punt");
        const auto& v=r.vlakken[f];
        eis(!(v.d.soort==Drager::vlak && std::abs(vrij11::dot(eenheid(v.d.z),L.a))>.5),
            "lossing: een kap (loodrecht op de trekrichting) kan niet lossen");
        gekozen[f]=1;
    }
    const double k=-wis::tan(graden*pi/180)*(c>0?1:-1);
    auto U=lossing_blad(L,gekozen,k,L.hoogte(neutraal),0);
    return bouw(*U,L);
}

// De gekozen vlakken (een punt in elk), aangevuld met buren op dezelfde drager (een cilinder die de romp
// in twee helften heeft, een vlak dat in stukken ligt): de gebruiker kiest één vlak, de kern ziet er twee.
std::vector<char> kies_vlakken(const Romp& r,const std::vector<P>& punten,const char* wat) {
    std::vector<char> gekozen(r.vlakken.size(),0);
    for (P p:punten) {
        const int f=vind_vlak(r,p);
        eis(f>=0,(std::string(wat)+": geen vlak door een gekozen punt").c_str());
        gekozen[std::size_t(f)]=1;
    }
    const double tol=1e-9*std::max(1.,r.maat());
    auto zelfde=[&](const rolbal::Vlak& a,const rolbal::Vlak& b) {
        if (a.d.soort!=b.d.soort || a.zin!=b.zin) return false;
        const P za=eenheid(a.d.z),zb=eenheid(b.d.z);
        if (a.d.soort==Drager::vlak)
            return norm(za-zb)<=1e-12 && std::abs(vrij11::dot(b.d.o-a.d.o,za))<=tol;
        if (a.d.soort==Drager::cilinder) {
            const P d=b.d.o-a.d.o;
            return norm(vrij11::kruis(za,zb))<=1e-12 && std::abs(a.d.r-b.d.r)<=tol && norm(d-za*vrij11::dot(d,za))<=tol;
        }
        return false;
    };
    std::vector<std::vector<std::size_t>> bij(r.randen.size());
    for (std::size_t f=0;f<r.vlakken.size();++f) for (auto& l:r.vlakken[f].lussen) for (int id:l) bij[std::size_t(std::abs(id)-1)].push_back(f);
    for (bool meer=true;meer;) {
        meer=false;
        for (auto& rij:bij) for (std::size_t a:rij) for (std::size_t b:rij)
            if (gekozen[a] && !gekozen[b] && zelfde(r.vlakken[a],r.vlakken[b])) { gekozen[b]=1; meer=true; }
    }
    return gekozen;
}

Romp verschuif_vlakken(const Romp& r,const std::vector<P>& punten,double d) {
    eis(d!=0,"vlakken verschuiven: afstand nul");
    Lagen L=lagen_uit(r);
    const double tol=1e-9*L.maat;
    std::vector<char> wanden(r.vlakken.size(),0),kap(r.vlakken.size(),0);
    const auto keuze=kies_vlakken(r,punten,"vlakken verschuiven");
    // Een kap: vlak loodrecht op de as; zin +1 als de buitennormaal langs de as wijst.
    auto kapzin=[&](const rolbal::Vlak& v) {
        if (v.d.soort!=Drager::vlak || std::abs(vrij11::dot(eenheid(v.d.z),L.a))<=.5) return 0;
        return vrij11::dot(v.d.z,L.a)*(v.zin?1:-1)>0?1:-1;
    };
    for (std::size_t f=0;f<r.vlakken.size();++f) if (keuze[f]) (kapzin(r.vlakken[f])?kap:wanden)[f]=1;
    // Gekozen kappen: de laaggrens op hun hoogte schuift over d langs hun buitennormaal. Dat kan als alle
    // kappen op die hoogte gekozen zijn en dezelfde zin hebben (de laag erboven ligt dan binnen die eronder,
    // of omgekeerd).
    std::vector<std::pair<double,int>> grenzen;
    for (std::size_t f=0;f<r.vlakken.size();++f) if (kap[f]) {
        const double z=L.hoogte(r.vlakken[f].d.o);
        const int s=kapzin(r.vlakken[f]);
        bool nieuw=true;
        for (auto& g:grenzen) nieuw=nieuw && std::abs(g.first-z)>tol;
        if (!nieuw) continue;
        for (std::size_t h=0;h<r.vlakken.size();++h) {
            const int sh=kapzin(r.vlakken[h]);
            if (!sh || std::abs(L.hoogte(r.vlakken[h].d.o)-z)>tol) continue;
            eis(sh==s,"vlakken verschuiven: op de hoogte van een gekozen kap ligt ook een kap in de andere zin");
            eis(kap[h],"vlakken verschuiven: niet alle kappen op dezelfde hoogte gekozen");
        }
        grenzen.push_back({z,s});
    }
    for (auto [z,s]:grenzen) {
        int onder=-1,boven=-1;
        for (std::size_t j=0;j<L.lagen.size();++j) {
            if (std::abs(L.lagen[j].z1-z)<=tol) onder=int(j);
            if (std::abs(L.lagen[j].z0-z)<=tol) boven=int(j);
        }
        const double z2=z+s*d;
        eis(s>0?onder>=0:boven>=0,"vlakken verschuiven: kap niet op een laaggrens");
        if (onder>=0) eis(z2>L.lagen[std::size_t(onder)].z0+tol,"vlakken verschuiven: een laag verdwijnt");
        if (boven>=0) eis(z2<L.lagen[std::size_t(boven)].z1-tol,"vlakken verschuiven: een laag verdwijnt");
        if (onder>=0) L.lagen[std::size_t(onder)].z1=z2;
        if (boven>=0) L.lagen[std::size_t(boven)].z0=z2;
    }
    const bool wand=std::find(wanden.begin(),wanden.end(),char(1))!=wanden.end();
    auto U=wand?verschoven_blad(L,wanden,d,0):lichaam_blad(L,0);
    return bouw(*U,L);
}

Romp verwijder_vlakken(const Romp& r,const std::vector<P>& punten) {
    Lagen L=lagen_uit(r);
    const auto gekozen=kies_vlakken(r,punten,"vlakken verwijderen");
    for (std::size_t f=0;f<r.vlakken.size();++f) if (gekozen[f]) {
        const auto& v=r.vlakken[f];
        eis(!(v.d.soort==Drager::vlak && std::abs(vrij11::dot(eenheid(v.d.z),L.a))>.5),
            "vlakken verwijderen: een kap (loodrecht op de as van het 2,5D-lichaam) nog niet, alleen wanden");
    }
    auto U=zonder_blad(L,gekozen,0);
    return bouw(*U,L);
}
}
