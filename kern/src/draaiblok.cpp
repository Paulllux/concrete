// Gedraaide blokken: exacte halfruimten met bewezen goniometrie, cellen, knopen en ribben.
#include "telprofiel.h"
#include "draaiblok.h"
#include "../../frans/src/filtercontrole.h"
#include "vrij.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace wkern::vrij {
namespace {
namespace i = algebra::inhoud;
using G = Geheel;
using Q = algebra::Breuk;
using V = std::array<G,3>;
using T = std::array<Id,3>;
using R = i::Reeks;
struct Verfijn {};

Q getal(const std::string& s) {
    auto p = s.find_first_of("eE");
    auto cijfers = s.substr(0,p);
    std::int64_t e = p == s.npos ? 0 : std::stoi(s.substr(p+1));
    if ((p = cijfers.find('.')) != s.npos) {
        e -= std::int64_t(cijfers.size()-p-1);
        cijfers.erase(p,1);
    }
    if (e < -500 || e > 500) throw NietOndersteund("schaal van de draai");
    if (e >= 0) return G::lees(cijfers.append(std::size_t(e),'0'));
    return {G::lees(cijfers),G::lees("1"+std::string(std::size_t(-e),'0'))};
}

// Reductie naar [-pi/4, pi/4]. De absolute waarde van de eerstvolgende
// term begrenst de rest, ook als het argumentinterval nul bevat.
std::pair<R,R> goniometrie(const Q& graden,const R& een) {
    const auto k = (graden.t + 45*graden.n).deel_vloer(90*graden.n);
    const auto rest = graden.t - 90*k*graden.n;
    auto s = een.constante(0), c = een;
    if (rest.teken()) {
        auto x = (atan(een)*rest)/(45*graden.n);
        auto m = -(x*x);
        auto a = s = x, b = een;
        for (int j = 2;; j += 2) {
            a = a*m/(j*(j+1));
            b = b*m/(j*(j-1));
            auto klein = [](const R& r) {
                return r.c[0].l.bits() <= 2 && r.c[0].h.bits() <= 2;
            };
            if (klein(a) && klein(b)) {
                auto staart = een.constante({-3,3,G(1).schuif(een.bits)});
                s = s+staart;
                c = c+staart;
                break;
            }
            s = s+a;
            c = c+b;
        }
    }
    switch (std::stoi((k%4).tekst())) {
        case -3: case 1: return {c,-s};
        case -2: case 2: return {-s,-c};
        case -1: case 3: return {-c,s};
        default: return {s,c};
    }
}

G dot(const V& a,const V& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

struct Rotatie {
    R een;
    std::array<R,3> centrum, na;
    std::array<std::array<R,3>,3> kolom;
    std::size_t extra = 24;
    // Een geneste draaiing is het product: eerst de binnenste, dan deze. Beide met dezelfde
    // precisie, zodat de reeksen samen rekenen.
    Rotatie(const Plaatsing& draai,Maat eenheid,std::size_t bits,const V& oorsprong,std::size_t minimum=24) {
        if (!draai.binnen) { enkel(draai,eenheid,bits,oorsprong,minimum); return; }
        Plaatsing buiten=draai;
        buiten.binnen=nullptr;
        Rotatie in(*draai.binnen,eenheid,bits,V{},minimum),uit(buiten,eenheid,bits,oorsprong,minimum);
        if (in.extra!=uit.extra) {
            const auto e=(std::max)(in.extra,uit.extra);
            in=Rotatie(*draai.binnen,eenheid,bits,V{},e);
            uit=Rotatie(buiten,eenheid,bits,oorsprong,e);
        }
        een=uit.een; extra=uit.extra; centrum=in.centrum;
        for (int j=0;j<3;++j) {
            na[j]=uit.na[j];
            for (int m=0;m<3;++m) na[j]=na[j]+uit.kolom[m][j]*(in.na[m]-uit.centrum[m]);
            for (int k=0;k<3;++k) {
                kolom[k][j]=uit.kolom[0][j]*in.kolom[k][0];
                for (int m=1;m<3;++m) kolom[k][j]=kolom[k][j]+uit.kolom[m][j]*in.kolom[k][m];
            }
        }
    }
    void enkel(const Plaatsing& draai,Maat eenheid,std::size_t bits,const V& oorsprong,std::size_t minimum) {
        extra = minimum;
        auto& t = draai.getallen;
        auto mm = G(eenheid)*1000;
        std::array<Q,3> as, p, q;
        for (int k=0;k<3;++k) {
            as[k] = getal(t[k]);
            p[k] = getal(t[k+4])*mm;
            q[k] = p[k]+getal(t[k+7])*mm-oorsprong[k];
            extra = (std::max)({extra,p[k].t.bits()+24,q[k].t.bits()+24});
        }
        een = R{bits+extra,{{}}};
        een = een.constante(1);
        auto r = [&](const Q& x) { return een.constante(i::grenzen(x)); };
        // Schaal de ongenormaliseerde richting eerst naar gehele getallen.
        V a;
        for (int k=0;k<3;++k) a[k] = as[k].t*as[(k+1)%3].n*as[(k+2)%3].n;
        G norm = dot(a,a);
        if (!norm.teken()) throw std::invalid_argument("draaias nul");
        auto [s,c] = goniometrie(getal(t[3]),een);
        auto lengte = wortel(een.constante(norm));
        // R = cI + (1-c)aa'/norm + [a]x sin/sqrt(norm).
        for (int k=0;k<3;++k) {
            int u=(k+1)%3, v=(k+2)%3;
            centrum[k] = r(p[k]);
            na[k] = r(q[k]);
            auto& n = kolom[k];
            n[k] = (1-c)*(a[k]*a[k])/norm+c;
            if (!a[u].teken() && !a[v].teken()) n[k] = een;
            n[u] = (1-c)*(a[k]*a[u])/norm + (s*a[v])/lengte;
            n[v] = (1-c)*(a[k]*a[v])/norm - (s*a[u])/lengte;
        }
    }
};

struct Vlakdata {
    V n;
    G d;
    bool exact = true;
    unsigned onzeker = 0;
    std::array<double,4> snel{};
    // De vergelijking kan in een bepaald punt toch exact zijn. Op de
    // draaias verdwijnen bijvoorbeeld alle termen met sinus en cosinus.
    bool vast(const V& x) const {
        if (onzeker&8) return false;
        for (int j=0;j<3;++j) if ((onzeker&(1u<<j)) && x[j].teken()) return false;
        return true;
    }
};

V kruis(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
G det(const V& a,const V& b,const V& c) { return dot(a,kruis(b,c)); }

// De vaste namen van twee vlakken indexeren hun snijlijn. Controleer
// ook alle nominale coëfficiënten. De insluiting blijft die van de
// huidige kaart. Een ander rooster of een verplaatst vlak is dus veilig.
struct Paar {
    Id i=geen,j=geen;
    V n,m,richting,moment;
    G d,e;
};
const Paar& snijlijn(Id i,Id j,const Vlakdata& a,const Vlakdata& b) {
    static thread_local std::array<std::unique_ptr<Paar>,256> paren;
    auto& p=paren[(std::size_t(j)*(j-1)/2+i)%paren.size()];
    if (!p) p=std::make_unique<Paar>();
    auto gelijk=[](const V& x,const V& y) {
        return !vergelijk(x[0],y[0]) && !vergelijk(x[1],y[1]) && !vergelijk(x[2],y[2]);
    };
    if (p->i!=i || p->j!=j || !gelijk(p->n,a.n) || !gelijk(p->m,b.n)) {
        p->i=i; p->j=j;
        p->n=a.n; p->m=b.n;
        p->richting=kruis(a.n,b.n);
    } else if (!vergelijk(p->d,a.d) && !vergelijk(p->e,b.d)) return *p;
    p->d=a.d; p->e=b.d;
    for (int k=0;k<3;++k) p->moment[k]=a.d*b.n[k]-b.d*a.n[k];
    return *p;
}

struct Puntdata {
    T basis;
    V x;
    G w;
    bool exact;
    // Niet berekende tekens zijn 2. Het teken is dat van n.X-d.
    std::vector<signed char> teken;
    std::array<double,4> snel{};
};

struct Kaart {
    const std::vector<Bewerking>& ops;
    V oorsprong;
    std::vector<Vlakdata> vlak;
    std::vector<Id> nummer;
    std::vector<int> richting;
    std::size_t bits;
    G D, dw, dx, zijfout;
    double zijmarge;

    Kaart(const std::vector<Bewerking>& invoer,std::size_t p)
        : ops(invoer), vlak(6*ops.size()), nummer(vlak.size()), richting(vlak.size(),1),
          bits(p), D(G(1).schuif(p)) {
        for (int j=0;j<3;++j) oorsprong[j] = G(ops[0].hoek[j])+ops[0].maten[j]/2;
        // Neem een draaicentrum op het rooster als lokale oorsprong.
        // Gedeelde hoekpunten en ribben op de as behouden zo hun nulcoördinaten.
        for (const auto& op:ops) if (op.draai) {
            const auto& t=op.draai->getallen;
            V o;
            bool heel=true;
            for (int j=0;j<3;++j) {
                auto a=(getal(t[j+4])+getal(t[j+7]))*(G(op.eenheid)*1000);
                heel &= a.n.bits()==1;
                o[j]=a.t;
            }
            if (heel) { oorsprong=std::move(o); break; }
        }
        for (Id j=0;j<ops.size();++j) vlakken(j);
        std::iota(nummer.begin(),nummer.end(),Id(0));
        std::size_t lengte = p;
        for (Id j=0;j<vlak.size();++j) {
            auto& f=vlak[j];
            f.snel={f.n[0].benadering(),f.n[1].benadering(),f.n[2].benadering(),f.d.benadering()};
            lengte = (std::max)(lengte,vlak[j].d.bits());
            for (Id k=0;k<j;++k) if (nummer[k]==k) {
                if (auto z = samen(j,k)) {
                    nummer[j] = k;
                    richting[j] = z;
                    break;
                }
            }
        }
        // |n_i| <= D en |d| <= L = 2^lengte. Elk getal verschilt ten
        // hoogste één van zijn gehele benadering. In een determinant van
        // orde m geeft telescoperen per product hoogstens m! m termen.
        dw = G(18).schuif(2*p);
        dx = G(18).schuif(p+lengte);
        zijfout = G(96).schuif(2*p+lengte);
        // De homogene puntvector van drie vlakken heeft bij 224 bits
        // doorgaans al meer dan 672 bits. Schaal alle vier componenten
        // en de absolute zijfout met dezelfde positieve macht van twee.
        zijmarge=zijfout.benadering()*0x1p-512;
    }

    int samen(Id a,Id b) const {
        auto& A = vlak[a]; auto& B = vlak[b];
        if (A.exact && B.exact) {
            int z = dot(A.n,B.n).teken();
            if (!z || vergelijk(A.d,z*B.d)) return 0;
            for (int k=0;k<3;++k) if (vergelijk(A.n[k],z*B.n[k])) return 0;
            return z;
        }
        auto& x = ops[a/6]; auto& y = ops[b/6];
        auto k = (a%6)/2;
        if (k != (b%6)/2 || !x.draai || !y.draai || !(*x.draai==*y.draai))
            return 0;
        return !vergelijk(G(x.hoek[k])+(a%2?x.maten[k]:0),G(y.hoek[k])+(b%2?y.maten[k]:0));
    }

    void vlakken(Id op) {
        const auto& b = ops[op];
        if (!b.draai) {
            for (int j=0;j<6;++j) {
                auto& f = vlak[op*6+j];
                f.n[j/2] = D;
                f.d = (G(b.hoek[j/2])-oorsprong[j/2]+(j%2?b.maten[j/2]:0)).schuif(bits);
            }
            return;
        }
        Rotatie rot(*b.draai,b.eenheid,bits,oorsprong);
        const auto extra=rot.extra;
        for (int k=0;k<3;++k) {
            const auto& n=rot.kolom[k];
            auto d = rot.een.constante(b.hoek[k])-rot.centrum[k];
            for (int h=0;h<3;++h) d = d+n[h]*rot.na[h];
            for (int j=0;j<2;++j) {
                auto& f = vlak[op*6+2*k+j];
                auto neem = [&](const R& x,int index) {
                    const auto& m = x.c[0];
                    auto laag = m.l.rechts_vloer(extra);
                    auto hoog = -(-m.h).rechts_vloer(extra);
                    if (vergelijk(laag,hoog)) {
                        f.exact = false;
                        f.onzeker |= 1u<<index;
                        if (vergelijk(hoog-laag,2)>0) throw Verfijn{};
                    }
                    return (laag+hoog).rechts_vloer(1);
                };
                for (int h=0;h<3;++h) {
                    auto y = neem(n[h],h);
                    f.n[h] = vergelijk(y,D)>0 ? D : vergelijk(y,-D)<0 ? -D : y;
                }
                f.d = neem(j ? d+b.maten[k] : d,3);
            }
        }
    }

    Puntdata punt(T basis) const {
        auto& a = vlak[basis[0]]; auto& b = vlak[basis[1]]; auto& c = vlak[basis[2]];
        auto& lijn=snijlijn(basis[0],basis[1],a,b);
        Puntdata p{basis,kruis(lijn.moment,c.n),dot(lijn.richting,c.n),a.exact && b.exact && c.exact,
            std::vector<signed char>(vlak.size(),2)};
        if (!p.w.teken() || (!p.exact && vergelijk(absoluut(p.w),dw)<=0)) throw Verfijn{};
        for (int j=0;j<3;++j) {
            p.x[j] += lijn.richting[j]*c.d;
            if (p.w.teken()<0) p.x[j] = -p.x[j];
        }
        if (p.w.teken()<0) p.w = -p.w;
        p.snel={p.x[0].benadering()*0x1p-512,p.x[1].benadering()*0x1p-512,
                p.x[2].benadering()*0x1p-512,p.w.benadering()*0x1p-512};
        if (!p.exact) p.exact=a.vast(p.x) && b.vast(p.x) && c.vast(p.x);
        for (Id j:basis) p.teken[j] = 0;
        return p;
    }

    int teken(Puntdata& p,Id d) const {
        if (p.teken[d]!=2) return p.teken[d];
        auto& f = vlak[d];
        auto s=frans::kern::vlak(p.snel.data(),p.snel[3],f.snel.data(),f.snel[3],0,false,zijmarge);
        if (s.teken!=2) {
            WK_EXACT(s.teken,(dot(f.n,p.x)-f.d*p.w).teken());
            WK_TEL(blok,semi);
            p.teken[d]=static_cast<signed char>(s.teken);
            return s.teken;
        }
        WK_TEL(blok,geheel);
        G x = dot(f.n,p.x)-f.d*p.w;
        if (vergelijk(absoluut(x),zijfout)<=0 && !(p.exact && f.vast(p.x))) throw Verfijn{};
        p.teken[d] = static_cast<signed char>(x.teken());
        return x.teken();
    }
};

struct Cel {
    std::vector<Id> ring;
    std::vector<signed char> zijde;
};

struct Opdeling {
    const Kaart& k;
    BRep b;
    std::map<T,Id> index;
    std::vector<Puntdata> punten;
    std::vector<Id> herkomst;
    std::map<std::array<Id,2>,Id> los;

    explicit Opdeling(const Kaart& kaart) : k(kaart) { punten.reserve(64); }

    Id punt(T vlakken) {
        std::stable_sort(vlakken.begin(),vlakken.end());
        auto [it,nieuw] = index.emplace(vlakken,Id(punten.size()));
        if (!nieuw) return it->second;
        auto p = k.punt(vlakken);
        if (p.exact) for (Id j=0;j<punten.size();++j) {
            auto& q = punten[j];
            if (!q.exact) continue;
            bool gelijk = true;
            for (int a=0;a<3 && gelijk;++a) {
                auto s=frans::kern::langs(p.snel[a],p.snel[3],q.snel[a],q.snel[3]);
                if (s.teken!=2) {
                    WK_EXACT(s.teken,(p.x[a]*q.w-q.x[a]*p.w).teken());
                    WK_TEL(blokgelijk,semi);
                    gelijk=false;
                    break;
                }
                WK_TEL(blokgelijk,geheel);
                gelijk = !vergelijk(p.x[a]*q.w,q.x[a]*p.w);
            }
            if (gelijk) {
                for (Id f:vlakken) q.teken[f]=0;
                return it->second = j;
            }
        }
        punten.push_back(std::move(p));
        return it->second;
    }

    // Knip langs alle vlakken, ook hun verlengden. Zo krijgen twee
    // buurcellen op een doorlopende zijde exact dezelfde deelribben.
    void knip(std::vector<Cel>& cellen,Id f,Id d) {
        auto n = cellen.size();
        for (std::size_t j=0;j<n;++j) {
            auto& c = cellen[j];
            bool plus=false,min=false;
            for (auto v:c.ring) {
                int s = k.teken(punten[v],d);
                plus |= s>0; min |= s<0;
            }
            if (!plus || !min) {
                if (!plus && !min) throw NietOndersteund("dubbel vlak");
                c.zijde[d] = plus ? 1 : -1;
                continue;
            }
            Cel r{{},c.zijde};
            std::vector<Id> links;
            Id x = c.ring.back();
            for (auto y:c.ring) {
                auto& a = punten[x]; auto& z = punten[y];
                int sx=a.teken[d], sy=z.teken[d];
                if (sx*sy<0) {
                    // De eindpunten delen het dragende vlak f en de
                    // begrenzer h van deze rechte ribbe.
                    Id h=0;
                    while (h<a.teken.size() && (h==f || a.teken[h] || z.teken[h])) ++h;
                    if (h==a.teken.size()) throw std::logic_error("ribbe zonder begrenzer");
                    Id m=punt({f,h,d});
                    links.push_back(m);
                    r.ring.push_back(m);
                }
                if (sy<=0) links.push_back(y);
                if (sy>=0) r.ring.push_back(y);
                x=y;
            }
            c.ring=std::move(links);
            c.zijde[d]=-1;
            r.zijde[d]=1;
            cellen.push_back(std::move(r));
        }
    }

    void grens(Id bron,const Cel& c) {
        Id f=k.nummer[bron];
        bool links=false,rechts=false;
        bool linksdeel=true,rechtsdeel=true;
        Soort soort=Soort::basis;
        for (Id j=0;j<k.ops.size();++j) {
            bool l=true,r=true;
            Id zijde=geen;
            for (Id a=6*j;a<6*j+6;++a) {
                auto z=k.richting[a]*(a%2?1:-1);
                if (k.nummer[a]==f) {
                    zijde=a;
                    l &= z>0; r &= z<0;
                } else if (z*c.zijde[k.nummer[a]]>0) {
                    l=r=false;
                    break;
                }
            }
            // Eén eigenaar voor geheel of deels samenvallende vlakken.
            if (zijde<bron && (l||r)) return;
            // Eerst de doorsnede aan elke kant, dan de buitenbewerking.
            if (k.ops[j].soort!=Soort::doorsnede) {
                soort=k.ops[j].soort;
                linksdeel=rechtsdeel=true;
            }
            linksdeel&=l; rechtsdeel&=r;
            if (j+1<k.ops.size() && k.ops[j+1].soort==Soort::doorsnede) continue;
            switch (soort) {
                case Soort::basis: case Soort::plus: links|=linksdeel; rechts|=rechtsdeel; break;
                case Soort::min: links&=!linksdeel; rechts&=!rechtsdeel; break;
                case Soort::snij: links&=linksdeel; rechts&=rechtsdeel; break;
                default: throw std::logic_error("onbekende blokbewerking");
            }
        }
        if (links==rechts) return;
        int zin=links?1:-1;
        Id v=Id(b.vlakken.size()), l=Id(b.lussen.size()), start=Id(b.halfribben.size());
        b.vlakken.push_back({{-1,0,{},{},f},zin,geen,{l}});
        herkomst.push_back(bron);
        b.lussen.push_back({start,v});
        Id n=Id(c.ring.size());
        auto op = [&](Id j) { return c.ring[zin==k.richting[bron] ? j%n : (n-j)%n]; };
        for (Id j=0;j<n;++j) {
            Id x=op(j), y=op(j+1), h=start+j;
            b.halfribben.push_back({x,start+(j+1)%n,geen,l,geen});
            auto it=los.find({y,x});
            if (it==los.end()) {
                if (!los.emplace(std::array<Id,2>{x,y},h).second)
                    throw NietOndersteund("meervoudige blokrand");
            } else {
                Id t=it->second, e=Id(b.ribben.size());
                los.erase(it);
                b.ribben.push_back({x,y,h,t,{-1}});
                b.halfribben[t].tegen=h;
                b.halfribben[h].tegen=t;
                b.halfribben[t].ribbe=b.halfribben[h].ribbe=e;
            }
        }
    }

    void verdeel(Id bron) {
        Id op=bron/6, as=(bron%6)/2, f=k.nummer[bron];
        Id u=6*op+2*((as+1)%3), v=6*op+2*((as+2)%3);
        Cel c{{},std::vector<signed char>(k.vlak.size(),2)};
        for (int a:{0,1,3,2})
            c.ring.push_back(punt({f,k.nummer[u+(a&1)],k.nummer[v+(a>>1)]}));
        for (Id a=6*op;a<6*op+6;++a)
            c.zijde[k.nummer[a]]=static_cast<signed char>(a==bron?0:k.richting[a]*(a%2?-1:1));
        std::vector<Cel> cellen;
        cellen.push_back(std::move(c));
        for (Id j=0;j<k.vlak.size();++j)
            if (k.nummer[j]==j && cellen.front().zijde[j]==2) knip(cellen,f,j);
        for (auto& cel:cellen) grens(bron,cel);
    }

    std::vector<T> sluit() {
        for (Id d=0;d<k.vlak.size();++d) verdeel(d);
        if (!los.empty()) throw std::logic_error("open veelvlak");
        auto& h=b.halfribben;
        std::vector<bool> bezocht(h.size());
        std::vector<T> lijst;
        for (Id j=0;j<h.size();++j) if (!bezocht[j]) {
            Id a=j, x=h[j].begin;
            do {
                if (bezocht[a] || h[a].begin!=x) throw std::logic_error("gebroken knoopwaaier");
                bezocht[a]=true;
                h[a].begin=Id(lijst.size());
                a=h[h[a].tegen].volgende;
            } while (a!=j);
            lijst.push_back(punten[x].basis);
        }
        for (auto& e:b.ribben) {
            e.a=h[e.heen].begin;
            e.b=h[e.terug].begin;
        }
        for (Id j=0;j<b.vlakken.size();++j) if (b.vlakken[j].schil==geen) {
            Id s=Id(b.schillen.size());
            auto& rij=b.schillen.emplace_back().vlakken;
            b.vlakken[j].schil=s;
            rij.push_back(j);
            for (std::size_t m=0;m<rij.size();++m) {
                Id start=b.lussen[b.vlakken[rij[m]].lussen[0]].begin, a=start;
                do {
                    Id t=b.lussen[h[h[a].tegen].lus].vlak;
                    if (b.vlakken[t].schil==geen) {
                        b.vlakken[t].schil=s;
                        rij.push_back(t);
                    }
                    a=h[a].volgende;
                } while (a!=start);
            }
        }
        return lijst;
    }
};

// Projecteer de exacte driesneden op één fijn rooster voor alle
// determinantproducten. Fout is de straal van het coördinateninterval,
// uitgedrukt in eenheden van dit rooster.
struct Rooster {
    std::vector<V> x;
    G fout, maximum;
    std::size_t p;
    V oorsprong;

    Rooster(const Kaart& k,const Polytoop& poly,std::size_t bits,const Opdeling* bron=nullptr)
        : p(bits), oorsprong(k.oorsprong) {
        x.reserve(poly.knopen.size());
        for (auto basis:poly.knopen) {
            if (bron) voeg(k,bron->punten[bron->index.at(basis)]);
            else voeg(k,k.punt(basis));
        }
    }

    void voeg(const Kaart& k,const Puntdata& q) {
        auto& a=x.emplace_back();
        G m;
        bool heel=true;
        for (int j=0;j<3;++j) {
            auto t=q.x[j].schuif(p);
            a[j]=t.deel_vloer(q.w);
            if (q.exact && vergelijk(a[j]*q.w,t)) heel=false;
            if (vergelijk(absoluut(a[j]),m)>0) m=absoluut(a[j]);
        }
        // |(X+dX)/(W+dW) - X/W| <= (|dX|+|X/W||dW|)/(W-|dW|).
        G r=q.exact ? (heel?0:1) :
            2+(k.dx.schuif(p)+(m+1)*k.dw)/(q.w-k.dw);
        if (vergelijk(r,fout)>0) fout=r;
        if (vergelijk(m,maximum)>0) maximum=m;
    }

    i::Grenzen flux(const std::vector<T>& lussen) const {
        G zes;
        for (const auto& t:lussen) zes += det(x[t[0]],x[t[1]],x[t[2]]);
        auto m=maximum+fout;
        auto e=18*G(std::int64_t(lussen.size()))*fout*m*m;
        return {zes-e,zes+e,G(6).schuif(3*p)};
    }

    Net net(const std::vector<T>& lussen) const {
        Net n;
        n.monsters.resize(x.size());
        n.driehoeken=lussen;
        G d=G(1).schuif(p);
        std::vector<Id> rij(x.size());
        std::iota(rij.begin(),rij.end(),Id(0));
        for (int j=0;j<3;++j) {
            auto o=oorsprong[j].schuif(p);
            std::stable_sort(rij.begin(),rij.end(),[&](Id a,Id b) {
                return vergelijk(x[a][j],x[b][j])<0;
            });
            // Afzonderlijke posities op dunne stroken blijven ook na de
            // eenheidsomzetting in de weergave onderscheidbaar.
            Id vorige=geen;
            for (Id a:rij) {
                double y=rond_af(o+x[a][j],d);
                if (vorige!=geen) {
                    double z=n.monsters[vorige][j];
                    if (!vergelijk(x[a][j],x[vorige][j])) y=z;
                    else for (int i=0;i<3;++i) {
                        z=std::nextafter(z,INFINITY);
                        y=(std::max)(y,z);
                    }
                }
                n.monsters[a][j]=y;
                vorige=a;
            }
        }
        return n;
    }
};

struct Rand {
    std::vector<T> driehoeken;
    Rooster rooster;
    std::size_t werkbits;

    Rand(const Kaart& k,const Polytoop& poly,Opdeling& sneden)
        : rooster(k,poly,k.bits-96,&sneden), werkbits(k.bits) {
        auto& b=sneden.b;
        const auto& h=b.halfribben;
        for (auto& s:b.schillen) {
            std::vector<T> rij;
            for (Id f:s.vlakken) {
                const auto a=b.lussen[b.vlakken[f].lussen[0]].begin;
                auto j=h[a].volgende;
                while (h[j].volgende!=a) {
                    rij.push_back({h[a].begin,h[j].begin,h[h[j].volgende].begin});
                    j=h[j].volgende;
                }
            }
            auto v=rooster.flux(rij);
            if (v.laag.teken()<=0 && v.hoog.teken()>=0) throw Verfijn{};
            s.holte=v.hoog.teken()<0;
            driehoeken.insert(driehoeken.end(),rij.begin(),rij.end());
        }
    }

    i::Grenzen inhoud(const Polytoop& poly,std::size_t bits) const {
        if (bits<=rooster.p) return rooster.flux(driehoeken);
        try {
            Kaart k(poly.ops,(std::max)(werkbits,bits+96));
            return Rooster(k,poly,bits).flux(driehoeken);
        } catch (const Verfijn&) {
            throw NietOndersteund("verfijning van gedraaide vlakken");
        }
    }
};
}

std::array<algebra::inhoud::Grenzen,12> beweging(const Plaatsing& draai,
    Maat eenheid,std::size_t bits) {
    Rotatie r(draai,eenheid,bits,{});
    std::array<i::Grenzen,12> m;
    auto neem = [&](const R& x) -> i::Grenzen {
        const auto& b=x.c[0];
        return {b.l.rechts_vloer(r.extra),-(-b.h).rechts_vloer(r.extra),G(1).schuif(bits)};
    };
    for (int j=0;j<3;++j) {
        auto t=r.na[j];
        for (int k=0;k<3;++k) {
            m[4*j+k]=neem(r.kolom[k][j]);
            t=t-r.kolom[k][j]*r.centrum[k];
        }
        m[4*j+3]=neem(t);
    }
    return m;
}

std::optional<BRep> draaiblok(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops[0].soort!=Soort::basis) return std::nullopt;
    for (std::size_t j=0;j<ops.size();++j) {
        auto& op=ops[j];
        if (op.vorm!=Vorm::box || op.straal || !op.profiel.empty() ||
            (j && op.soort!=Soort::plus && op.soort!=Soort::min && op.soort!=Soort::snij &&
             op.soort!=Soort::doorsnede))
            return std::nullopt;
        if (op.eenheid!=ops[0].eenheid || op.eenheid<=0)
            throw std::invalid_argument("ongelijke eenheden voor blokken");
        for (auto m:op.maten) if (m<=0) throw std::invalid_argument("ongeldige blokmaat");
    }
    for (std::size_t bits=224;bits<=1792;bits*=2) try {
        Kaart kaart(ops,bits);
        Opdeling sneden(kaart);
        auto poly=std::make_shared<Polytoop>();
        poly->ops=ops;
        poly->knopen=sneden.sluit();
        poly->herkomst=std::move(sneden.herkomst);
        auto rand=std::make_shared<Rand>(kaart,*poly,sneden);
        auto g=std::make_shared<Geometrie>();
        g->eenheid=ops[0].eenheid;
        g->polytoop=poly;
        g->bereken=[rand,poly](std::size_t p) { return rand->inhoud(*poly,p); };
        g->net=[rand](const BRep&) { return rand->rooster.net(rand->driehoeken); };
        sneden.b.vrij=std::move(g);
        return std::move(sneden.b);
    } catch (const Verfijn&) {}
    throw NietOndersteund("onbesliste ligging van gedraaide vlakken");
}

std::size_t polyknopen(const BRep& b) { return b.vrij->polytoop->knopen.size(); }

void polytoopnamen(const BRep& b,Namen& namen) {
    auto& p=*b.vrij->polytoop;
    namen.vlakken.clear();
    for (Id j:p.herkomst) {
        namen.vlakken.push_back(std::to_string(j/6)+(j%2?":box+":":box-")+"xyz"[(j%6)/2]);
    }
    auto vlak=[&](Id h) { return b.lussen[b.halfribben[h].lus].vlak; };
    std::map<std::string,std::vector<Id>> groepen;
    for (Id j=0;j<b.ribben.size();++j) {
        auto& e=b.ribben[j];
        auto a=namen.vlakken[vlak(e.heen)], c=namen.vlakken[vlak(e.terug)];
        if (c<a) std::swap(a,c);
        groepen[a+"|"+c].push_back(j);
    }
    // De drie bepalende vlakken van elk eindpunt blijven bij strekken
    // gelijk zolang dezelfde vlakken elkaar begrenzen.
    auto sleutel=[&](Id j) {
        auto& e=b.ribben[j];
        auto a=p.knopen[e.a], c=p.knopen[e.b];
        if (c<a) std::swap(a,c);
        return std::pair{a,c};
    };
    namen.ribben.resize(b.ribben.size());
    for (auto& [naam,rij]:groepen) {
        std::stable_sort(rij.begin(),rij.end(),[&](Id a,Id c) {return sleutel(a)<sleutel(c);});
        for (Id j=0;j<rij.size();++j)
            namen.ribben[rij[j]]=rij.size()==1 ? naam : naam+"#"+std::to_string(j+1);
    }
}

std::string toets_polytoop(const BRep& b) {
    auto& p=*b.vrij->polytoop;
    auto& h=b.halfribben;
    if (p.herkomst.size()!=b.vlakken.size()) return "herkomst van veelvlakzijde";
    if (b.ribben.size()*2!=h.size()) return "aantal veelvlakribben";
    std::vector<bool> bezocht(h.size()),lus(b.lussen.size()),punt(p.knopen.size()),vlak(b.vlakken.size());
    for (Id j=0;j<b.ribben.size();++j) {
        auto& e=b.ribben[j];
        if (e.a>=punt.size() || e.b>=punt.size() || e.a==e.b ||
            e.heen>=h.size() || e.terug>=h.size() ||
            h[e.heen].begin!=e.a || h[e.terug].begin!=e.b ||
            h[e.heen].tegen!=e.terug || h[e.terug].tegen!=e.heen ||
            h[e.heen].ribbe!=j || h[e.terug].ribbe!=j) return "veelvlakribbe";
    }
    std::optional<Kaart> controle;
    for (Id s=0;s<b.schillen.size();++s) {
        if (b.schillen[s].vlakken.empty()) return "lege veelvlakschil";
        for (Id f:b.schillen[s].vlakken) {
            if (f>=vlak.size() || vlak[f]) return "veelvlakschil";
            vlak[f]=true;
            auto& v=b.vlakken[f];
            Id d=v.drager.definitie;
            if (d>=6*p.ops.size() || v.schil!=s || v.lussen.size()!=1 ||
                (v.zin!=1 && v.zin!=-1)) return "veelvlakdrager";
            Id l=v.lussen[0];
            if (l>=lus.size() || lus[l] || b.lussen[l].vlak!=f) return "veelvlaklus";
            lus[l]=true;
            Id start=b.lussen[l].begin, a=start, aantal=0;
            do {
                if (a>=h.size() || bezocht[a] || h[a].lus!=l) return "veelvlaklus";
                bezocht[a]=true;
                Id j=h[a].begin, n=h[a].volgende;
                if (j>=punt.size() || n>=h.size() || h[n].begin!=h[h[a].tegen].begin)
                    return "open veelvlaklus";
                punt[j]=true;
                auto& t=p.knopen[j];
                if (std::find(t.begin(),t.end(),d)==t.end()) {
                    // Een vierde vlak door een exacte knoop.
                    if (!controle) controle.emplace(p.ops,224);
                    auto q=controle->punt(t);
                    if (controle->teken(q,d)) return "knoop buiten veelvlak";
                }
                ++aantal;
                a=n;
            } while (a!=start);
            if (aantal<3) return "korte veelvlaklus";
        }
    }
    for (auto rij:{&bezocht,&lus,&punt,&vlak})
        if (std::find(rij->begin(),rij->end(),false)!=rij->end()) return "los deel van veelvlak";
    return {};
}
}
