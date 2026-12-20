// Rand- en vlakkeuze in de mal: gekozen randen afschuinen of afronden met een lat.
#include <map>
#include "mal.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace wkern::mal {
namespace {
// De OCCT-omhullende verruimt vóór afronding elk uiteinde naar buiten
// met 0,1 nm. Alleen de selectie gebruikt de afdrukcel. Ordening, snede
// en verbinding van aangrenzende stukken gebruiken altijd de exacte knoop.
bool eindpunt(const Wortel& x, Maat n, int naar) {
    if (x.laag == x.hoog) return n%1000 == 0 && !detail::vergelijk(x,n/1000);
    return vergelijk(x,Wortel(10*n-(naar < 0 ? 6 : 5),0,0,10000)) >= 0 &&
           vergelijk(x,Wortel(10*n+(naar > 0 ? 6 : 5),0,0,10000)) <= 0;
}

int as(const Drager& d) {
    if (d.as != 4) return -1;
    for (int k = 0; k < 3; ++k)
        if (d.normaal[k] == 1 && !d.normaal[(k+1)%3] && !d.normaal[(k+2)%3]) return k;
    return -1;
}

struct Stuk {
    std::array<Maat,6> hoek; // as, twee peilen, twee richtingen naar de lat, hol
    Wortel a, b;
    Id begin, eind;
};

std::vector<Stuk> ribben(const BRep& b, const std::vector<Punt3>& p) {
    std::vector<Stuk> rij;
    for (const auto& r : b.ribben) {
        const auto& l = b.vlakken[vlak(b,r.heen)];
        const auto& t = b.vlakken[vlak(b,r.terug)];
        const auto links = drager(l.drager), rechts = drager(t.drager);
        const int i = as(links), j = as(rechts);
        if (i < 0 || j < 0 || i == j) continue;
        const int k = 3-i-j;
        const bool stijgt = vergelijk(p[r.a][k],p[r.b][k]) < 0;
        const bool hol = ((i+1)%3 == j ? 1 : -1)*(stijgt ? 1 : -1)*l.zin*t.zin < 0;
        const int s = hol ? 1 : -1;
        const auto& x = i < j ? links : rechts;
        const auto& z = i < j ? rechts : links;
        const Id a = stijgt ? r.a : r.b, c = stijgt ? r.b : r.a;
        rij.push_back({{k,x.peil,z.peil,s*(i < j ? l.zin : t.zin),s*(i < j ? t.zin : l.zin),hol},
                       p[a][k],p[c][k],a,c});
    }
    return rij;
}

bool zelfde_lijn(const Stuk& s, const Punt& a, const Punt& b) {
    const int k = int(s.hoek[0]), u = k == 0 ? 1 : 0, v = k == 2 ? 1 : 2;
    return a[u] == b[u] && a[v] == b[v] &&
           a[u] == s.hoek[1]*1000 && a[v] == s.hoek[2]*1000;
}

void orden(std::vector<Stuk>& rij) {
    std::stable_sort(rij.begin(),rij.end(),[](const Stuk& a, const Stuk& b) {
        if (a.hoek != b.hoek) return a.hoek < b.hoek;
        return vergelijk(a.a,b.a) < 0;
    });
    std::size_t n = 0;
    for (const auto& s : rij) {
        if (n && rij[n-1].hoek == s.hoek && vergelijk(rij[n-1].b,s.a) >= 0) {
            if (vergelijk(rij[n-1].b,s.b) < 0) {
                rij[n-1].b = s.b;
                rij[n-1].eind = s.eind;
            }
        } else rij[n++] = s;
    }
    rij.resize(n);
}

struct Begrenzing { Drager d; int teken; };

// Ook een prismaprofiel kan rechte ribben geven die niet langs twee
// coördinaatvlakken liggen. Bewaar de omloopzin van de eerste halfribbe.
struct Profielrand { Id ribbe; Punt a, b; };

Punt verschil(Punt a, const Punt& b) {
    for (int j = 0; j < 3; ++j) a[j] -= b[j];
    return a;
}

Punt kruis(const Punt& a, const Punt& b) {
    Punt n{};
    for (int k = 0; k < 3; ++k) {
        const int u = (k+1)%3, v = (k+2)%3;
        n[k] = a[u]*b[v]-a[v]*b[u];
    }
    return n;
}

Punt stap(Punt n, Maat d) {
    const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
    if (!g) throw NietOndersteund("ontaarde profielhoek");
    Geheel kwadraat;
    for (auto& x : n) { x /= g; kwadraat += Geheel(x)*x; }
    const auto lengte = kwadraat.wortel_vloer();
    const auto f = Geheel(d).deel_vloer(lengte);
    if ((lengte*lengte-kwadraat).teken() || (f*lengte-d).teken())
        throw NietOndersteund("uiteinde van schuin latbeen buiten het µm-rooster");
    for (auto& x : n) x *= Maat(f.benadering());
    return n;
}

void profielstuk(Model& m, const Bewerking& op, const BRep& b, const Profielrand& s) {
    const auto& r = b.ribben[s.ribbe];
    auto normaal = [&](Id h) {
        const auto& v = b.vlakken[vlak(b,h)];
        Punt n = drager(v.drager).normaal;
        for (auto& x : n) x *= v.zin;
        return n;
    };
    const auto l = normaal(r.heen), t = normaal(r.terug);
    const auto richting = verschil(s.b,s.a);
    const auto u = stap(kruis(l,richting),op.straal), v = stap(kruis(richting,t),op.straal);
    Geheel teken, haaks;
    int as = -1;
    for (int j = 0; j < 3; ++j) {
        teken += Geheel(u[j])*t[j];
        haaks += Geheel(l[j])*t[j];
        if (richting[j]) as = as == -1 ? j : -2;
    }
    const bool rond = op.soort == Soort::afrond;
    if (rond && (as < 0 || haaks.teken()))
        throw NietOndersteund("afronding vereist een haakse hoek langs een coördinaatas");
    const bool hol = teken.teken() > 0;
    Doos vak{s.a,s.a};
    Punt c{};
    for (auto p : {s.a,s.b}) for (int j = 0; j < 3; ++j) {
        c[j] = p[j]+u[j]+v[j];
        vak.a[j] = std::min({vak.a[j],p[j],p[j]+u[j],p[j]+v[j],rond ? c[j] : p[j]});
        vak.b[j] = std::max({vak.b[j],p[j],p[j]+u[j],p[j]+v[j],rond ? c[j] : p[j]});
        if (vak.a[j] < -1000000000 || vak.b[j] > 1000000000)
            throw NietOndersteund("lat buiten lokaal bereik van 1 km");
    }
    const int zin = hol ? 1 : -1;
    Deel deel{hol,{}};
    deel.eisen = {m.vlak(richting,s.a,1,vak),m.vlak(richting,s.b,-1,vak),
                  m.vlak(l,s.a,zin,vak),m.vlak(t,s.a,zin,vak)};
    if (rond) {
        deel.eisen.push_back(m.vlak(l,c,-zin,vak));
        deel.eisen.push_back(m.vlak(t,c,-zin,vak));
        deel.eisen.push_back(m.rond(as,c,op.straal,1,vak));
    } else {
        const auto n = kruis(richting,verschil(v,u));
        const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
        if (!g || std::any_of(n.begin(),n.end(),[&](Maat x){ return std::abs(x/g) > 2000000000; }))
            throw NietOndersteund("te grote normaal op schuin latvlak");
        Punt hoek = s.a;
        Geheel zijde;
        for (int j = 0; j < 3; ++j) {
            hoek[j] += u[j];
            zijde += Geheel(n[j])*u[j];
        }
        deel.eisen.push_back(m.vlak(n,hoek,-zijde.teken(),vak));
    }
    m.delen.push_back(std::move(deel));
}

bool profielkeuze(const BRep& b, const std::vector<Punt3>& p, Id i,
                  const std::array<Punt,2>* rand, std::vector<Profielrand>& lijst) {
    const auto& r = b.ribben[i];
    const auto l = drager(b.vlakken[vlak(b,r.heen)].drager);
    const auto t = drager(b.vlakken[vlak(b,r.terug)].drager);
    if (l.as != 4 || t.as != 4 || (as(l) >= 0 && as(t) >= 0)) return false;
    int k = 0;
    while (k < 3 && !vergelijk(p[r.a][k],p[r.b][k])) ++k;
    if (k == 3) return false;
    std::array<Punt,2> uiteinden{};
    if (rand) {
        for (int j = 0; j < 2; ++j) {
            Punt3 q;
            for (int h = 0; h < 3; ++h) q[h] = Wortel((*rand)[j][h],0,0,1000);
            if (!ligt_op(q,l) || !ligt_op(q,t) ||
                vergelijk(q[k],p[r.a][k])*vergelijk(q[k],p[r.b][k]) > 0) return false;
        }
        if ((*rand)[0][k] == (*rand)[1][k]) return false;
        uiteinden = *rand;
        if ((uiteinden[0][k] < uiteinden[1][k]) != (vergelijk(p[r.a][k],p[r.b][k]) < 0))
            std::swap(uiteinden[0],uiteinden[1]);
        for (auto& q : uiteinden) for (auto& x : q) {
            if (x%1000) throw NietOndersteund("eindvlak buiten het µm-rooster");
            x /= 1000;
        }
    } else {
        for (int j = 0; j < 2; ++j) for (int h = 0; h < 3; ++h) {
            const auto& x = p[j ? r.b : r.a][h];
            const auto maat = Maat(std::llround(x.waarde()));
            if (detail::vergelijk(x,maat)) throw NietOndersteund("eindvlak buiten het µm-rooster");
            uiteinden[j][h] = maat;
        }
    }
    lijst.push_back({i,uiteinden[0],uiteinden[1]});
    return true;
}

// Loopt het zijvlak tot een boring, volg dan die mantel over de volle
// latbreedte. De middenlijn scheidt de beide takken buiten de cirkel.
Maat einde(const BRep& b, Id i, const Wortel& x,
           int k, int naar, std::vector<Begrenzing>& grenzen, std::vector<Drager>& schuin) {
    if (i != geen) for (const auto& h : b.halfribben) {
        if (h.begin != i) continue;
        const auto d = drager(b.vlakken[b.lussen[h.lus].vlak].drager);
        // Een eindvlak dat schuin op de rand staat (bv. een eerdere
        // afschuining) vraagt een lat die doorloopt tot ze dat vlak snijdt
        // (maak verlengt haar over de hele latdoorsnede).
        if (d.as == 4 && d.normaal[k] != 0 &&
            (d.normaal[(k+1)%3] != 0 || d.normaal[(k+2)%3] != 0)) {
            if (std::find_if(schuin.begin(),schuin.end(),[&](const Drager& e) {
                    return e.normaal == d.normaal && e.peil == d.peil; }) == schuin.end())
                schuin.push_back(d);
            continue;
        }
        if (d.as < 5 || d.as-5 == k) continue;
        const auto& c = d.cirkel;
        const Maat centrum = k == (d.as-5+1)%3 ? c.x : c.z;
        const int zijde = detail::vergelijk(x,centrum);
        if (!zijde) continue;
        const bool binnen = zijde != naar;
        grenzen.push_back({d,binnen ? -1 : 1});
        return binnen ? centrum-naar*c.r : centrum;
    }
    const auto maat = Maat(std::llround(x.waarde()));
    if (detail::vergelijk(x,maat))
        throw NietOndersteund("eindvlak buiten het µm-rooster");
    return maat;
}

// Een nok kan nét onder de ribbe beginnen. De lat stopt op de grens van
// het zichtbare zijvlak. Projecteer de bewerkingen die aan de overkant
// liggen op het latvolume, in dezelfde volgorde als in het tussenresultaat.
// Een drager loodrecht op de projectie blijft op zijn eigen plaats.
void bedekking(Model& m, std::size_t aantal, const Doos& vak, int k, Maat peil,
               int naar, bool hol, std::vector<Deel>& stukken) {
    std::vector<Deel> lagen;
    for (std::size_t i = 0; i < aantal; ++i) {
        const auto& deel = m.delen[i];
        if (lagen.empty() && !deel.vult) continue;
        Deel laag{deel.vult,{}};
        bool raakt = true;
        for (auto e : deel.eisen) {
            const auto& steun = m.dragers[e.i];
            const auto& d = steun.d;
            const int j = as(d);
            if (j == k) {
                if (e.teken*(peil-d.peil) < 0 || (peil == d.peil && e.teken == naar)) {
                    raakt = false; break;
                }
            } else if (j >= 0) {
                if (e.teken > 0 ? vak.b[j] <= d.peil : vak.a[j] >= d.peil) {
                    raakt = false; break;
                }
                if (vak.a[j] < d.peil && d.peil < vak.b[j]) laag.eisen.push_back(e);
            } else if (d.as == 5+k) {
                const int u = (k+1)%3, v = (k+2)%3;
                const auto& c = d.cirkel;
                if (vak.b[u] <= c.x-c.r || vak.a[u] >= c.x+c.r ||
                    vak.b[v] <= c.z-c.r || vak.a[v] >= c.z+c.r) {
                    if (e.teken < 0) { raakt = false; break; }
                } else laag.eisen.push_back(e);
            } else {
                // Geen loodrechte extrusie. De oorspronkelijke drager
                // begrenst de lat al in de ruimtelijke doorsnede.
                raakt = false; break;
            }
        }
        if (!raakt) continue;
        if (laag.eisen.empty()) lagen.clear();
        if (!lagen.empty() || laag.vult) lagen.push_back(std::move(laag));
    }
    if (lagen.empty() || (hol && lagen.size() == 1 && lagen.front().eisen.empty())) return;
    std::vector<Deel> vrij;
    // Knip per voorwaarde de buitenstrook af. Daar beslist de vorige
    // laag, in het overblijvende binnenstuk beslist deze laag.
    for (auto i = lagen.rbegin(); i != lagen.rend() && !stukken.empty(); ++i) {
        std::vector<Deel> rest;
        for (auto& stuk : stukken) {
            // Een volgende nok raakt meestal slechts één van de stroken.
            // Splits geen lege stroken verder.
            Doos vrijvak = vak;
            auto begrens = [&](Voorwaarde e) {
                const auto& d = m.dragers[e.i].d;
                const int j = as(d);
                if (j < 0) return true;
                if (e.teken > 0) vrijvak.a[j] = std::max(vrijvak.a[j],d.peil);
                else vrijvak.b[j] = std::min(vrijvak.b[j],d.peil);
                return vrijvak.a[j] < vrijvak.b[j];
            };
            if (!std::all_of(stuk.eisen.begin(),stuk.eisen.end(),begrens)) continue;
            const auto omtrek = vrijvak;
            if (!std::all_of(i->eisen.begin(),i->eisen.end(),begrens)) {
                rest.push_back(std::move(stuk));
                continue;
            }
            vrijvak = omtrek;
            for (auto e : i->eisen) {
                const auto voor = vrijvak;
                begrens(e);
                if (as(m.dragers[e.i].d) >= 0 && vrijvak.a == voor.a && vrijvak.b == voor.b) continue;
                auto& doos = m.dragers[e.i].doos;
                doos.a[k] = std::min(doos.a[k],vak.a[k]);
                doos.b[k] = std::max(doos.b[k],vak.b[k]);
                rest.push_back(stuk);
                rest.back().eisen.push_back({e.i,-e.teken});
                stuk.eisen.push_back(e);
            }
            if (i->vult == hol) vrij.push_back(std::move(stuk));
        }
        stukken.swap(rest);
    }
    if (!hol) for (auto& stuk : stukken) vrij.push_back(std::move(stuk));
    stukken.swap(vrij);
}

void maak(Model& m, std::size_t aantal, const Bewerking& op, const Stuk& s, const BRep& b) {
    const auto [richting,x,z,sx,sz,hol] = s.hoek;
    const int k = int(richting), u = k == 0 ? 1 : 0, v = k == 2 ? 1 : 2;
    std::vector<Begrenzing> grenzen;
    std::vector<Drager> schuin_a, schuin_t;
    Maat a = einde(b,s.begin,s.a,k,1,grenzen,schuin_a);
    Maat t = einde(b,s.eind,s.b,k,-1,grenzen,schuin_t);
    const Maat h = x+sx*op.straal, y = z+sz*op.straal;
    // Eindigt de rand op een schuin vlak (een eerdere afschuining), dan loopt de lat door tot ze dat vlak
    // over haar hele doorsnede voorbij is: de afronding (of afschuining) wordt verlengd en door het schuine
    // vlak afgesneden, zoals OCCT en Parasolid een afronding aan een schuin eindvlak afwerken. Het punt van het
    // vlak boven een hoek (cu, cv) van de doorsnede: n_k q_k = peil - n_u cu - n_v cv, exact, naar buiten
    // afgerond op het µm-rooster.
    auto verleng = [&](const std::vector<Drager>& vlakken, Maat grens, int naar) {
        for (const auto& d : vlakken) for (Maat cu : {x,h}) for (Maat cv : {z,y}) {
            const Geheel teller = Geheel(d.peil)-Geheel(d.normaal[u])*Geheel(cu)-Geheel(d.normaal[v])*Geheel(cv);
            Geheel noemer(d.normaal[k]), boven = teller;
            if (noemer.teken() < 0) { noemer = -noemer; boven = -boven; }
            // naar = 1: begin (lager), vloer; naar = -1: einde (hoger), plafond.
            const Geheel q = naar > 0 ? boven.deel_vloer(noemer) : -((-boven).deel_vloer(noemer));
            const Maat m = Maat(q.benadering());
            grens = naar > 0 ? std::min(grens,m) : std::max(grens,m);
        }
        return grens;
    };
    a = verleng(schuin_a,a,1);
    t = verleng(schuin_t,t,-1);
    if (std::abs(h) > 1000000000 || std::abs(y) > 1000000000)
        throw NietOndersteund("lat buiten lokaal bereik van 1 km");
    Doos vak{};
    vak.a[k] = a; vak.b[k] = t;
    vak.a[u] = std::min(x,h); vak.b[u] = std::max(x,h);
    vak.a[v] = std::min(z,y); vak.b[v] = std::max(z,y);
    if (op.soort == Soort::afschuin) {
        m.prisma(k,{{x,z},{h,z},{x,y}},a,t,hol != 0);
    } else {
        Punt c{};
        c[u] = h; c[v] = y;
        m.doos(vak,hol != 0);
        m.delen.back().eisen.push_back(m.rond(k,c,op.straal,1,vak));
    }
    for (const auto& g : grenzen) {
        const int as = g.d.as-5;
        Punt c{};
        c[(as+1)%3] = g.d.cirkel.x; c[(as+2)%3] = g.d.cirkel.z;
        m.delen.back().eisen.push_back(m.rond(as,c,g.d.cirkel.r,g.teken,vak));
    }
    std::vector<Deel> stukken;
    stukken.push_back(std::move(m.delen.back()));
    m.delen.pop_back();
    bedekking(m,aantal,vak,u,x,int(sx),hol != 0,stukken);
    bedekking(m,aantal,vak,v,z,int(sz),hol != 0,stukken);
    for (auto& deel : stukken) m.delen.push_back(std::move(deel));
}
} // namespace

void kies(Model& m, const Bewerking& op, Id index, const BRep& b, const Namen& namen,
          std::vector<Genegeerd>& genegeerd) {
    if (op.straal <= 0 || op.straal > 1000000000 || (op.schaal != 1 && op.schaal != 1000))
        throw std::invalid_argument("ongeldige latmaat of schaal");
    std::vector<Punt3> p;
    for (Id i = 0; i < b.punten.size()+b.rond.size()+b.exact.size(); ++i) p.push_back(punt(b,i));
    auto kanten = ribben(b,p);
    std::vector<Stuk> gekozen;
    std::vector<Profielrand> profiel;
    if (op.keuze == Keuze::namen) {
        for (Id i = 0; i < op.namen.size(); ++i) {
            auto it = std::find(namen.ribben.begin(),namen.ribben.end(),op.namen[i]);
            if (it == namen.ribben.end()) {
                genegeerd.push_back({index,i,"onbekende ribbenaam"});
                continue;
            }
            const Id nr = Id(it-namen.ribben.begin());
            const auto& r = b.ribben[nr];
            auto j = std::find_if(kanten.begin(),kanten.end(),[&](const auto& s) {
                return (s.begin == r.a && s.eind == r.b) || (s.begin == r.b && s.eind == r.a);
            });
            if (j != kanten.end()) gekozen.push_back(*j);
            else if (!profielkeuze(b,p,nr,nullptr,profiel))
                genegeerd.push_back({index,i,"geen rechte hoekribbe"});
        }
    } else {
        orden(kanten); // Tussensneden zijn geen eindvlakken.
        for (Id i = 0; i < op.randen.size(); ++i) {
            auto rand = op.randen[i];
            for (auto& q : rand) for (auto& x : q) {
                if (x < -1000000000*op.schaal || x > 1000000000*op.schaal)
                    throw NietOndersteund("keuzepunt buiten lokaal bereik van 1 km");
                x *= 1000/op.schaal;
            }
            bool gevonden = false;
            for (auto s : kanten) if (zelfde_lijn(s,rand[0],rand[1])) {
                const auto k = s.hoek[0];
                const auto [a,t] = std::minmax(rand[0][k],rand[1][k]);
                if (a == t) continue;
                if (!eindpunt(s.a,a,1)) {
                    Wortel x(a,0,0,1000);
                    if (vergelijk(x,s.a) < 0) continue;
                    s.a = std::move(x); s.begin = geen;
                }
                if (!eindpunt(s.b,t,-1)) {
                    Wortel x(t,0,0,1000);
                    if (vergelijk(x,s.b) > 0) continue;
                    s.b = std::move(x); s.eind = geen;
                }
                if (vergelijk(s.a,s.b) >= 0) continue;
                gekozen.push_back(s);
                gevonden = true;
            }
            if (!gevonden && !b.exact.empty())
                for (Id j = 0; j < b.ribben.size(); ++j)
                    if (profielkeuze(b,p,j,&rand,profiel)) { gevonden = true; break; }
            if (!gevonden) genegeerd.push_back({index,i,"geen rechte hoekribbe"});
        }
    }
    orden(gekozen);
    // Waar drie gekozen randen in één knoop samenkomen, geeft de lat-opbouw
    // een verstek. Een CAD-afschuining (OCCT, Parasolid) maakt daar een
    // hoekvlak door de drie snijpunten van de afschuinlijnen op de vlakken:
    // e·(x − V) = 2d, met e de richting van de knoop de hoekkubus in. Een
    // bolhoek loopt via bouw_bewerking. Een lat kan die niet voorstellen.
    struct Knoop { int n = 0; Punt e{}, v{}; bool hol = false, gemengd = false; };
    std::map<Id,Knoop> knopen;
    for (const auto& s : gekozen) {
        const int k = int(s.hoek[0]), u = k == 0 ? 1 : 0, w = k == 2 ? 1 : 2;
        for (int z = 0; z < 2; ++z) {
            const Id nr = z ? s.eind : s.begin;
            if (nr == geen) continue;
            auto& h = knopen[nr];
            const bool hol = s.hoek[5] != 0;
            if (h.n && h.hol != hol) h.gemengd = true;
            h.hol = hol;
            auto zet = [&](int as, Maat r) {
                if (h.e[as] && h.e[as] != r) h.gemengd = true;
                h.e[as] = r;
            };
            zet(u,s.hoek[3]);
            zet(w,s.hoek[4]);
            zet(k,z ? -1 : 1);   // de rib loopt vanuit de knoop de hoekkubus in
            h.v[u] = s.hoek[1];
            h.v[w] = s.hoek[2];
            ++h.n;
        }
    }
    std::vector<std::pair<Id,Knoop>> hoeken;
    for (auto& [nr,h] : knopen) {
        if (h.n < 3) continue;
        if (op.soort != Soort::afschuin) throw NietOndersteund("drie gekozen randen in één hoek");
        if (h.n != 3 || h.gemengd) throw NietOndersteund("gemengde hoek van drie gekozen randen");
        Id graad = 0;
        for (const auto& r : b.ribben) graad += (r.a == nr) + (r.b == nr);
        if (graad != 3) throw NietOndersteund("hoek met meer dan drie ribben");
        // Het peil langs elke as volgt uit de knoop zelf.
        for (int k = 0; k < 3; ++k) {
            const auto& x = p[nr][k];
            const Maat m0 = Maat(std::llround(x.laag));
            if (vergelijk(x,m0)) throw NietOndersteund("hoek buiten het µm-rooster");
            h.v[k] = m0;
        }
        hoeken.emplace_back(nr,h);
    }
    const auto aantal = m.delen.size();
    for (const auto& s : gekozen) maak(m,aantal,op,s,b);
    for (const auto& s : profiel) profielstuk(m,op,b,s);
    for (const auto& [nr,h] : hoeken) {
        Doos kubus{};
        for (int k = 0; k < 3; ++k) {
            const Maat a = h.v[k], t = h.v[k]+h.e[k]*op.straal;
            kubus.a[k] = std::min(a,t);
            kubus.b[k] = std::max(a,t);
        }
        m.doos(kubus,h.hol);
        Punt q = h.v;
        q[0] += 2*op.straal*h.e[0];
        m.delen.back().eisen.push_back(m.vlak(h.e,q,-1,kubus));
    }
}
} // namespace wkern::mal
