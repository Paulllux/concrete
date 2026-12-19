// Receptlezer: JSON uit een receptbank naar bewerkingen voor de kern, met exacte getalnotatie.
#include "invoer.h"
#include "../src/model9.h"
#include "../src/veeg10.h"
#include "../src/spline11.h"

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

// Bewaar per geval de oorspronkelijke getalnotatie.
struct Waarde {
    char soort;
    std::string sleutel, tekst;
    std::vector<Waarde> leden;

    const Waarde* veld(std::string_view naam) const {
        for (const auto& lid : leden)
            if (std::string_view(lid.sleutel) == naam) return &lid;
        return nullptr;
    }

    const Waarde& vereist(std::string_view naam) const {
        const auto* lid = veld(naam);
        if (!lid) throw std::runtime_error("ontbrekend veld " + std::string(naam));
        return *lid;
    }
};

class Lezer {
    std::string_view bron;
    std::size_t pos = 0;

    [[noreturn]] void fout() const {
        throw std::runtime_error("ongeldige JSON op byte " + std::to_string(pos));
    }
    char kijk() const { return pos < bron.size() ? bron[pos] : '\0'; }
    bool neem(char c) {
        if (kijk() != c) return false;
        ++pos;
        return true;
    }
    void wit() {
        while (neem(' ') || neem('\t') || neem('\n') || neem('\r')) {}
    }
    void cijfers() {
        const auto begin = pos;
        while (kijk() >= '0' && kijk() <= '9') ++pos;
        if (pos == begin) fout();
    }
    std::string getal() {
        const auto begin = pos;
        neem('-');
        if (!neem('0')) cijfers();
        if (neem('.')) cijfers();
        if (neem('e') || neem('E')) {
            if (!neem('-')) neem('+');
            cijfers();
        }
        return std::string(bron.substr(begin, pos - begin));
    }
    unsigned hex4() {
        if (bron.size() - pos < 4) fout();
        const char* p = bron.data() + pos;
        unsigned code = 0;
        if (std::from_chars(p, p + 4, code, 16).ptr != p + 4) fout();
        pos += 4;
        return code;
    }
    void unicode(std::string& s) {
        unsigned u = hex4();
        if (u >= 0xd800 && u <= 0xdbff) {
            if (!neem('\\') || !neem('u')) fout();
            unsigned laag = hex4();
            if (laag < 0xdc00 || laag > 0xdfff) fout();
            u = 0x10000 + (u - 0xd800) * 1024 + (laag - 0xdc00);
        } else if (u >= 0xdc00 && u <= 0xdfff) fout();
        if (u < 128) {
            s += char(u);
            return;
        }
        int n = u < 2048 ? 1 : u < 65536 ? 2 : 3;
        s += char((n == 1 ? 0xc0 : n == 2 ? 0xe0 : 0xf0) | (u >> (6 * n)));
        while (n--) s += char(0x80 | ((u >> (6 * n)) & 63));
    }
    std::string tekenreeks() {
        if (!neem('"')) fout();
        std::string s;
        while (!neem('"')) {
            if (neem('\\')) {
                if (neem('u')) { unicode(s); continue; }
                const auto i = std::string_view("\"\\/bfnrt").find(kijk());
                if (i == std::string_view::npos) fout();
                s += "\"\\/\b\f\n\r\t"[i];
                ++pos;
            } else {
                const auto c = static_cast<unsigned char>(kijk());
                if (c < 32 || (c >= 0x80 && c < 0xc2) || c > 0xf4) fout();
                s += bron[pos++];
                if (c < 128) continue;
                // Weiger te lange UTF-8-codes, surrogaten en waarden boven U+10FFFF.
                const auto d = static_cast<unsigned char>(kijk());
                if ((c == 0xe0 && d < 0xa0) || (c == 0xed && d >= 0xa0) ||
                    (c == 0xf0 && d < 0x90) || (c == 0xf4 && d >= 0x90)) fout();
                for (int n = c < 0xe0 ? 1 : c < 0xf0 ? 2 : 3; n; --n) {
                    if ((kijk() & 0xc0) != 0x80) fout();
                    s += bron[pos++];
                }
            }
        }
        return s;
    }
    template<class F> void reeks(char einde, F lees) {
        wit();
        if (neem(einde)) return;
        do {
            wit();
            lees();
            wit();
        } while (neem(','));
        if (!neem(einde)) fout();
    }
    Waarde waarde(int diepte) {
        if (diepte > 128) fout();
        Waarde w{};
        w.soort = kijk();
        if (neem('{')) {
            reeks('}', [&] {
                auto sleutel = tekenreeks();
                if (w.veld(sleutel)) fout();
                wit();
                if (!neem(':')) fout();
                wit();
                w.leden.push_back(waarde(diepte + 1));
                w.leden.back().sleutel = std::move(sleutel);
            });
        } else if (neem('[')) {
            reeks(']', [&] { w.leden.push_back(waarde(diepte + 1)); });
        } else if (kijk() == '"') {
            w.tekst = tekenreeks();
        } else if (kijk() == 'n' || kijk() == 't' || kijk() == 'f') {
            std::string_view woord = kijk() == 'n' ? "null" : kijk() == 't' ? "true" : "false";
            if (bron.substr(pos, woord.size()) != woord) fout();
            pos += woord.size();
        } else {
            w.soort = '#';
            w.tekst = getal();
        }
        return w;
    }

public:
    explicit Lezer(std::string_view s) : bron(s) {}

    template<class F> void bank(F verwerk) {
        if (bron.substr(0, 3) == "\xef\xbb\xbf") pos += 3;
        wit();
        if (!neem('[')) fout();
        reeks(']', [&] { verwerk(waarde(0)); });
        wit();
        if (pos != bron.size()) fout();
    }
};

// Verschuif de komma zonder tussentijdse afronding.
std::int64_t micrometer(const Waarde& w, int plaatsen = 3) {
    if (w.soort != '#') throw std::runtime_error("getal verwacht");
    const auto e = w.tekst.find_first_of("eE");
    auto cijfers = w.tekst.substr(0, e);
    if (cijfers.find_first_not_of("-0.") == std::string::npos) return 0;
    std::int64_t macht = 0;
    if (e != std::string::npos) {
        const auto* begin = w.tekst.data() + e + 1;
        if (*begin == '+') ++begin;
        const auto* einde = w.tekst.data() + w.tekst.size();
        if (std::from_chars(begin, einde, macht).ec != std::errc{} ||
            macht < -static_cast<std::int64_t>(cijfers.size()) - plaatsen ||
            macht > static_cast<std::int64_t>(cijfers.size()) + 18)
            throw std::runtime_error("exponent buiten bereik");
    }
    macht += plaatsen;
    const auto punt = cijfers.find('.');
    if (punt != std::string::npos) {
        macht -= static_cast<std::int64_t>(cijfers.size() - punt - 1);
        cijfers.erase(punt, 1);
    }
    while (macht < 0 && cijfers.back() == '0') {
        cijfers.pop_back();
        ++macht;
    }
    if (macht < 0) throw std::runtime_error(plaatsen == 3 ? "geen geheel aantal µm" : "geen geheel aantal nm");
    std::int64_t n = 0;
    if (macht > 18) throw std::runtime_error("maat buiten bereik");
    cijfers.append(static_cast<std::size_t>(macht), '0');
    if (std::from_chars(cijfers.data(), cijfers.data() + cijfers.size(), n).ec != std::errc{})
        throw std::runtime_error("maat buiten bereik");
    return n;
}

Punt punt(const Waarde& w, int plaatsen = 3) {
    if (w.soort != '[' || w.leden.size() != 3)
        throw std::runtime_error("drie getallen verwacht");
    return {micrometer(w.leden[0],plaatsen), micrometer(w.leden[1],plaatsen), micrometer(w.leden[2],plaatsen)};
}

void profiel(Bewerking& b, const Waarde& rij, std::size_t minimum) {
    if (rij.soort != '[' || rij.leden.size() < minimum)
        throw std::runtime_error("te weinig profielpunten");
    for (const auto& p : rij.leden) {
        if (p.soort != '[' || p.leden.size() != 2)
            throw std::runtime_error("twee getallen verwacht");
        b.profiel.push_back({micrometer(p.leden[0]), micrometer(p.leden[1])});
    }
}

Maat afstand(Maat a, Maat b) {
    if (a >= b || (a < 0 && b > (std::numeric_limits<Maat>::max)() + a))
        throw std::runtime_error("ongeldige randlengte");
    return b - a;
}

Maat straal(const Waarde& w) {
    const auto r = micrometer(w);
    if (r <= 0) throw std::runtime_error("niet-positieve straal of latmaat");
    return r;
}

Bewerking bewerking(const Waarde& op) {
    const auto& rij = op.leden;
    if (op.soort != '[' || rij.empty() || rij[0].soort != '"')
        throw std::runtime_error("ongeldige bewerking");
    const auto& naam = rij[0].tekst;
    Bewerking b{};
    if (naam == "afschuin" || naam == "afrond") {
        b.soort = naam == "afschuin" ? Soort::afschuin : Soort::afrond;
        if (rij.size() != 3 || rij[1].soort != '{')
            throw std::runtime_error("ongeldige randselectie");
        const auto& sel = rij[1];
        const auto& soort = sel.vereist("soort").tekst;
        b.straal = straal(rij[2]);
        if (soort == "boven_rand") {
            const auto& kader = sel.vereist("xyxy");
            if (kader.soort != '[' || kader.leden.size() != 4)
                throw std::runtime_error("ongeldige bovenrand");
            b.boven = true;
            b.hoek[2] = micrometer(sel.vereist("z"));
            for (int i = 0; i < 2; ++i) {
                b.hoek[i] = micrometer(kader.leden[i]);
                b.maten[i] = afstand(b.hoek[i], micrometer(kader.leden[i+2]));
            }
        } else if (soort == "lang_y") {
            profiel(b, sel.vereist("punten"), 1);
            b.maten[1] = micrometer(sel.vereist("min"));
        } else if (soort == "randen" || soort == "namen") {
            const auto& lijst = sel.vereist("lijst");
            if (lijst.soort != '[') throw std::runtime_error("lijst met randkeuzes verwacht");
            b.keuze = soort == "randen" ? Keuze::randen : Keuze::namen;
            if (b.keuze == Keuze::randen) b.schaal = 1000;
            for (const auto& w : lijst.leden) {
                if (b.keuze == Keuze::namen) {
                    if (w.soort != '"') throw std::runtime_error("ribbenaam verwacht");
                    b.namen.push_back(w.tekst);
                } else {
                    if (w.soort != '[' || w.leden.size() != 2)
                        throw std::runtime_error("twee randpunten verwacht");
                    b.randen.push_back({punt(w.leden[0],6),punt(w.leden[1],6)});
                }
            }
        } else throw NietOndersteund("onbekende randselectie " + soort);
        return b;
    }

    if (naam == "basis") b.soort = Soort::basis;
    else if (naam == "min") b.soort = Soort::min;
    else if (naam == "plus") b.soort = Soort::plus;
    else throw NietOndersteund("onbekende bewerking " + naam);
    if (rij.size() != 2 || rij[1].soort != '[' ||
        rij[1].leden.empty() || rij[1].leden[0].soort != '"')
        throw std::runtime_error("ongeldige vorm");
    const auto& vorm = rij[1].leden;
    if (vorm[0].tekst == "box") {
        if (vorm.size() != 3) throw std::runtime_error("ongeldige bak");
        b.hoek = punt(vorm[1]);
        b.maten = punt(vorm[2]);
    } else if (vorm[0].tekst == "cyl") {
        if (vorm.size() != 5 || vorm[4].soort != '"')
            throw std::runtime_error("ongeldige cilinder");
        const auto& as = vorm[4].tekst;
        if (as != "x" && as != "y" && as != "z") throw NietOndersteund("onbekende as " + as);
        b.as = as[0] - 'x';
        b.vorm = Vorm::cyl;
        b.richting[b.as] = 1;
        b.hoek = punt(vorm[1]);
        b.straal = straal(vorm[2]);
        b.lengte = b.maten[b.as] = micrometer(vorm[3]);
    } else if (vorm[0].tekst == "prism_y") {
        b.vorm = Vorm::prisma;
        if (vorm.size() != 4) throw std::runtime_error("ongeldig prisma");
        profiel(b, vorm[1], 3);
        b.hoek[1] = micrometer(vorm[2]);
        b.maten[1] = micrometer(vorm[3]);
    } else throw NietOndersteund("onbekende vorm " + vorm[0].tekst);
    return b;
}

// Eén gemeenschappelijk decimaal rooster per recept. Een richtingsvector
// heeft zijn eigen schaal, die bij de normalisatie exact wegvalt.
int decimalen(const Waarde& w,int maximum=18) {
    if (w.soort != '#') throw std::runtime_error("getal verwacht");
    const auto& s = w.tekst;
    const auto e = s.find_first_of("eE");
    const int exp = e == s.npos ? 0 : std::stoi(s.substr(e+1));
    auto cijfers = s.substr(0,e);
    auto i = cijfers.find('.');
    if (i == s.npos) i = cijfers.size();
    else cijfers.erase(i,1);
    if (cijfers.find_first_not_of("-0") == s.npos) return 0;
    while (cijfers.back() == '0') cijfers.pop_back();
    const auto n = std::int64_t(cijfers.size()) - std::int64_t(i) - exp;
    if (n > maximum) throw NietOndersteund("decimale schaal buiten bereik");
    return int(std::max<std::int64_t>(0,n));
}

Punt richting(const Waarde& w) {
    if (w.soort == '"' && (w.tekst=="x" || w.tekst=="y" || w.tekst=="z")) {
        Punt a{};
        a[w.tekst[0]-'x'] = 1;
        return a;
    }
    if (w.soort != '[' || w.leden.size()!=3) throw std::runtime_error("ongeldige as");
    int n = 0;
    for (auto& x : w.leden) n = std::max(n,decimalen(x));
    auto a = punt(w,n);
    Maat d = 0;
    for (auto x : a) {
        if (x == INT64_MIN) throw NietOndersteund("as buiten bereik");
        d = std::gcd(d,x);
    }
    if (!d) throw std::runtime_error("as nul");
    for (auto& x : a) x /= d;
    return a;
}

// Een bol die rond haar middelpunt wordt gedraaid blijft dezelfde bol.
// Dit geldt ook voor een reeks geneste draaiingen. Controleer de hele
// plaatsing en vergelijk op het decimale rooster, zonder hoektolerantie.
const Waarde* vaste_bol(const Waarde& v) {
    auto& a=v.leden;
    if (a.size()==3 && a[0].tekst=="bol") return &v;
    if (a.size()!=6 || a[0].tekst!="draai" || a[3].soort!='#') return nullptr;
    auto bol=vaste_bol(a[1]);
    if (!bol) return nullptr;
    if (a[2].soort!='[' || richting(a[2])==Punt{}) return nullptr;
    int n=0;
    for (auto p:{&a[4],&a[5],&bol->leden[1]})
        for (auto& x:p->leden) n=std::max(n,decimalen(x));
    if (punt(a[5],n)!=Punt{} || punt(a[4],n)!=punt(bol->leden[1],n)) return nullptr;
    return bol;
}

const Waarde& pak(const Waarde& v, std::shared_ptr<const Plaatsing>& draai) {
    if (v.soort!='[' || v.leden.empty()) throw std::runtime_error("vorm verwacht");
    if (v.leden[0].tekst!="draai") return v;
    if (v.leden.size()!=6) throw std::runtime_error("ongeldige draai");
    const auto& vorm=v.leden[1];
    if (vorm.soort!='[' || vorm.leden.empty()) throw std::runtime_error("vorm ontbreekt in draaiing");
    const Waarde* kern=&vorm;
    std::shared_ptr<const Plaatsing> binnen;
    if (vorm.leden[0].tekst=="draai") {
        if (auto bol=vaste_bol(v)) return *bol;
        // Geneste draaiing: de binnenste plaatsing werkt eerst.
        kern=&pak(vorm,binnen);
    }
    auto p = std::make_shared<Plaatsing>();
    p->binnen = binnen;
    int j=0;
    for (int i=2;i<6;++i) {
        auto& a = v.leden[i];
        if (i==3) {
            if (a.soort!='#') throw std::runtime_error("hoek verwacht");
            p->getallen[j++] = a.tekst;
        } else {
            if (a.soort!='[' || a.leden.size()!=3) throw std::runtime_error("vector verwacht");
            for (auto& x:a.leden) {
                if (x.soort!='#') throw std::runtime_error("coördinaat verwacht");
                p->getallen[j++] = x.tekst;
            }
        }
    }
    draai = p;
    return *kern;
}

// Bij snijdende assen met zeer fijne startposities kan de oorsprong
// naar het exacte snijpunt. Er resteert één rationale parameter per as.
Geheel rooster(const Waarde& w,int n) {
    const auto i=w.tekst.find_first_of("eE");
    auto cijfers=w.tekst.substr(0,i);
    auto komma=cijfers.find('.');
    auto e=std::int64_t(n)+(i==cijfers.npos ? 0 : std::stoi(w.tekst.substr(i+1)));
    if (komma!=cijfers.npos) {
        e-=std::int64_t(cijfers.size()-komma-1);
        cijfers.erase(komma,1);
    }
    if (cijfers.find_first_not_of("-0")==cijfers.npos) return 0;
    while (e<0 && cijfers.back()=='0') { cijfers.pop_back(); ++e; }
    if (e<0 || e>256) throw NietOndersteund("decimale asplaats buiten bereik");
    cijfers.append(std::size_t(e),'0');
    return Geheel::lees(cijfers);
}
void plaats_assen(Geval& g,const Waarde& ops,int n,int m) {
    auto& a=g.ops[0]; auto& b=g.ops[1];
    auto& u=a.richting; auto& v=b.richting;
    std::shared_ptr<const Plaatsing> d;
    const auto& p=pak(ops.leden[0].leden[1],d).leden[1].leden;
    const auto& q=pak(ops.leden[1].leden[1],d).leden[1].leden;
    if (p.size()!=3 || q.size()!=3) throw std::runtime_error("startpunt verwacht");
    Geheel schaal=1;
    for (int j=n;j<m;++j) schaal=schaal*10;
    std::array<Geheel,3> P,Q;
    Geheel uu,vv,uv,up,vp;
    for (int j=0;j<3;++j) {
        P[j]=rooster(p[j],m);
        Q[j]=rooster(q[j],m);
        uu+=Geheel(u[j])*u[j]; vv+=Geheel(v[j])*v[j]; uv+=Geheel(u[j])*v[j];
        up+=u[j]*(P[j]-Q[j]); vp+=v[j]*(P[j]-Q[j]);
    }
    Geheel det=uu*vv-uv*uv;
    if (!det.teken()) throw NietOndersteund("fijne start bij evenwijdige assen");
    Asplaats s{{},up*vv-vp*uv,det*schaal};
    Geheel t=up*uv-vp*uu;
    for (int j=0;j<3;++j) {
        s.oorsprong[j]=P[j]*det-u[j]*s.parameter;
        if (vergelijk(s.oorsprong[j],Q[j]*det-v[j]*t))
            throw NietOndersteund("fijne start bij kruisende assen");
    }
    a.plaats=std::make_shared<Asplaats>(s);
    s.parameter=t;
    b.plaats=std::make_shared<Asplaats>(std::move(s));
}

void algemeen(Geval& g, const Waarde& ops) {
    int n = 3;
    bool asplaats=ops.leden.size()==2;
    int start=3;
    auto oud=[](const Waarde& op) {
        if (op.leden.empty()) return false;
        const auto& s=op.leden[0].tekst;
        return s=="afschuin" || s=="afrond" || (op.leden.size()==2 &&
            !op.leden[1].leden.empty() && op.leden[1].leden[0].tekst=="prism_y");
    };
    for (const auto& op : ops.leden) {
        if (oud(op)) { asplaats=false; continue; }
        if (op.soort!='[' || op.leden.size()!=2) throw NietOndersteund("vrije randbewerking");
        if (op.leden[0].tekst=="afrond_alles") { asplaats=false; n=std::max(n,decimalen(op.leden[1])); continue; }
        std::shared_ptr<const Plaatsing> draai;
        const auto& v=pak(op.leden[1],draai).leden;
        if (v.empty()) throw std::runtime_error("vorm ontbreekt");
        const auto& naam=v[0].tekst;
        if (naam!="cyl" || v.size()!=5) asplaats=false;
        auto maten=[&](auto& zelf,const Waarde& w)->void {
            if (w.soort=='[') for (auto& x:w.leden) zelf(zelf,x);
            else if (w.soort=='#') n=std::max(n,decimalen(w));
        };
        for (std::size_t i=1;i<v.size();++i) {
            if (i==1 && naam=="cyl" && v[i].soort=='[') {
                for (auto& x:v[i].leden) start=std::max(start,decimalen(x,256));
            } else if (i+1!=v.size() || (naam!="cyl" && naam!="kegel")) maten(maten,v[i]);
        }
    }
    asplaats=asplaats && start>n && start>17;
    if (!asplaats) n=std::max(n,start);
    if (n>18) throw NietOndersteund("decimale schaal buiten bereik");
    Maat schaal=1;
    for (int i=3;i<n;++i) schaal*=10;
    for (const auto& op : ops.leden) {
        auto& b=g.ops.emplace_back(Bewerking{});
        b.algemeen=true;
        b.eenheid=schaal;
        if (oud(op)) {
            if (n!=3) throw NietOndersteund("randbewerking buiten µm-rooster");
            b=bewerking(op); b.algemeen=true;
            continue;
        }
        const auto& s=op.leden[0].tekst;
        if (s=="basis") b.soort=Soort::basis;
        else if (s=="min") b.soort=Soort::min;
        else if (s=="snij") b.soort=Soort::snij;
        else if (s=="plus") b.soort=Soort::plus;
        else if (s=="afrond_alles") {
            b.soort=Soort::afrond_alles;
            b.straal=micrometer(op.leden[1],n);
            if (b.straal<=0) throw std::runtime_error("ongeldige afronding");
            continue;
        } else throw NietOndersteund("onbekende bewerking "+s);
        auto& v=pak(op.leden[1],b.draai).leden;
        const auto& naam=v[0].tekst;
        if (naam=="omw" && v.size()==3) {
            b.vorm=Vorm::omw;
            b.richting={0,0,1};
            b.hoek=punt(v[2],n);
            for (auto& q:v[1].leden) {
                if (q.leden.size()!=2) throw std::runtime_error("ongeldig profiel");
                b.profiel.push_back({micrometer(q.leden[0],n),micrometer(q.leden[1],n)});
            }
            if (b.profiel.size()<3) throw std::runtime_error("onvolledig profiel");
            continue;
        }
        if (v.size()<3) throw NietOndersteund("onbekende vorm "+naam);
        if (!asplaats) b.hoek=punt(v[1],n);
        if (naam=="box" && v.size()==3) {
            b.maten=punt(v[2],n);
            for (auto x:b.maten) if (x<=0) throw std::runtime_error("ongeldige bak");
            continue;
        }
        b.straal=micrometer(v[2],n);
        if (naam=="bol" && v.size()==3) b.vorm=Vorm::bol;
        else if ((naam=="cyl" && v.size()==5) || (naam=="kegel" && v.size()==6)) {
            b.vorm=naam=="cyl" ? Vorm::cyl : Vorm::kegel;
            b.richting=richting(v.back());
            b.lengte=micrometer(v[v.size()-2],n);
            for (int j=0;j<3;++j) {
                Punt as{}; as[j]=1;
                if (b.richting==as) { b.as=j; b.maten[j]=b.lengte; }
            }
            b.eindstraal=naam=="cyl" ? b.straal : micrometer(v[3],n);
            if (b.lengte<=0 || b.eindstraal<0) throw std::runtime_error("ongeldige hoogte of straal");
            if (b.straal==b.eindstraal) b.vorm=Vorm::cyl;
        } else if (naam=="torus" && v.size()==6) {
            b.vorm=Vorm::torus;
            b.richting={0,0,1};
            b.eindstraal=micrometer(v[3],n);
            b.hoeken={micrometer(v[4],3),micrometer(v[5],3)};
            if (b.eindstraal<=0) throw std::runtime_error("ongeldige buisstraal");
        } else throw NietOndersteund("onbekende vorm "+naam);
        if (b.straal<0 || (!b.straal && b.vorm!=Vorm::kegel)) throw std::runtime_error("ongeldige straal");
    }
    if (asplaats) plaats_assen(g,ops,n,start);
}

// Geen conversie via double bij een zeer fijne as of een grote translatie.
// Behoud het oude rooster als het past om de bestaande algebraïsche
// kaarten en de exact gemeenschappelijke asplaats te kunnen gebruiken.
bool fijn(Geval& g,const Waarde& ops) {
    std::vector<Bewerking> rij;
    for (auto& op:ops.leden) {
        if (op.soort!='[' || op.leden.size()!=2) return false;
        auto& b=rij.emplace_back(Bewerking{});
        b.algemeen=true;
        auto& s=op.leden[0].tekst;
        if (s=="basis") b.soort=Soort::basis;
        else if (s=="min") b.soort=Soort::min;
        else if (s=="plus") b.soort=Soort::plus;
        else if (s=="snij") b.soort=Soort::snij;
        else return false;
        auto& v=pak(op.leden[1],b.draai).leden;
        if (v.empty()) return false;
        auto& naam=v.front().tekst;
        if (naam=="box" && v.size()==3) b.vorm=Vorm::box;
        else if (naam=="bol" && v.size()==3) b.vorm=Vorm::bol;
        else if (naam=="cyl" && v.size()==5) b.vorm=Vorm::cyl;
        else if (naam=="kegel" && v.size()==6) b.vorm=Vorm::kegel;
        else return false;
        auto q=std::make_shared<FijneMaten>();
        int n=3;
        for (std::size_t j=1;j<v.size();++j) {
            if (v[j].soort=='[') for (auto& x:v[j].leden) n=std::max(n,decimalen(x,256));
            else if (v[j].soort=='#') n=std::max(n,decimalen(v[j],256));
        }
        q->noemer=1;
        for (int j=3;j<n;++j) q->noemer=q->noemer*10;
        auto maat=[&](const Waarde& x){
            if (x.soort!='#') throw std::runtime_error("getal verwacht");
            return rooster(x,n);
        };
        auto vector=[&](const Waarde& x){
            if (x.soort!='[' || x.leden.size()!=3) throw std::runtime_error("drie getallen verwacht");
            return std::array<Geheel,3>{maat(x.leden[0]),maat(x.leden[1]),maat(x.leden[2])};
        };
        q->hoek=vector(v[1]);
        if (b.vorm==Vorm::box) {
            q->maten=vector(v[2]);
            for (auto& x:q->maten) if (x.teken()<=0) return false;
        } else {
            q->straal=maat(v[2]);
            if (q->straal.teken()<0 || (!q->straal.teken() && b.vorm!=Vorm::kegel)) return false;
            if (b.vorm!=Vorm::bol) {
                q->lengte=maat(v[v.size()-2]);
                q->eindstraal=b.vorm==Vorm::cyl?q->straal:maat(v[3]);
                if (q->lengte.teken()<=0 || q->eindstraal.teken()<0 ||
                    (!q->straal.teken() && !q->eindstraal.teken())) return false;
                if (!vergelijk(q->straal,q->eindstraal)) b.vorm=Vorm::cyl;
                if (v.back().soort=='"') {
                    auto as=richting(v.back());
                    for (int j=0;j<3;++j) q->richting[j]=as[j];
                } else q->richting=vector(v.back());
                if (!q->richting[0].teken() && !q->richting[1].teken() && !q->richting[2].teken()) return false;
            }
        }
        b.fijn=std::move(q);
    }
    g.ops=std::move(rij);
    return true;
}

bool identiek(const Waarde& a, const Waarde& b) {
    return a.soort == b.soort && a.tekst == b.tekst && a.sleutel == b.sleutel &&
           std::equal(a.leden.begin(),a.leden.end(),b.leden.begin(),b.leden.end(),identiek);
}

// Alleen direct na de basis A geldt hier dat het huidige materiaal heel A is.
// A min (B snij A) = A min B. Ook A snij (B snij A) = A snij B.
// Vergelijk de gehele invoerboom, inclusief oorspronkelijke getalnotaties.
std::optional<Waarde> vereenvoudig(const Waarde& ops) {
    if (ops.leden.size() < 2) return {};
    const auto& a = ops.leden[0];
    const auto& b = ops.leden[1];
    if (a.soort != '[' || b.soort != '[' || a.leden.size() != 2 || b.leden.size() != 2 ||
        a.leden[0].tekst != "basis" || (b.leden[0].tekst != "min" && b.leden[0].tekst != "snij"))
        return {};
    const auto& basis = a.leden[1];
    const auto& vorm = b.leden[1];
    const bool draai = vorm.soort == '[' && vorm.leden.size() == 6 && vorm.leden[0].tekst == "draai";
    if (draai && (basis.soort != '[' || basis.leden.size() != 6 || basis.leden[0].tekst != "draai" ||
                  !std::equal(vorm.leden.begin()+2,vorm.leden.end(),basis.leden.begin()+2,identiek)))
        return {};
    const auto& snede = draai ? vorm.leden[1] : vorm;
    if (snede.soort != '[' || snede.leden.size() != 3 || snede.leden[0].tekst != "doorsnede") return {};
    for (int j : {1,2}) {
        if (!identiek(draai ? basis.leden[1] : basis,snede.leden[j])) continue;
        Waarde uit = ops;
        auto& v = uit.leden[1].leden[1];
        (draai ? v.leden[1] : v) = snede.leden[3-j];
        return uit;
    }
    return {};
}

bool is_snede(const Waarde& w) {
    if (w.soort!='[' || w.leden.empty()) return false;
    auto& naam=w.leden.front().tekst;
    return naam=="doorsnede" || (naam=="draai" && w.leden.size()==6 && is_snede(w.leden[1]));
}

bool geneste_snede(const Waarde& ops) {
    return std::any_of(ops.leden.begin(),ops.leden.end(),[](auto& op) {
        return op.leden.size()==2 && is_snede(op.leden[1]);
    });
}

// Elke geneste doorsnede is een conjunctie. Bewaar alle vormvoorwaarden
// bij dezelfde operand, ook bij min en plus. Een plaatsing van de hele
// doorsnede werkt op ieder blad. De maatlezer ziet één gedeeld rooster.
Waarde splits_sneden(const Waarde& ops,std::vector<std::size_t>& vervolg,bool met_bewerking) {
    Waarde rij{'['};
    const Waarde snij{'"',{},"snij"};
    for (auto& op:ops.leden) {
        if(met_bewerking && (op.leden.size()!=2 || !is_snede(op.leden[1]))){
            rij.leden.push_back(op);
            continue;
        }
        if (op.soort!='[' || op.leden.size()!=2 || op.leden[0].soort!='"')
            throw NietOndersteund("vormbewerking verwacht bij doorsnede");
        auto& soort=op.leden[0];
        if (soort.tekst!="basis" && soort.tekst!="plus" && soort.tekst!="min" && soort.tekst!="snij")
            throw NietOndersteund("randbewerking bij doorsnede");
        const auto begin=rij.leden.size();
        auto voeg=[&](auto& zelf,const Waarde& w,const Waarde* draai)->void {
            if (w.soort!='[' || w.leden.empty()) throw NietOndersteund("vorm in doorsnede ontbreekt");
            auto& naam=w.leden[0].tekst;
            if (naam=="doorsnede") {
                if (w.leden.size()!=3) throw NietOndersteund("doorsnede verwacht twee vormen");
                zelf(zelf,w.leden[1],draai);
                zelf(zelf,w.leden[2],draai);
                return;
            }
            if (naam=="draai" && w.leden.size()==6 && is_snede(w.leden[1])) {
                if (draai) throw NietOndersteund("geneste draaiingen van een doorsnede");
                zelf(zelf,w.leden[1],&w);
                return;
            }
            const auto i=rij.leden.size();
            if (i!=begin) vervolg.push_back(i);
            Waarde v=w;
            if (draai) {
                Waarde d{'[',{},{},{draai->leden[0],std::move(v)}};
                d.leden.insert(d.leden.end(),draai->leden.begin()+2,draai->leden.end());
                v=std::move(d);
            }
            rij.leden.push_back({'[',{},{},{i==begin ? soort:snij,std::move(v)}});
        };
        voeg(voeg,op.leden[1],nullptr);
    }
    return rij;
}
void lees_sneden(Geval& g,const Waarde& ops) {
    std::vector<std::size_t> vervolg;
    auto rij=splits_sneden(ops,vervolg,false);
    try { algemeen(g,rij); }
    catch (const std::runtime_error&) { if (!fijn(g,rij)) throw; }
    for (auto i:vervolg) g.ops[i].soort=Soort::doorsnede;
}

// Een lengtemaat, hoek of selectievraag hoeft niet op het rooster van
// het oudere receptformaat te liggen. Bewaar ook het laatste cijfer van de invoer.
namespace bewerkingen {
using namespace bew;
void eis(bool ok,const std::string& wat){
    if(!ok) throw NietOndersteund(wat);
}
void velden(const Waarde& w,std::initializer_list<std::string_view> namen){
    eis(w.soort=='{',"opties verwacht");
    for(auto& x:w.leden)
        eis(std::find(namen.begin(),namen.end(),x.sleutel)!=namen.end(),"onbekende optie "+x.sleutel);
}
const auto& lijst(const Waarde& w,std::size_t n=0){
    eis(w.soort=='[' && (!n || w.leden.size()==n),"ongeldige lijst in bewerking");
    return w.leden;
}
R getal(const Waarde& w){
    int n=decimalen(w,256);
    Z d(1);
    for(int j=0;j<n;++j) d=d*10;
    return R(Q(rooster(w,n),d));
}
R positief(const Waarde& w){
    auto d=getal(w);
    eis(d>0,"positieve maat verwacht");
    return d;
}
P punt3(const Waarde& w){
    const auto& a=lijst(w,3);
    return {getal(a[0]),getal(a[1]),getal(a[2])};
}
void vorm(Op& b,const Waarde& w){
    auto& a=lijst(w);
    eis(!a.empty() && a[0].soort=='"',"vorm ontbreekt");
    b.vorm=a[0].tekst;
    auto& s=b.vorm;
    if(s=="draai" && !b.draai && a.size()==6){
        b.draai=true;
        b.rotas=punt3(a[2]); b.graden=getal(a[3]);
        b.centrum=punt3(a[4]); b.schuif=punt3(a[5]);
        eis(b.rotas!=P{},"draaias ontbreekt");
        vorm(b,a[1]);
    } else if(s=="box" && a.size()==3){
        b.hoek=punt3(a[1]); b.maten=punt3(a[2]);
        for(auto& x:b.maten) eis(x>0,"ongeldige bak");
    } else if((s=="cyl" && a.size()==5)||(s=="kegel" && a.size()==6)){
        b.hoek=punt3(a[1]); b.straal=getal(a[2]);
        b.eindstraal=s=="cyl"?b.straal:getal(a[3]);
        eis(b.straal>=0 && b.eindstraal>=0 && b.straal+b.eindstraal>0,"ongeldige stralen");
        b.lengte=positief(a[a.size()-2]);
        if(a.back().soort=='"'){
            b.as=int(std::string("xyz").find(a.back().tekst));
            eis(a.back().tekst.size()==1 && b.as>=0,"ongeldige as");
            b.richting=as(b.as);
        } else {
            b.richting=punt3(a.back());
            eis(b.richting!=P{},"as ontbreekt");
            b.as=-1;
            for(int j=0;j<3;++j) if(b.richting[j]>0 && b.richting==b.richting[j]*as(j)) b.as=j;
        }
        if(b.as>=0) b.maten[b.as]=b.lengte;
    } else if((s=="bol" && a.size()==3)||(s=="torus" && a.size()==6)){
        b.hoek=punt3(a[1]); b.straal=positief(a[2]);
        if(s=="torus"){
            b.eindstraal=positief(a[3]); b.begin=getal(a[4]); b.eind=getal(a[5]);
            b.richting=as(2);
        }
    } else if((s=="omw" && a.size()==3) ||
              ((s=="prism_x"||s=="prism_y"||s=="prism_z") && a.size()==4)){
        for(auto& p:lijst(a[1])){
            auto& v=lijst(p,2);
            b.profiel.push_back({getal(v[0]),getal(v[1])});
        }
        eis(b.profiel.size()>=3,"onvolledig profiel");
        if(s=="omw") b.hoek=punt3(a[2]);
        else {
            b.as=s.back()-'x';
            b.hoek[b.as]=getal(a[2]);
            b.maten[b.as]=b.lengte=positief(a[3]);
        }
    } else throw NietOndersteund("onbekende of ongeldige vorm "+s);
}
std::vector<veeg::Lus10> doorsnede(const Waarde& w){
    std::vector<veeg::Lus10> uit;
    for(auto& lus:lijst(w)){
        auto& l=lijst(lus);
        auto& v=uit.emplace_back();
        if(l.size()==3 && l[0].tekst=="cirkel"){
            v.punten.push_back(punt3(l[1]));
            v.straal=positief(l[2]);
        } else {
            eis(l.size()==2 && l[0].tekst=="veelhoek","ongeldige profiellus");
            for(auto& p:lijst(l[1])) v.punten.push_back(punt3(p));
            eis(v.punten.size()>=3,"te korte profiellus");
        }
    }
    eis(!uit.empty(),"leeg veegprofiel");
    return uit;
}

VeegRecept lees_veeg(const Waarde& ops){
    if(ops.leden.empty()) return {};
    auto& basis=ops.leden.front().leden;
    if(basis.size()<2 || basis[0].tekst!="basis" || basis[1].leden.empty() ||
       basis[1].leden[0].tekst!="veeg") return {};
    lijst(ops);
    lijst(ops.leden.front(),2);
    auto& w=lijst(basis[1],2)[1];
    auto& pad=lijst(w.vereist("pad"));
    eis(!pad.empty(),"leeg veegpad");
    auto o=std::make_shared<veeg::Recept>();
    o->soort=pad[0].tekst;
    if(o->soort=="boog" && pad.size()==4){
        // De veegroute van veeg10 kent enkel een vast profiel en vlakke uiteinden.
        velden(w,{"profiel","pad"});
        eis(ops.leden.size()==1,"bewerking na deelomwenteling niet ondersteund");
        o->profiel=doorsnede(w.vereist("profiel"));
        o->pad={punt3(pad[1]),punt3(pad[2])};
        o->graden=positief(pad[3]);
        return o;
    }
    o->profiel=doorsnede(w.vereist("profiel"));
    if(o->soort=="veelhoekpad"){
        velden(w,{"profiel","pad"});
        eis(pad.size()==3,"veelhoekpad zonder hoeksoort");
        o->hoek=pad[2].tekst;
        eis(o->hoek=="rond" || o->hoek=="verstek","onbekende hoeksoort");
        for(auto& knoop:lijst(pad[1])){
            P p;
            int j=0;
            for(auto& x:lijst(knoop,3)){
                if(x.soort=='['){
                    auto& a=lijst(x,2);
                    eis(a[0].tekst=="wortel","onbekende padcoördinaat");
                    p[j++]=wortel(getal(a[1]));
                } else p[j++]=getal(x);
            }
            o->pad.push_back(p);
        }
        eis(o->pad.size()>=3,"te kort veelhoekpad");
    } else if(o->soort=="schroeflijn"){
        velden(w,{"profiel","pad","stand","einde"});
        eis(pad.size()==5,"onvolledige schroeflijn");
        o->pad={punt3(pad[1]),punt3(pad[2])};
        o->spoed=getal(pad[3]);
        o->windingen=positief(pad[4]);
        if(auto p=w.veld("einde")) o->einde=p->tekst;
        if(auto p=w.veld("stand")) o->stand=p->tekst;
    } else {
        velden(w,{"profiel","pad","eindprofiel"});
        eis(((o->soort=="boog" && pad.size()==5) || (o->soort=="lijn" && pad.size()==4))
            && pad.back().tekst=="lineair","onbekend pad of profielverloop");
        o->pad={punt3(pad[1]),punt3(pad[2])};
        if(o->soort=="boog") o->graden=positief(pad[3]);
        o->eindprofiel=doorsnede(w.vereist("eindprofiel"));
    }
    if(ops.leden.size()!=1){
        auto& plus=lijst(lijst(ops,2)[1],2);
        eis(plus[0].tekst=="plus","onbekende bewerking na veeg");
        vorm(o->toevoeging.emplace(),plus[1]);
    }
    return o;
}

void rand(Op& b,const Waarde& sel,const Waarde& a){
    velden(sel,{"soort","lijst"});
    eis(sel.vereist("soort").tekst=="randen","randkeuze verwacht");
    for(auto& e:lijst(sel.vereist("lijst"))){
        auto& v=lijst(e,2);
        b.randen.push_back({punt3(v[0]),punt3(v[1])});
    }
    eis(!b.randen.empty(),"lege randkeuze");
    if(a.soort=='#'){ b.d=b.d2=positief(a);return; }
    bool rond=b.soort=="afrond";
    if(auto p=a.veld("vlak")){
        auto& v=lijst(*p);
        eis(!v.empty(),"leeg referentievlak");
        if(v[0].soort=='[') for(auto& q:v) b.punten.push_back(punt3(q));
        else b.punten.push_back(punt3(*p));
    }
    if(auto w=a.veld("verloop")){
        if(rond) velden(a,{"verloop"});
        else velden(a,{"verloop","vlak"});
        for(auto& k:lijst(*w)){
            auto& v=lijst(k,rond?2:3);
            auto x=getal(v[1]),y=rond?x:getal(v[2]);
            eis(x>=0 && y>=0 && (rond||x>0||y>0),"ongeldig verloop");
            eis(!b.punten.empty() || x==y,"referentievlak ontbreekt");
            b.verloop.push_back({punt3(v[0]),x,y});
        }
        eis(b.verloop.size()>=2,"onvolledig verloop");
    } else {
        eis(!rond && !b.punten.empty(),"ongeldige randparameters");
        if(auto paar=a.veld("afstanden")){
            velden(a,{"afstanden","vlak"});
            auto& v=lijst(*paar,2);
            b.d=positief(v[0]); b.d2=positief(v[1]);
        } else {
            velden(a,{"afstand","hoek","vlak"});
            b.d=positief(a.vereist("afstand"));
            b.hoekgraden=positief(a.vereist("hoek")); b.met_hoek=true;
            eis(b.hoekgraden<180,"ongeldige afschuinhoek");
        }
    }
}
Ops lees(const Waarde& rij){
    if(geneste_snede(rij)){
        std::vector<std::size_t> vervolg;
        auto uit=lees(splits_sneden(rij,vervolg,true));
        // Alleen bij basis en snij mag de conjunctie plat. Bewaar
        // de groepering van een samengestelde plus- of minoperand.
        for(auto j:vervolg) if(uit[j-1].soort!="basis" && uit[j-1].soort!="snij")
            uit[j].soort="doorsnede";
        return uit;
    }
    Ops uit;
    for(auto& op:lijst(rij)){
        auto& v=lijst(op);
        eis(v.size()>=2 && v[0].soort=='"',"onvolledige bewerking");
        auto& b=uit.emplace_back();
        auto& s=b.soort=v[0].tekst;
        eis((s=="basis")== (uit.size()==1),"basis verwacht als eerste bewerking");
        if(s=="basis"||s=="min"||s=="plus"||s=="snij"){
            lijst(op,2); vorm(b,v[1]);
        } else if(s=="afschuin"||s=="afrond"){
            lijst(op,3); rand(b,v[1],v[2]);
        } else {
            const bool direct=s=="verwijder" || s=="verplaats" || s=="verschuif";
            eis(direct||s=="lossing"||s=="schil"||s=="verdik"||s=="offset","onbekende bewerking "+s);
            std::size_t n=s=="lossing"?5:(s=="offset"||s=="verwijder")?2:3;
            eis(v.size()==n || (!direct && v.size()==n+1),"aantal parameters van "+s);
            if(s!="offset"){
                velden(v[1],{"soort","punten"});
                eis(v[1].vereist("soort").tekst=="vlakken","vlakkenkeuze verwacht");
                for(auto& p:lijst(v[1].vereist("punten"))) b.punten.push_back(punt3(p));
            }
            if(direct){
                eis(!b.punten.empty(),"lege vlakkeuze");
                if(s=="verplaats") b.schuif=punt3(v[2]);
                if(s=="verschuif") b.d=getal(v[2]);
            } else if(s=="lossing"){
                b.richting=punt3(v[2]); b.neutraal=punt3(v[3]); b.hoekgraden=getal(v[4]);
                eis(b.richting!=P{} && abs(b.hoekgraden)<90,"ongeldige lossing");
                if(v.size()>n){
                    velden(v[n],{"scheiding"});
                    if(auto p=v[n].veld("scheiding")){
                        eis(p->soort=='t'||p->soort=='f',"booleaanse scheiding verwacht");
                        b.scheiding=p->soort=='t';
                    }
                }
            } else {
                b.d=s=="offset"?getal(v[1]):positief(v[2]);
                b.zijde=s=="schil"?"binnen":"buiten";
                if(v.size()>n){
                    if(s=="offset") velden(v[n],{"verbinding"});
                    else velden(v[n],{"verbinding","zijde"});
                    if(auto p=v[n].veld("verbinding")){
                        eis(p->tekst=="boog"||p->tekst=="snij","onbekende verbinding");
                        b.snij=p->tekst=="snij";
                    }
                    if(auto p=v[n].veld("zijde")){
                        b.zijde=p->tekst;
                        eis(b.zijde=="binnen"||b.zijde=="buiten"||(s=="verdik"&&b.zijde=="beide"),"onbekende zijde");
                    }
                }
            }
        }
    }
    eis(!uit.empty(),"lege bewerking");
    return uit;
}
}

// Patroon van een gereedschap: ["min" | "plus", ["patroon", vorm, [stap, aantal], ...]] is dezelfde
// bewerking met de vorm op elk roosterpunt van het patroon (de vorm verschoven over i * stap per
// richting, i = 0 .. aantal - 1), zoals een reeks boringen in één keer. De vorm heeft zijn
// plaatsingspunt als eerste argument (box, cyl, bol, kegel, torus). Decimaal exact opgeteld.
struct Decimaal { std::int64_t m = 0; int e = 0; }; // m * 10^e
Decimaal decimaal(const std::string& t) {
    Decimaal d;
    std::size_t i = 0;
    bool min = i < t.size() && t[i] == '-';
    if (min || (i < t.size() && t[i] == '+')) ++i;
    bool punt = false;
    for (; i < t.size() && t[i] != 'e' && t[i] != 'E'; ++i) {
        if (t[i] == '.') { punt = true; continue; }
        if (t[i] < '0' || t[i] > '9') throw std::runtime_error("patroon: ongeldig getal");
        if (d.m > (std::int64_t(1) << 58)) throw NietOndersteund("patroon: getal te lang");
        d.m = d.m*10+(t[i]-'0');
        if (punt) --d.e;
    }
    if (i < t.size()) d.e += std::stoi(t.substr(i+1));
    if (min) d.m = -d.m;
    return d;
}
std::string tekst(Decimaal d) {
    while (d.e > 0) { d.m *= 10; --d.e; }
    std::string t = std::to_string(d.m < 0 ? -d.m : d.m);
    if (d.e < 0) {
        const std::size_t k = std::size_t(-d.e);
        if (t.size() <= k) t.insert(0,k+1-t.size(),'0');
        t.insert(t.size()-k,".");
    }
    return (d.m < 0 ? "-" : "")+t;
}
Decimaal som(Decimaal a, Decimaal b) {
    while (a.e > b.e) { a.m *= 10; --a.e; }
    while (b.e > a.e) { b.m *= 10; --b.e; }
    return {a.m+b.m,a.e};
}
std::optional<Waarde> patronen(const Waarde& ops) {
    auto is_patroon = [](const Waarde& op) {
        return op.soort == '[' && op.leden.size() == 2 && op.leden[1].soort == '[' &&
               !op.leden[1].leden.empty() && op.leden[1].leden[0].tekst == "patroon";
    };
    if (std::none_of(ops.leden.begin(),ops.leden.end(),is_patroon)) return {};
    Waarde uit = ops;
    uit.leden.clear();
    for (const auto& op : ops.leden) {
        if (!is_patroon(op)) { uit.leden.push_back(op); continue; }
        const auto& p = op.leden[1].leden;
        if (op.leden[0].tekst != "min" && op.leden[0].tekst != "plus")
            throw NietOndersteund("patroon alleen bij min of plus");
        if (p.size() < 3 || p[1].soort != '[' || p[1].leden.size() < 2 || p[1].leden[1].soort != '[' ||
            p[1].leden[1].leden.size() != 3)
            throw std::runtime_error("patroon: vorm met plaatsingspunt verwacht");
        const auto& naam = p[1].leden[0].tekst;
        if (naam != "box" && naam != "cyl" && naam != "bol" && naam != "kegel" && naam != "torus")
            throw NietOndersteund("patroon van een " + naam);
        std::vector<std::pair<std::array<Decimaal,3>,long>> richtingen;
        for (std::size_t j = 2; j < p.size(); ++j) {
            const auto& r = p[j];
            if (r.soort != '[' || r.leden.size() != 2 || r.leden[0].soort != '[' || r.leden[0].leden.size() != 3 ||
                r.leden[1].soort != '#')
                throw std::runtime_error("patroon: [stap, aantal] verwacht");
            std::array<Decimaal,3> stap;
            for (int k = 0; k < 3; ++k) stap[k] = decimaal(r.leden[0].leden[k].tekst);
            const long n = std::stol(r.leden[1].tekst);
            if (n < 1 || n > 100000) throw NietOndersteund("patroon: aantal buiten bereik");
            richtingen.push_back({stap,n});
        }
        std::array<Decimaal,3> basis;
        for (int k = 0; k < 3; ++k) basis[k] = decimaal(p[1].leden[1].leden[k].tekst);
        std::vector<long> i(richtingen.size(),0);
        for (;;) {
            Waarde w = op;
            w.leden[1] = p[1];
            for (int k = 0; k < 3; ++k) {
                Decimaal x = basis[k];
                for (std::size_t j = 0; j < richtingen.size(); ++j)
                    x = som(x,{richtingen[j].first[k].m*i[j],richtingen[j].first[k].e});
                w.leden[1].leden[1].leden[k].tekst = tekst(x);
            }
            uit.leden.push_back(std::move(w));
            std::size_t j = richtingen.size();
            while (j-- > 0) {
                if (++i[j] < richtingen[j].second) break;
                i[j] = 0;
            }
            if (j == std::size_t(-1)) break;
        }
    }
    return uit;
}

void vul(Geval& g, const Waarde& w, bool fase5) {
    const auto* naam = w.veld("naam");
    if (!naam || naam->soort != '"') throw std::runtime_error("naam ontbreekt");
    g.naam = naam->tekst;
    const auto* groep = w.veld("groep");
    if (groep && groep->soort == '"') g.groep = groep->tekst;
    const auto* ref = w.veld("ref");
    if (ref && ref->soort != 'n') {
        const char* begin = ref->tekst.data();
        const char* einde = begin + ref->tekst.size();
        if (ref->soort != '#' || std::from_chars(begin, einde, g.ref.emplace()).ec != std::errc{})
            throw std::runtime_error("ongeldige referentie");
    }
    const auto* exact = w.veld("exact");
    if (exact && exact->soort == '"') g.exact = exact->tekst;
    const auto* ops = w.veld("ops");
    if (!ops || ops->soort != '[' || ops->leden.empty())
        throw std::runtime_error("geen bewerkingen");
    const auto uitgeschreven = patronen(*ops);
    if (uitgeschreven) ops = &*uitgeschreven;
    g.ops.reserve(ops->leden.size());
    if (fase5) {
        const auto korter = vereenvoudig(*ops);
        if (korter) ops = &*korter;
        try {
            for (const auto& op : ops->leden) g.ops.push_back(bewerking(op));
            const auto cyl=[](auto& b){return b.vorm==Vorm::cyl;};
            if (!std::all_of(g.ops.begin(),g.ops.end(),cyl) &&
                !(g.ops.size()==2 && g.ops[0].vorm==Vorm::box && cyl(g.ops[1]) && g.ops[1].as!=1))
                return;
        } catch (const std::runtime_error&) {}
        g.ops.clear();
        if (geneste_snede(*ops)) {
            lees_sneden(g,*ops);
            return;
        }
        try { algemeen(g,*ops); }
        catch (const std::runtime_error&) { if (!fijn(g,*ops)) throw; }
    } else for (const auto& op : ops->leden) g.ops.push_back(bewerking(op));
}

}

std::vector<Geval> lees_bank(std::string_view json, bool fase5) {
    std::vector<Geval> gevallen;
    Lezer(json).bank([&](const Waarde& w) {
        auto& g = gevallen.emplace_back();
        try {
            vul(g, w, fase5);
        } catch (const NietOndersteund& e) {
            g.ondersteund = false;
            g.fout = e.what();
        } catch (const std::runtime_error& e) {
            g.fout = e.what();
        }
    });
    return gevallen;
}

Recept zoek_recept(std::string_view json,std::string_view naam,BewRecept* extra,VeegRecept* veegop) {
    Recept recept;
    if(extra) *extra={};
    if(veegop) veegop->reset();
    Lezer(json).bank([&](Waarde w) {
        const auto* id=w.veld("naam");
        if (!id || id->soort!='"' || id->tekst!=naam) return;
        if (recept) throw NietOndersteund("dubbele receptnaam");
        w.leden.erase(std::remove_if(w.leden.begin(),w.leden.end(),[](const Waarde& v) {
            return v.sleutel!="naam" && v.sleutel!="ops";
        }),w.leden.end());
        if(veegop) if(auto rij=w.veld("ops")) *veegop=bewerkingen::lees_veeg(*rij);
        if(extra) if(auto rij=w.veld("ops")) {
            for(auto& v:rij->leden) if(!v.leden.empty()){
                auto& s=v.leden[0].tekst;
                if((s=="afschuin"||s=="afrond") && v.leden.size()>1){
                    auto k=v.leden[1].veld("soort");
                    if(k && (k->tekst=="boven_rand" || k->tekst=="lang_y" || k->tekst=="namen"))
                        continue;
                }
                if(s=="afschuin"||s=="afrond"||s=="lossing"||s=="schil"||s=="verdik"||s=="offset"||
                   s=="verwijder"||s=="verplaats"||s=="verschuif"){
                    *extra=[r=*rij]{ return bewerkingen::lees(r); };
                    break;
                }
            }
        }
        recept=[w=std::move(w)] {
            Geval g;
            try { vul(g,w,true); }
            catch (const std::runtime_error& e) {
                if (auto* ops=w.veld("ops"); ops && geneste_snede(*ops))
                    throw NietOndersteund(e.what());
                throw;
            }
            return std::move(g.ops);
        };
    });
    return recept;
}

// Zelfde JSON-lezer als voor zoek_recept. Alleen de vorm en zijn maatrijen
// gaan naar de rekenroute, ook als het recept referentievelden bevat.
static std::optional<spline11::Opdracht> maatrijen(std::string_view bank,std::string_view naam,
                                                std::string_view route) {
    using spline11::eis;
    std::optional<spline11::Opdracht> opdracht;
    if (bank.find(route)==std::string_view::npos) return {};
    Lezer(bank).bank([&](const Waarde& w) {
        const auto* id=w.veld("naam");
        const auto* ops=w.veld("ops");
        if (!id || id->tekst!=naam || !ops || ops->leden.empty()) return;
        const auto& op=ops->leden.front();
        const auto& a=op.leden;
        if (a.empty() || a[0].tekst!=route) return;
        eis(!opdracht && ops->soort=='[' && ops->leden.size()==1 && op.soort=='[' &&
            a.size()==3 && a[1].soort=='"' && a[2].soort=='{',"ongeldige splineopdracht");
        auto& o=opdracht.emplace();
        o.soort=a[1].tekst;
        for (const auto& veld:a[2].leden) {
            eis(veld.soort=='[' && !veld.leden.empty(),"lege maatrij");
            auto& rij=o.maten[veld.sleutel];
            for (const auto& g:veld.leden) {
                double x=0;
                const auto* eind=g.tekst.data()+g.tekst.size();
                auto p=std::from_chars(g.tekst.data(),eind,x);
                eis(g.soort=='#' && p.ec==std::errc{} && p.ptr==eind && std::abs(x)<=1e5,
                    "ongeldig getal in splineopdracht");
                rij.push_back(x);
            }
        }
    });
    return opdracht;
}

std::optional<spline11::Opdracht> spline11::zoek(std::string_view bank,std::string_view naam) {
    return maatrijen(bank,naam,"spline11");
}

std::vector<Geval> lees_proefbank(std::string_view json) {
    auto bank = lees_bank(json);
    bank.erase(std::remove_if(bank.begin(),bank.end(),[](const auto& g) {
        return g.groep.compare(0,9,"algemeen ") == 0;
    }),bank.end());
    return bank;
}

std::string citeer(std::string_view tekst) {
    constexpr char hex[] = "0123456789abcdef";
    std::string s = "\"";
    for (char c : tekst) {
        const auto u = static_cast<unsigned char>(c);
        if (u < 32) {
            s += "\\u00";
            s += hex[u >> 4];
            s += hex[u & 15];
        } else {
            if (c == '"' || c == '\\') s += '\\';
            s += c;
        }
    }
    return s + '"';
}

}
