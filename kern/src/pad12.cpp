// Vegen langs een samengesteld pad: recept lezen en maten van het net.
#include "instructie.h"
#include "pad12.h"
#include "../tools/parameters.h"

namespace wkern::pad12 {

// Maten van het veelvlak zelf, uitsluitend voor constructies op netprecisie.
M netmaat(const Net& net) {
    M m;
    auto punt=[&](Id i) {
        auto q=net.monsters.at(i);
        return P{float(q[0]/1000),float(q[1]/1000),float(q[2]/1000)};
    };
    for (auto [i,j,k]:net.driehoeken) {
        P a=punt(i),n=kruis(punt(j)-a,punt(k)-a);
        m.v+=dot(a,n)/6;
        m.a+=norm(n)/2;
    }
    return m;
}

std::optional<Bouw> maak_pad(const std::string& bank,const std::string& naam) {
    if (bank.find("\"pad12\"")==std::string::npos) return {};
    // De runner heeft deze JSON al syntactisch getoetst en de parameters ingevuld.
    auto lijst=parameters::Lezer{bank}.waarde();
    const auto* ops=parameters::route_ops(lijst,naam,"pad12");
    if (!ops) return {};
    const auto& a=ops->a.front().a;
    eis(ops->a.size()==1 && a.size()==3 && a[1].soort=='"' && a[2].soort=='[',
        "ongeldig padrecept");
    Rij d;
    for (auto& w:a[2].a) {
        eis(w.soort=='#',"padmaat ontbreekt");
        double x=std::stod(w.s);
        eis(instr::abs(x)<=1e4,"padmaat buiten bereik");
        d.push_back(x);
    }
    const auto& s=a[1].s;
    if (s=="sluiting") return sluiting(d);
    throw NietOndersteund("samengestelde padbeweging vereist een algemene contact- en snijbewerking");
}
}
