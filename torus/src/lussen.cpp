// Bogen van een snede ordenen en tot gesloten lussen verbinden.
#include "torus.h"
#include <algorithm>
#include <stdexcept>

namespace omwenteling {
int vergelijk(const Snede& s,const Stuk& stuk,const Plaats& a,const Plaats& b) {
    auto plaats=[&](const Plaats& p) {
        const auto& boog=s.bogen.at(p.boog);
        const int l=algebra::vergelijk(p.parameter,boog.laag);
        const int h=algebra::vergelijk(p.parameter,boog.hoog);
        if (l<0 || h>0) throw std::out_of_range("parameter buiten boog");
        for (size_t i=0;i<stuk.stappen.size();i++) {
            auto stap=stuk.stappen[i];
            if (stap.boog!=p.boog) continue;
            if (l && h) return 2*i+1;
            const auto j=i+((stap.richting>0 && !h) || (stap.richting<0 && !l));
            return stuk.gesloten && j==stuk.stappen.size() ? size_t(0) : 2*j;
        }
        throw std::invalid_argument("boog buiten stuk");
    };
    auto x=plaats(a),y=plaats(b);
    if (x!=y) return x<y ? -1 : 1;
    return x%2 ? stuk.stappen[x/2].richting*algebra::volgorde(a.parameter,b.parameter) : 0;
}

Breuk tussen(const Reeel& a, const Reeel& b) {
    if (vergelijk(a,b)>=0) throw std::invalid_argument("geen open interval");
    while (vergelijk(a.hoog(),b.laag())>=0) {
        a.verfijn();
        b.verfijn();
    }
    // Een klein dyadisch monster blijft goedkoop na eerdere verfijningen.
    const auto& l=a.hoog();
    const auto& h=b.laag();
    for (size_t i=0;;++i) {
        Geheel m=l.t.schuif(i).deel_vloer(l.n)+1;
        if (vergelijk(m*h.n,h.t.schuif(i))<0) return {m,Geheel(1).schuif(i)};
    }
}

void verbind(Snede& snede) {
    std::vector<std::vector<Stap>> buren(snede.knopen.size());
    std::vector<bool> gezien(snede.bogen.size());
    snede.stukken.clear();
    for (std::size_t i=0; i<snede.bogen.size(); ++i) {
        auto& b=snede.bogen[i];
        buren.at(b.van).push_back({i,1});
        buren.at(b.tot).push_back({i,-1});
    }
    auto stop=[&](std::size_t k) {
        return buren[k].size()!=2 || snede.knopen[k].singulier;
    };
    auto volg=[&](std::size_t begin, Stap stap) {
        if (gezien[stap.boog]) return;
        Stuk stuk{};
        for (;;) {
            auto& b=snede.bogen[stap.boog];
            gezien[stap.boog]=true;
            stuk.stappen.push_back(stap);
            const auto eind=stap.richting>0 ? b.tot : b.van;
            if (eind==begin) { stuk.gesloten=true; break; }
            if (stop(eind)) break;
            auto& paar=buren[eind];
            stap=paar[paar[0].boog==stap.boog ? 1 : 0];
            if (gezien[stap.boog]) throw std::logic_error("dubbele boog in lus");
        }
        const auto eerste=stuk.stappen.front();
        if (eerste.richting!=snede.bogen[eerste.boog].orientatie) {
            std::reverse(stuk.stappen.begin(),stuk.stappen.end());
            for (auto& s : stuk.stappen) s.richting=-s.richting;
        }
        snede.stukken.push_back(std::move(stuk));
    };
    for (std::size_t k=0;k<buren.size();++k) {
        if (buren[k].size()==2 && snede.bogen[buren[k][0].boog].rakend &&
            snede.bogen[buren[k][1].boog].rakend) snede.knopen[k].singulier=false;
        if (buren[k].size()>2) snede.knopen[k].singulier=true;
    }
    for (std::size_t k=0;k<buren.size();++k) {
        if (stop(k)) for (auto b:buren[k]) volg(k,b);
    }
    for (std::size_t k=0;k<buren.size();++k)
        for (auto b:buren[k]) volg(k,b);
}
}
