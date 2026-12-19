#pragma once
// Welke dragers de materiaalvraag beïnvloeden, via een gereduceerd geordend beslissingsdiagram.
#include "snijkaart.h"
#include <algorithm>
#include <map>
#include <tuple>

namespace wkern::vrij::rand {

// Gereduceerd geordend binair beslissingsdiagram van de materiaalvraag.
// Alleen de nultekens zijn variabelen. Knoop 0 is leeg, knoop 1 materiaal.
inline std::vector<bool> invloed(const Model& m,const std::pmr::vector<int>& teken) {
    using Index=std::size_t;
    struct Knoop { Id i; Index neg,pos; };
    std::vector<Knoop> rij{{geen,0,0},{geen,1,1}};
    std::map<std::tuple<Id,Index,Index>,Index> uniek;
    auto toets=[&](Id i,Index neg,Index pos) {
        if (neg==pos) return neg;
        auto [p,nieuw]=uniek.emplace(std::make_tuple(i,neg,pos),rij.size());
        if (nieuw) rij.push_back({i,neg,pos});
        return p->second;
    };
    Index materiaal=0;
    for (auto& op:m.ops) {
        // De vorm is een conjunctie. Sorteer op bron zodat kopieën
        // van een drager in beide richtingen hetzelfde teken krijgen.
        std::map<Id,int> eis;
        bool leeg=false;
        for (Id j=op.begin;j<op.eind;++j) {
            Id i=m.bron[j];
            int z=m.zin[j];
            if (!z) continue;
            if (teken[i]) leeg=teken[i]*z>0;
            else leeg=eis.emplace(i,z).first->second!=z;
            if (leeg) break;
        }
        Index vorm=leeg?0:1;
        if (!leeg) for (auto [i,z]:eis)
            vorm=z>0?toets(i,vorm,0):toets(i,0,vorm);

        // Neem telkens het hoogste dragernummer eerst. Nieuwe bladeren
        // hebben doorgaans hogere nummers dan de bestaande uitdrukking.
        std::map<std::pair<Index,Index>,Index> berekend;
        auto pas_toe=[&](auto& zelf,Index a,Index b)->Index {
            if (op.soort==Soort::min) {
                if (!a || b==1 || a==b) return 0;
                if (!b) return a;
            } else if (op.soort==Soort::snij) {
                if (!a || !b) return 0;
                if (b==1 || a==b) return a;
                if (a==1) return b;
            } else {
                if (a==1 || b==1) return 1;
                if (!b || a==b) return a;
                if (!a) return b;
            }
            auto [p,nieuw]=berekend.emplace(std::make_pair(a,b),0);
            if (!nieuw) return p->second;
            const auto u=rij[a],v=rij[b];
            Id i=a<2?v.i:b<2?u.i:std::max(u.i,v.i);
            Index neg=zelf(zelf,u.i==i?u.neg:a,v.i==i?v.neg:b);
            Index pos=zelf(zelf,u.i==i?u.pos:a,v.i==i?v.pos:b);
            return p->second=toets(i,neg,pos);
        };
        materiaal=pas_toe(pas_toe,materiaal,vorm);
    }

    // Kinderen zijn eerder gemaakt. Een bereikbare knoop heeft twee
    // verschillende restfuncties en bewijst dus invloed van die drager.
    std::vector<bool> actief(m.d.size()),bereikbaar(rij.size());
    bereikbaar[materiaal]=true;
    for (Index j=rij.size();j-->2;) if (bereikbaar[j]) {
        auto [i,neg,pos]=rij[j];
        actief[i]=bereikbaar[neg]=bereikbaar[pos]=true;
    }
    return actief;
}

}
