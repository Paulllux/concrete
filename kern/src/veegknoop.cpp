// Knopen waar het resultaat geen variëteit is.
//
// Raken twee lichamen elkaar in een punt aan dezelfde kant (een zadelpunt van twee
// omhullenden bij een verschil), dan bestaat het resultaat daar uit wiggen die elkaar
// alleen in dat punt raken. Rond zo'n knoop vormen de vlakken meer dan één waaier.
// Elke waaier krijgt een eigen knoop (zelfde punt), zodat elke schil een gesloten
// variëteit is; de stukken die dan alleen nog in zulke punten samenkomen, worden aparte
// lichamen (Vlak::deel), elk een eigen MANIFOLD_SOLID_BREP in de STEP.
#include "veeglichaam.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>

namespace wkern::lichaam {
namespace {
struct Groepen {
    std::vector<int> ouder;
    explicit Groepen(size_t n):ouder(n) {std::iota(ouder.begin(),ouder.end(),0);}
    int zoek(int a) {while(ouder[a]!=a) a=ouder[a]=ouder[ouder[a]];return a;}
    void voeg(int a,int b) {a=zoek(a);b=zoek(b);if(a!=b) ouder[std::max(a,b)]=std::min(a,b);}
};
}

// Geeft het aantal gesplitste knopen. Een waaier is een cyclus van hoeken (een vlak dat in v
// aankomt en vertrekt) die via de ribben in v aan elkaar grenzen; een vlak dat twee keer door v
// gaat, heeft twee hoeken, eventueel in verschillende waaiers.
int knopen_los(Schil& s,size_t eerste) {
    const size_t nv=s.vlakken.size();
    if(nv<=eerste) return 0;
    std::vector<std::vector<int>> gebruik(s.ribben.size());
    for(size_t f=eerste;f<nv;++f) for(auto& l:s.vlakken[f].lussen) for(int k:l) gebruik[std::abs(k)-1].push_back(int(f-eerste));
    auto kop=[&](int id){const auto& e=s.ribben[std::abs(id)-1];return id>0?e.b:e.a;};
    // hoeken per knoop: (aankomende ribbe-id, vertrekkende ribbe-id), gericht in het vlak
    struct Hoek {int in,uit;};
    std::vector<std::vector<Hoek>> hoeken(s.punten.size());
    for(size_t f=eerste;f<nv;++f) for(auto& l:s.vlakken[f].lussen) for(size_t k=0;k<l.size();++k) {
        const int in=l[k],uit=l[(k+1)%l.size()];
        hoeken[kop(in)].push_back({in,uit});
    }
    int gesplitst=0;
    std::vector<int> gemerkt;   // aankomende ribben van hoeken in een gesplitste knoop
    const size_t np=s.punten.size();
    for(size_t v=0;v<np;++v) {
        const auto& h=hoeken[v];
        if(h.size()<4) continue;
        // hoek i en j horen bij dezelfde waaier als de vertrekkende ribbe van i de aankomende
        // ribbe van j is (tegengesteld gericht: het buurvlak)
        Groepen g(h.size());
        for(size_t i=0;i<h.size();++i) for(size_t j=0;j<h.size();++j)
            if(h[i].uit==-h[j].in) g.voeg(int(i),int(j));
        std::vector<int> soorten;
        for(size_t i=0;i<h.size();++i) soorten.push_back(g.zoek(int(i)));
        std::vector<int> los=soorten;
        std::stable_sort(los.begin(),los.end());
        los.erase(std::unique(los.begin(),los.end()),los.end());
        if(los.size()<2) continue;
        for(size_t i=0;i<h.size();++i) if(soorten[i]==los[0]) gemerkt.push_back(h[i].in);
        for(size_t w=1;w<los.size();++w) {
            const int nieuw=int(s.punten.size());
            s.punten.push_back(s.punten[v]);
            for(size_t i=0;i<h.size();++i) {
                if(soorten[i]!=los[w]) continue;
                gemerkt.push_back(h[i].in);
                for(int id:{h[i].in,h[i].uit}) {
                    auto& e=s.ribben[std::abs(id)-1];
                    if(e.a==e.b) continue;
                    if(e.a==int(v)) e.a=nieuw;
                    if(e.b==int(v)) e.b=nieuw;
                }
            }
            ++gesplitst;
        }
    }
    if(!gesplitst) return 0;
    for(size_t f=eerste;f<nv;++f) for(auto& l:s.vlakken[f].lussen) for(int k:l)
        if(std::find(gemerkt.begin(),gemerkt.end(),k)!=gemerkt.end()) s.vlakken[f].knijp=true;
    // samenhangende stukken: vlakken verbonden door ribben
    Groepen g(nv-eerste);
    for(size_t r=0;r<s.ribben.size();++r) for(size_t i=1;i<gebruik[r].size();++i) g.voeg(gebruik[r][0],gebruik[r][i]);
    std::vector<int> nummer(nv-eerste,-1);
    int stukken=0;
    const int basis=s.vlakken[eerste].deel;
    for(size_t f=0;f<nv-eerste;++f) {
        const int w=g.zoek(int(f));
        if(nummer[w]<0) nummer[w]=stukken++;
        s.vlakken[eerste+f].deel=nummer[w]==0?basis:basis+nummer[w];
    }
    if(std::getenv("WKERN_TRIMSPOOR")) std::cerr<<"knopen: "<<gesplitst<<" niet-variëteitsknopen gesplitst, "<<stukken<<" lichamen\n";
    return gesplitst;
}
}
