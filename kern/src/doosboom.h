#pragma once
// Omhullende dozen en een boom erover: welke dozen liggen bij een punt of raken een andere doos.
// De booleaanse bewerking op de nurbs-schil gebruikt ze om alleen de vlakken, ribben en stukken
// van een lap te bekijken die het andere lichaam kunnen raken; de rest blijft ongemoeid.
//
// Een doos "raakt" een andere op marge m als ze per as op hoogstens m van elkaar liggen; een punt
// ligt "bij" een doos als het in de per as met m vergrote doos ligt.
#include "vrij11.h"
#include <algorithm>
#include <utility>
#include <vector>

namespace wkern::doosboom {
using vrij11::P;

struct Doos {
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    void neem(P p) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    }
    void neem(const Doos& d) { neem(d.lo); neem(d.hi); }
};
inline bool raakt(const Doos& a,const Doos& b,double m) {
    return a.lo.x<=b.hi.x+m && b.lo.x<=a.hi.x+m && a.lo.y<=b.hi.y+m && b.lo.y<=a.hi.y+m &&
           a.lo.z<=b.hi.z+m && b.lo.z<=a.hi.z+m;
}
inline bool bij(const Doos& d,P p,double m) {
    return !(p.x<d.lo.x-m || p.x>d.hi.x+m || p.y<d.lo.y-m || p.y>d.hi.y+m || p.z<d.lo.z-m || p.z>d.hi.z+m);
}

// Elke knoop omsluit zijn kinderen; gedeeld langs de langste as van de middens. De uitkomst van
// een vraag hangt niet af van de vorm van de boom.
class Boom {
public:
    Boom()=default;
    explicit Boom(std::vector<Doos> dozen):blad_(std::move(dozen)) {
        if (blad_.empty()) return;
        std::vector<int> ix(blad_.size());
        for (std::size_t i=0;i<ix.size();++i) ix[i]=int(i);
        knopen_.reserve(2*blad_.size());
        bouw(ix,0,int(ix.size()));
    }
    std::size_t grootte() const { return blad_.size(); }
    // Ligt p bij een van de dozen?
    bool bij(P p,double m) const {
        std::vector<int> stapel;
        if (!knopen_.empty()) stapel.push_back(0);
        while (!stapel.empty()) {
            const Knoop& k=knopen_[stapel.back()];
            stapel.pop_back();
            if (!doosboom::bij(k.d,p,m)) continue;
            if (k.blad>=0) return true;
            stapel.push_back(k.a); stapel.push_back(k.b);
        }
        return false;
    }
    // Raakt een van de dozen d?
    bool raakt(const Doos& d,double m) const { return !alle(d,m,true).empty(); }
    // De nummers van de dozen die d raken, oplopend.
    std::vector<std::size_t> alle(const Doos& d,double m,bool een=false) const {
        std::vector<std::size_t> uit;
        std::vector<int> stapel;
        if (!knopen_.empty()) stapel.push_back(0);
        while (!stapel.empty()) {
            const Knoop& k=knopen_[stapel.back()];
            stapel.pop_back();
            if (!doosboom::raakt(k.d,d,m)) continue;
            if (k.blad>=0) {
                uit.push_back(std::size_t(k.blad));
                if (een) return uit;
                continue;
            }
            stapel.push_back(k.a); stapel.push_back(k.b);
        }
        std::stable_sort(uit.begin(),uit.end());
        return uit;
    }
    // Raakt een doos van deze boom een doos van de andere?
    bool raakt(const Boom& b,double m) const {
        std::vector<std::pair<int,int>> stapel;
        if (!knopen_.empty() && !b.knopen_.empty()) stapel.push_back({0,0});
        while (!stapel.empty()) {
            auto [i,j]=stapel.back();
            stapel.pop_back();
            const Knoop& x=knopen_[i];
            const Knoop& y=b.knopen_[j];
            if (!doosboom::raakt(x.d,y.d,m)) continue;
            if (x.blad>=0 && y.blad>=0) return true;
            // Daal af in de grootste van de twee (of in de enige die geen blad is).
            if (y.blad>=0 || (x.blad<0 && maat(x.d)>=maat(y.d))) { stapel.push_back({x.a,j}); stapel.push_back({x.b,j}); }
            else { stapel.push_back({i,y.a}); stapel.push_back({i,y.b}); }
        }
        return false;
    }
private:
    struct Knoop { Doos d; int a=-1,b=-1,blad=-1; };
    std::vector<Doos> blad_;
    std::vector<Knoop> knopen_;
    static double maat(const Doos& d) { return (d.hi.x-d.lo.x)+(d.hi.y-d.lo.y)+(d.hi.z-d.lo.z); }
    int bouw(std::vector<int>& ix,int van,int tot) {
        const int id=int(knopen_.size());
        knopen_.emplace_back();
        Doos d,mid;
        for (int i=van;i<tot;++i) {
            d.neem(blad_[ix[i]]);
            mid.neem((blad_[ix[i]].lo+blad_[ix[i]].hi)*.5);
        }
        knopen_[id].d=d;
        if (tot-van==1) { knopen_[id].blad=ix[van]; return id; }
        const P e=mid.hi-mid.lo;
        const int as=e.x>=e.y && e.x>=e.z?0:e.y>=e.z?1:2;
        auto c=[&](int i){ const P q=blad_[i].lo+blad_[i].hi; return as==0?q.x:as==1?q.y:q.z; };
        std::stable_sort(ix.begin()+van,ix.begin()+tot,[&](int a,int b){ return c(a)<c(b); });
        const int m=(van+tot)/2;
        const int a=bouw(ix,van,m),b=bouw(ix,m,tot);
        knopen_[id].a=a; knopen_[id].b=b;
        return id;
    }
};
}
