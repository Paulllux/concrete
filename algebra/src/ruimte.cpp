// Eindige algebra's: overgang naar één primitief element via een scheidende lineaire projectie.
#include "ruimte.h"
#include <algorithm>

namespace algebra::detail {
Geheel kgv(const Geheel& a, const Geheel& b) {
    return absoluut(a*(b/ggd(a,b)));
}

Rij pas_toe(const Matrix& m, const Rij& v) {
    Rij som(v.size());
    for (size_t j=0; j<v.size(); ++j) if (v[j].teken())
        for (size_t i=0; i<v.size(); ++i)
            if (m[j][i].teken()) som[i] += m[j][i]*v[j];
    return som;
}
namespace {
void vereenvoudig(Rij& v) {
    Geheel d;
    for (const auto& a:v) if (a.teken()) {
        d=ggd(d,a);
        if (d.bits()==1) return;
    }
    if (d.teken()) for (auto& a:v) if (a.teken()) a=a/d;
}
struct Relaties {
    // De eerste n plaatsen stellen een vector voor. Daarna volgt zijn
    // uitdrukking in 1,T,...,T^n en één extra kolom voor een coordinaat.
    const size_t n;
    const Matrix& spoor;
    Matrix basis;
    std::vector<size_t> pivot;
    Rij rij(const Rij& v) const {
        Rij a=spoor.empty() ? v : pas_toe(spoor,v);
        a.resize(2*n+2);
        return a;
    }
    bool afhankelijk(Rij& v) {
        for (size_t j=0;j<pivot.size();++j) {
            const auto& b=basis[j];
            const size_t p=pivot[j];
            if (!v[p].teken()) continue;
            const auto d=ggd(v[p],b[p]), u=b[p]/d, w=v[p]/d;
            for (size_t i=0;i<v.size();++i)
                if (v[i].teken() || b[i].teken()) v[i]=v[i]*u-b[i]*w;
            vereenvoudig(v);
        }
        for (size_t i=0;i<n;++i) if (v[i].teken()) {
            vereenvoudig(v);
            basis.push_back(std::move(v));
            pivot.push_back(i);
            return false;
        }
        return true;
    }
};
}

bool zet_om(const Ruimte& r, Geheel k, Vorm& uit, const Matrix& spoor) {
    const auto n=r.m[0].size();
    Matrix m=r.m[0];
    for (size_t i=0;i<n;++i)
        for (size_t j=0;j<n;++j)
            m[i][j] += k*(r.m[1][i][j]+k*r.m[2][i][j]);
    Relaties rel{n,spoor,{},{}};
    Rij macht(n);
    macht[0]=1;
    Geheel deler=1;
    for (size_t i=0;i<=n;++i) {
        auto v=rel.rij(macht);
        v[n+i]=deler;
        if (rel.afhankelijk(v)) {
            uit.f=primitief(Poly(Rij(v.begin()+n,v.end()-1)));
            break;
        }
        macht=pas_toe(m,macht);
        deler=deler*r.d;
    }
    std::array<Geheel,3> den;
    uit.d=1;
    for (size_t i=0;i<3;++i) {
        auto v=rel.rij(r.m[i][0]);
        v.back()=r.d;
        if (!rel.afhankelijk(v)) return false;
        den[i]=v.back();
        uit.p[i]=-Poly(Rij(v.begin()+n,v.end()-1));
        uit.d=kgv(uit.d,den[i]);
    }
    for (size_t i=0;i<3;++i)
        uit.p[i]=uit.p[i]*(uit.d/den[i]);
    uit.k=std::move(k);
    return true;
}
} // namespace algebra::detail
