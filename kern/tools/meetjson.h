#pragma once
// Meetresultaat als JSON-velden: volume, oppervlakte, zwaartepunt en traagheid.
#include "../src/meting.h"
#include <ostream>

namespace wkern {
inline void schrijf_getal(std::ostream& uit,double x) { uit<<x; }

template<class T> void schrijf_getal(std::ostream& uit,const std::array<T,3>& v) {
    uit<<"[";
    for (int i=0;i<3;++i) {
        if (i) uit<<",";
        schrijf_getal(uit,v[i]);
    }
    uit<<"]";
}
inline void meetjson(std::ostream& uit,const Breuk& volume,const Massameting& m) {
    uit<<R"("volume":)"<<volume.waarde()<<R"(,"area":)"<<m.oppervlakte.waarde()
       <<R"(,"area_error":)"<<m.oppervlakte.fout<<R"(,"centroid":)";
    schrijf_getal(uit,m.zwaartepunt);
    uit<<R"(,"inertia":)";
    schrijf_getal(uit,m.traagheid);
    uit<<R"(,"centroid_error":)";
    schrijf_getal(uit,m.fout_zwaartepunt);
    uit<<R"(,"inertia_error":)";
    schrijf_getal(uit,m.fout_traagheid);
}
}
