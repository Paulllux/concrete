#pragma once
// Measurements as JSON fields: volume, area, centroid and inertia.
#include "solids/mass.h"
#include <ostream>

namespace wkern {
inline void write_number(std::ostream& out,double x) { out<<x; }

template<class T> void write_number(std::ostream& out,const std::array<T,3>& v) {
    out<<"[";
    for (int i=0;i<3;++i) {
        if (i) out<<",";
        write_number(out,v[i]);
    }
    out<<"]";
}
inline void measure_json(std::ostream& out,const Fraction& volume,const MassMeasurement& m) {
    out<<R"("volume":)"<<volume.value()<<R"(,"area":)"<<m.total_area.value()
       <<R"(,"area_error":)"<<m.total_area.error<<R"(,"centroid":)";
    write_number(out,m.centroid);
    out<<R"(,"inertia":)";
    write_number(out,m.inertia);
    out<<R"(,"centroid_error":)";
    write_number(out,m.error_centroid);
    out<<R"(,"inertia_error":)";
    write_number(out,m.error_inertia);
}
}
