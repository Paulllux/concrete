#pragma once
// Output of the loop model to mesh and STEP.
#include "features/feature_model.h"

namespace wkern::feat {
// Shared edges for mesh and AP214. Positive index from 1, negative index for a reverse use of the same edge.
struct Arc9 { Id a,b; std::string kind; Vec c; Track track; int stretches; };
struct Face9 {
    const Piece* piece;
    Vec c,n;
    bool positive;
    std::vector<std::vector<int>> loops;
};
struct Skin {
    std::vector<Vec> points;
    std::vector<Arc9> edges;
    std::vector<Face9> faces;
    explicit Skin(const Model& m);
    Mesh mesh(bool fine=false) const;
};
void step(const Skin&,const std::string&);
std::string step_text(const Skin&); // the same output as text (without a file)
}
