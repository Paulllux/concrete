// Orders the arcs of a section and joins them into closed loops.
#include "torus.h"
#include <algorithm>
#include <stdexcept>

namespace revolution {
int compare(const Slice& s,const Piece& piece,const Place& a,const Place& b) {
    auto place=[&](const Place& p) {
        const auto& arc=s.arcs.at(p.arc);
        const int l=algebra::compare(p.parameter,arc.low);
        const int h=algebra::compare(p.parameter,arc.high);
        if (l<0 || h>0) throw std::out_of_range("parameter outside the arc");
        for (size_t i=0;i<piece.steps.size();i++) {
            auto step=piece.steps[i];
            if (step.arc!=p.arc) continue;
            if (l && h) return 2*i+1;
            const auto j=i+((step.direction>0 && !h) || (step.direction<0 && !l));
            return piece.closed && j==piece.steps.size() ? size_t(0) : 2*j;
        }
        throw std::invalid_argument("arc outside the piece");
    };
    auto x=place(a),y=place(b);
    if (x!=y) return x<y ? -1 : 1;
    return x%2 ? piece.steps[x/2].direction*algebra::order(a.parameter,b.parameter) : 0;
}

Fraction between(const Real& a, const Real& b) {
    if (compare(a,b)>=0) throw std::invalid_argument("no open interval");
    while (compare(a.high(),b.low())>=0) {
        a.refine();
        b.refine();
    }
    // A small dyadic sample stays cheap after earlier refinements.
    const auto& l=a.high();
    const auto& h=b.low();
    for (size_t i=0;;++i) {
        BigInt m=l.t.shift(i).part_floor(l.n)+1;
        if (compare(m*h.n,h.t.shift(i))<0) return {m,BigInt(1).shift(i)};
    }
}

void connect(Slice& slice) {
    std::vector<std::vector<Step>> neighbors(slice.knots.size());
    std::vector<bool> seen(slice.arcs.size());
    slice.pieces.clear();
    for (std::size_t i=0; i<slice.arcs.size(); ++i) {
        auto& b=slice.arcs[i];
        neighbors.at(b.from).push_back({i,1});
        neighbors.at(b.until).push_back({i,-1});
    }
    auto stop=[&](std::size_t k) {
        return neighbors[k].size()!=2 || slice.knots[k].singular;
    };
    auto follow=[&](std::size_t begin, Step step) {
        if (seen[step.arc]) return;
        Piece piece{};
        for (;;) {
            auto& b=slice.arcs[step.arc];
            seen[step.arc]=true;
            piece.steps.push_back(step);
            const auto end=step.direction>0 ? b.until : b.from;
            if (end==begin) { piece.closed=true; break; }
            if (stop(end)) break;
            auto& pairing=neighbors[end];
            step=pairing[pairing[0].arc==step.arc ? 1 : 0];
            if (seen[step.arc]) throw std::logic_error("duplicate arc in the loop");
        }
        const auto first=piece.steps.front();
        if (first.direction!=slice.arcs[first.arc].orientation) {
            std::reverse(piece.steps.begin(),piece.steps.end());
            for (auto& s : piece.steps) s.direction=-s.direction;
        }
        slice.pieces.push_back(std::move(piece));
    };
    for (std::size_t k=0;k<neighbors.size();++k) {
        if (neighbors[k].size()==2 && slice.arcs[neighbors[k][0].arc].tangential &&
            slice.arcs[neighbors[k][1].arc].tangential) slice.knots[k].singular=false;
        if (neighbors[k].size()>2) slice.knots[k].singular=true;
    }
    for (std::size_t k=0;k<neighbors.size();++k) {
        if (stop(k)) for (auto b:neighbors[k]) follow(k,b);
    }
    for (std::size_t k=0;k<neighbors.size();++k)
        for (auto b:neighbors[k]) follow(k,b);
}
}
