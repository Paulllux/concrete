#pragma once
// Solids cut along each other's boundaries into pieces that do not overlap: one piece for every way to lie inside some of them and
// outside the others. A piece may consist of separate parts. Pieces touch each other along faces but share no edges.
//
// One algorithm for two kinds of solid: the general B-rep (patches::cells, cells.cpp) and the solids of the API with their exact
// kernel (api/concrete_cells.cpp). Op brings the booleans:
//   bool apart(a, b)                 certainly nothing in common (a filter; false when not known)
//   S both(a, b), without(a, b)      the piece inside b and the piece outside it, empty when nothing was found
//   bool empty(s)
//   {volume, error bound} volume(s)
// Cell is {S solid; std::vector<bool> inside;}. Sources: proeven/kern/literatuur/pieces_of_space.md.
#include "core/types.h"
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <utility>
#include <vector>

namespace wkern::pieces {
// A solid cut by the boundary of another one: the piece inside it and the piece outside. Together they must have the volume of the
// whole: that also decides whether a piece that was not found is really empty.
template<class S,class Op> std::pair<S,S> halves(const S& a,const S& b,const Op& op) {
    if (op.apart(a,b)) return {S(),a};
    std::pair<S,S> h{op.both(a,b),op.without(a,b)};
    const auto [whole,error]=op.volume(a);
    double sum=0,bound=error+1e-10*whole;
    for (const S* x:{&h.first,&h.second}) if (!op.empty(*x)) {
        const auto [v,dv]=op.volume(*x);
        sum+=v; bound+=dv;
    }
    if (!(std::abs(sum-whole)<=bound)) {
        char why[160];
        std::snprintf(why,sizeof why,"the pieces of a solid of %.9g mm3 have a volume of %.9g mm3 together",whole,sum);
        throw Unsupported(why);
    }
    return h;
}
// Every piece cut by solid number i, the inside first.
template<class Cell,class S,class Op> std::vector<Cell> divided(const std::vector<Cell>& all,const S& s,std::size_t i,const Op& op) {
    std::vector<Cell> out;
    for (auto& c:all) {
        const auto h=halves(c.solid,s,op);
        for (bool in:{true,false}) if (const S& x=in?h.first:h.second;!op.empty(x)) {
            out.push_back({x,c.inside});
            out.back().inside[i]=in;
        }
    }
    return out;
}
// All pieces of a set of solids.
template<class Cell,class S,class Op> std::vector<Cell> of(const std::vector<S>& solids,const Op& op) {
    std::vector<Cell> out;
    for (std::size_t i=0;i<solids.size();++i) {
        out=divided(out,solids[i],i,op);
        // What is left of this solid lies in none of the others.
        S rest=solids[i];
        for (std::size_t j=0;j<i && !op.empty(rest);++j) rest=halves(rest,solids[j],op).second;
        if (op.empty(rest)) continue;
        out.push_back({rest,std::vector<bool>(solids.size(),false)});
        out.back().inside[i]=true;
    }
    return out;
}
}
