#pragma once
// Which surfaces influence the material query, via a reduced ordered decision diagram.
#include "solids/cut_chart.h"
#include <algorithm>
#include <map>
#include <tuple>

namespace wkern::freeform::boundary {

// Reduced ordered binary decision diagram of the material query. Only the zero signs are variables. Node 0 is
// empty, node 1 material.
inline std::vector<bool> influence(const Model& m,const std::pmr::vector<int>& sign) {
    using Index=std::size_t;
    struct Node { Id i; Index neg,pos; };
    std::vector<Node> row{{none,0,0},{none,1,1}};
    std::map<std::tuple<Id,Index,Index>,Index> distinct;
    auto check=[&](Id i,Index neg,Index pos) {
        if (neg==pos) return neg;
        auto [p,created]=distinct.emplace(std::make_tuple(i,neg,pos),row.size());
        if (created) row.push_back({i,neg,pos});
        return p->second;
    };
    Index material=0;
    for (auto& op:m.ops) {
        // The shape is a conjunction. Sort by source so that copies of a surface in both directions get the
        // same sign.
        std::map<Id,int> require;
        bool empty=false;
        for (Id j=op.begin;j<op.end;++j) {
            Id i=m.source[j];
            int z=m.sense[j];
            if (!z) continue;
            if (sign[i]) empty=sign[i]*z>0;
            else empty=require.emplace(i,z).first->second!=z;
            if (empty) break;
        }
        Index shape=empty?0:1;
        if (!empty) for (auto [i,z]:require)
            shape=z>0?check(i,shape,0):check(i,0,shape);

        // Always take the highest surface index first. New leaves usually have higher indices than the existing
        // expression.
        std::map<std::pair<Index,Index>,Index> computed;
        auto apply_map=[&](auto& self_index,Index a,Index b)->Index {
            if (op.kind==OpKind::min) {
                if (!a || b==1 || a==b) return 0;
                if (!b) return a;
            } else if (op.kind==OpKind::cut) {
                if (!a || !b) return 0;
                if (b==1 || a==b) return a;
                if (a==1) return b;
            } else {
                if (a==1 || b==1) return 1;
                if (!b || a==b) return a;
                if (!a) return b;
            }
            auto [p,created]=computed.emplace(std::make_pair(a,b),0);
            if (!created) return p->second;
            const auto u=row[a],v=row[b];
            Id i=a<2?v.i:b<2?u.i:std::max(u.i,v.i);
            Index neg=self_index(self_index,u.i==i?u.neg:a,v.i==i?v.neg:b);
            Index pos=self_index(self_index,u.i==i?u.pos:a,v.i==i?v.pos:b);
            return p->second=check(i,neg,pos);
        };
        material=apply_map(apply_map,material,shape);
    }

    // Children are made earlier. A reachable node has two different residual functions and so proves influence
    // of that surface.
    std::vector<bool> active(m.d.size()),reachable(row.size());
    reachable[material]=true;
    for (Index j=row.size();j-->2;) if (reachable[j]) {
        auto [i,neg,pos]=row[j];
        active[i]=reachable[neg]=reachable[pos]=true;
    }
    return active;
}

}
