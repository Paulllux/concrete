#pragma once
// Depths: which operation determines the material at which depth in an open profile cell.

#include "core/types.h"
#include <algorithm>
#include <utility>

namespace wkern::detail {

// The order of the depth bounds must be fixed on the open profile cell.
template<class Bound>
class Depths {
    std::vector<std::pair<Bound, Id>> bounds;
    std::vector<unsigned char> active, fills;

public:
    explicit Depths(std::size_t count) : active(count), fills(count) {}

    void add(Id i, Bound low, Bound high, bool material) {
        bounds.emplace_back(low, i);
        bounds.emplace_back(high, i);
        fills[i] = material;
    }

    std::vector<Bound> swaps() {
        std::stable_sort(bounds.begin(), bounds.end());
        std::vector<Bound> row;
        bool full = false;
        Id last = 0;
        for (auto g = bounds.begin(); g != bounds.end();) {
            const Bound& y = g->first;
            do {
                active[g->second] ^= 1;
                last = std::max(last, g->second + 1);
            } while (++g != bounds.end() && g->first == y);
            // The last active operation decides.
            while (last && !active[last - 1]) --last;
            const bool created = last && fills[last - 1];
            if (created != full) row.push_back(y);
            full = created;
        }
        bounds.clear();
        return row;
    }
};

} // namespace wkern::detail
