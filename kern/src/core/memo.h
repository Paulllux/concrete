#pragma once
// The outcomes of a pure function, remembered per argument. Several threads may ask at the same time: they compute
// outside the lock, so two of them may do the same work, but the value is the same. If the computation throws, nothing is
// remembered and the next call throws again.
#include <map>
#include <mutex>
#include <utility>

namespace wkern {
template<class K,class V> class Memo {
    std::mutex lock;
    std::map<K,V> known;
public:
    // The reference stays valid as long as the memo: a value never moves or changes.
    template<class F> const V& operator()(const K& k,F&& compute) {
        {
            std::lock_guard<std::mutex> hold(lock);
            if (auto it=known.find(k);it!=known.end()) return it->second;
        }
        V v=compute();
        std::lock_guard<std::mutex> hold(lock);
        return known.emplace(k,std::move(v)).first->second;
    }
};
}
