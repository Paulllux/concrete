#pragma once

#include "semistatisch.h"

// Only the separate counter-check also runs the slow path.
#ifdef WK_CHECK_FILTER
#include <stdexcept>
namespace frans::kernel {
inline void check(int fast, int slow, const char* where, bool enclosure) {
    if ((slow || !enclosure) && fast != slow)
        throw std::logic_error(where);
}
}
#define WK_EXACT(s, t) ::frans::kernel::check((s), (t), "filter and exact value differ in " __FILE__, false)
#define WK_DISK(s, t) ::frans::kernel::check((s), (t), "filter and enclosure differ in " __FILE__, true)
#else
#define WK_EXACT(s, t) ((void)0)
#define WK_DISK(s, t) ((void)0)
#endif
