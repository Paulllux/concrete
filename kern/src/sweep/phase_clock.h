#pragma once
// The time of every phase on the error stream, if WKERN_TRIM_TIMES is set. It changes nothing in the result.
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <string>

namespace wkern::body_sweep {
class PhaseClock {
    using Time=std::chrono::steady_clock;
    const bool on=std::getenv("WKERN_TRIM_TIMES")!=nullptr;
    const std::string of;
    mutable Time::time_point last=Time::now();
public:
    explicit PhaseClock(std::string name):of(std::move(name)) {}
    void operator()(const char* phase) const {
        if (!on) return;
        const auto now=Time::now();
        std::cerr<<of<<": "<<phase<<" "<<std::chrono::duration<double>(now-last).count()<<" s\n";
        last=now;
    }
};
}
