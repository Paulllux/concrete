#pragma once
// std::from_chars for a double. Apple's standard library does not offer it on every system in use; there strtod does it, which rounds
// correctly as well, on exactly the characters from_chars would look at.
#include <charconv>
#ifdef __APPLE__
#include <cmath>
#include <cstdlib>
#include <string>
#include <string_view>
#include <xlocale.h>
#endif

namespace wkern {
inline std::from_chars_result read_double(const char* begin,const char* end,double& x) {
#ifdef __APPLE__
    const std::string_view all(begin,std::size_t(end-begin));
    const std::string text(all.substr(0,all.find_first_not_of("0123456789.eE+-")));
    if (text.empty() || text.front()=='+') return {begin,std::errc::invalid_argument};
    char* stop=nullptr;
    const double value=strtod_l(text.c_str(),&stop,LC_C_LOCALE);
    if (stop==text.c_str()) return {begin,std::errc::invalid_argument};
    const char* const after=begin+(stop-text.c_str());
    const auto mantissa=text.substr(0,text.find_first_of("eE"));
    if (std::isinf(value) || (value==0 && mantissa.find_first_of("123456789")!=mantissa.npos)) return {after,std::errc::result_out_of_range};
    x=value;
    return {after,std::errc()};
#else
    return std::from_chars(begin,end,x);
#endif
}
}
