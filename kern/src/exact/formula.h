#pragma once
// Functions of one variable written as expressions: "10*cos(2*t)/(5 - 3*sin(3*t))". The expressions of the recipes (+ - * / **
// and brackets) with pi, sqrt, sin, cos, tan, exp, log, sinh, cosh and tanh, and names with a constant value. They are kept as a
// list of steps that can be evaluated with derivatives for doubles, intervals and rectangles in the complex plane (series.h).
#include "exact/series.h"
#include <map>
#include <string>
#include <type_traits>
#include <vector>

namespace wkern::exact {
class Formula {
public:
    enum class Kind { constant,variable,sum,difference,product,quotient,sine,cosine,exponential,logarithm,root };
    struct Step { Kind kind; int a=0,b=0; Interval value{}; };
    using Names=std::map<std::string,algebra::Fraction>;
    // One function per text, of the same variable; throws std::runtime_error when a text is no expression of these.
    Formula(const std::vector<std::string>& texts,const std::string& variable,const Names& names);
    // An expression without a variable, enclosed.
    static Interval constant(const std::string& text,const Names& names);

    // The Taylor coefficients 0 ... n in t (t itself, or a set that holds it).
    template<class T> std::vector<Series<T>> operator()(T t,int n) const {
        std::vector<Series<T>> s;
        s.reserve(steps.size());
        for (auto& x:steps) s.push_back(x.kind==Kind::variable?Series<T>::variable(t,n):
            x.kind==Kind::constant?Series<T>(fixed<T>(x.value),n):apply(x.kind,s[std::size_t(x.a)],s[std::size_t(x.b)]));
        std::vector<Series<T>> r;
        for (int i:results) r.push_back(s[std::size_t(i)]);
        return r;
    }
    template<class T> static Series<T> apply(Kind kind,const Series<T>& a,const Series<T>& b) {
        switch (kind) {
        case Kind::sum: return a+b;
        case Kind::difference: return a-b;
        case Kind::product: return &a==&b?square(a):a*b;
        case Kind::quotient: return a/b;
        case Kind::sine: return sine_cosine(a).first;
        case Kind::cosine: return sine_cosine(a).second;
        case Kind::exponential: return exponential(a);
        case Kind::logarithm: return logarithm(a);
        case Kind::root: return root(a);
        default: return a;
        }
    }
private:
    template<class T> static T fixed(const Interval& v) {
        if constexpr (std::is_same_v<T,double>) return v.l+(v.h-v.l)/2; else return T(v);
    }
    std::vector<Step> steps;
    std::vector<int> results;
};
}
