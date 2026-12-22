#include "exact/formula.h"
#include "core/recipe_json.h"
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace wkern::exact {
namespace {
using Kind=Formula::Kind;
Interval enclosed(const algebra::Fraction& q) {
    const double d=q.value();
    if (!compare(algebra::filter::binary(d),q)) return {d,d};
    return {algebra::filter::down(d),algebra::filter::op(d)};
}

// What the grammar of the recipes makes of an expression: numbers of steps. Equal steps exist once, and a step of constants is
// a constant.
struct Steps {
    using V=int;
    std::vector<Formula::Step>& steps;
    const std::string& variable;
    const Formula::Names& names;

    [[noreturn]] static void refuse(const std::string& s) { throw std::runtime_error("formula: "+s); }
    int constant(Interval v) {
        for (std::size_t i=0;i<steps.size();++i)
            if (steps[i].kind==Kind::constant && steps[i].value.l==v.l && steps[i].value.h==v.h) return int(i);
        steps.push_back({Kind::constant,0,0,v});
        return int(steps.size())-1;
    }
    int step(Kind kind,int a,int b) {
        if (fixed(a) && fixed(b)) {
            const Series<Interval> x(value(a),0),y(value(b),0);
            const Interval v=Formula::apply(kind,x,a==b?x:y).c[0];
            if (!(std::isfinite(v.l) && std::isfinite(v.h))) refuse("a constant part has no value");
            return constant(v);
        }
        for (std::size_t i=0;i<steps.size();++i) if (steps[i].kind==kind && steps[i].a==a && steps[i].b==b) return int(i);
        steps.push_back({kind,a,b});
        return int(steps.size())-1;
    }
    bool fixed(int a) const { return steps[std::size_t(a)].kind==Kind::constant; }
    Interval value(int a) const { return steps[std::size_t(a)].value; }
    int whole(int k) { return constant(Interval(std::int64_t(k))); }

    bool truthy(int) const { refuse("only arithmetic and functions expected"); }
    int bool_number(bool) const { refuse("only arithmetic and functions expected"); }
    int compare_g(int,int) const { refuse("only arithmetic and functions expected"); }
    int plus(int a,int b) { return step(Kind::sum,a,b); }
    int min_(int a,int b) { return step(Kind::difference,a,b); }
    int mul(int a,int b) { return step(Kind::product,a,b); }
    int part(int a,int b) { return step(Kind::quotient,a,b); }
    int negative(int a) { return step(Kind::difference,whole(0),a); }
    int power(int a,int b) {
        if (fixed(b)) if (const Interval e=value(b);e.l==e.h && e.l==std::floor(e.l) && std::abs(e.l)<=64) {
            int r=-1;
            for (int k=int(std::abs(e.l)),p=a;k;k/=2) {
                if (k%2) r=r<0?p:mul(r,p);
                if (k>1) p=mul(p,p);
            }
            return r<0?whole(1):e.l<0?part(whole(1),r):r;
        }
        const int l=mul(b,step(Kind::logarithm,a,a));
        return step(Kind::exponential,l,l);
    }
    int literal(const std::string& t) { return constant(enclosed(parameters::fraction_from_text(t))); }
    int call(const std::string& name,const std::vector<int>& arg) {
        if (arg.size()!=1) refuse(name+" takes one argument");
        const int a=arg[0];
        auto on=[&](Kind kind,int x) { return step(kind,x,x); };
        if (name=="sqrt") return on(Kind::root,a);
        if (name=="sin") return on(Kind::sine,a);
        if (name=="cos") return on(Kind::cosine,a);
        if (name=="tan") return part(on(Kind::sine,a),on(Kind::cosine,a));
        if (name=="exp") return on(Kind::exponential,a);
        if (name=="log") return on(Kind::logarithm,a);
        if (name=="sinh" || name=="cosh" || name=="tanh") {
            const int e=on(Kind::exponential,a),f=on(Kind::exponential,negative(a));
            if (name=="tanh") return part(min_(e,f),plus(e,f));
            return part(name=="sinh"?min_(e,f):plus(e,f),whole(2));
        }
        refuse("unknown function "+name);
    }
    int named(const std::string& name) {
        if (name==variable) {
            for (std::size_t i=0;i<steps.size();++i) if (steps[i].kind==Kind::variable) return int(i);
            steps.push_back({Kind::variable});
            return int(steps.size())-1;
        }
        if (name=="pi") return constant({3.141592653589793,3.1415926535897936});
        const auto it=names.find(name);
        if (it==names.end()) refuse("unknown name "+name);
        return constant(enclosed(it->second));
    }
};
}

Formula::Formula(const std::vector<std::string>& texts,const std::string& variable,const Names& names) {
    parameters::Expression<Steps> read{{steps,variable,names}};
    for (auto& t:texts) results.push_back(read.calc(t));
}
Interval Formula::constant(const std::string& text,const Names& names) {
    return Formula({text},"",names)(Interval(0),0)[0].c[0];
}
}
