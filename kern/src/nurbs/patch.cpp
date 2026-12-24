// Recipes for free faces: reading patches and operations, and the Coons combination.
#include "nurbs/patch.h"
#include "core/read_double.h"

namespace wkern::free11 {
namespace {

// find_recipe has already checked the bank for valid JSON and a unique name. Take only the ops of that object.
// Skip other values as a whole.
using Text=std::string_view;
Text take(Text& s) {
    auto begin=s.find_first_not_of(" \t\r\n,:");
    require(begin!=Text::npos,"incomplete free recipe");
    s.remove_prefix(begin);
    int tier=0;
    bool quote=false;
    for (std::size_t i=0;i<s.size();++i) {
        char c=s[i];
        if (quote && c=='\\') { ++i; continue; }
        if (c=='"') quote=!quote;
        if (!quote) {
            if (!tier && (c==',' || c==':' || c==' ' || c=='\t' || c=='\r' || c=='\n')) {
                auto piece=s.substr(0,i);
                s.remove_prefix(i);
                return piece;
            }
            if (c=='{' || c=='[') ++tier;
            if (c=='}' || c==']') --tier;
        }
    }
    auto piece=s;
    s={};
    return piece;
}

std::vector<Text> list(Text s,char hook='[') {
    require(s.size()>=2 && s.front()==hook && s.back()==(hook=='['?']':'}'),"list expected");
    s=s.substr(1,s.size()-2);
    std::vector<Text> r;
    while (s.find_first_not_of(" \t\r\n")!=Text::npos) r.push_back(take(s));
    return r;
}

double number(Text s) {
    double x=0;
    auto end=s.data()+s.size();
    auto r=read_double(s.data(),end,x);
    require(r.ec==std::errc{} && r.ptr==end && std::isfinite(x),"invalid number in free recipe");
    return x;
}
Row row(Text s) {
    Row r;
    for (auto t:list(s)) r.push_back(number(t));
    return r;
}
int degree(Text s) {
    double g=number(s);
    require(g>=1 && g<=15 && g==std::floor(g),"invalid spline degree");
    return int(g);
}
std::vector<P> points(Text s,Row* w=nullptr) {
    std::vector<P> r;
    for (auto t:list(s)) {
        auto p=row(t);
        require(p.size()==3 || (w && p.size()==4),"invalid control point");
        r.push_back({p[0],p[1],p[2]});
        if (w) w->push_back(p.size()==4?p[3]:1);
    }
    return r;
}
Patch read_patch(Text s) {
    auto a=list(s);
    require(a.size()==5,"incomplete patch");
    Patch l;
    l.gu=degree(a[0]); l.gv=degree(a[1]);
    l.ku=row(a[2]); l.kv=row(a[3]);
    for (auto t:list(a[4])) {
        require(l.p.size()<128,"too many rows in input patch");
        l.w.emplace_back();
        l.p.push_back(points(t,&l.w.back()));
        require(l.p.back().size()<=128,"too many poles in input row");
    }
    l.check();
    return l;
}

// The bilinear Coons combination in Bernstein coefficients. The linear blending functions get the values i/g
// and 1-i/g after degree elevation.
Patch coons(Text s) {
    auto a=list(s);
    require(a.size()==4,"Coons needs four edges");
    std::vector<std::vector<P>> r;
    for (auto t:a) r.push_back(points(t));
    for (int i=0;i<4;++i)
        require(r[i].size()>=2 && r[i].size()<=16 && r[i].size()==r[(i+2)%4].size() &&
            !r[(i+1)%4].empty() && r[i].back()==r[(i+1)%4].front(),"open or unequal Coons edges");
    Patch l;
    l.gu=int(r[0].size())-1; l.gv=int(r[1].size())-1;
    auto knots=[](int g) { Row k(g+1,0); k.resize(2*g+2,1); return k; };
    l.ku=knots(l.gu); l.kv=knots(l.gv);
    auto mix=[](P p,P q,double t) { return p*(1-t)+q*t; };
    for (int i=0;i<=l.gu;++i) {
        l.p.emplace_back();
        l.w.emplace_back(l.gv+1,1.);
        const double u=double(i)/l.gu;
        for (int j=0;j<=l.gv;++j) {
            const double v=double(j)/l.gv;
            P h=mix(r[0][i],r[2][l.gu-i],v);
            P k=mix(r[3][l.gv-j],r[1][j],u);
            P angle=mix(mix(r[0].front(),r[0].back(),u),mix(r[2].back(),r[2].front(),u),v);
            l.p.back().push_back(h+k-angle);
        }
    }
    l.check();
    return l;
}
}

Patch read_surface(std::string_view text,bool filling) {
    return filling?coons(text):read_patch(text);
}

}
