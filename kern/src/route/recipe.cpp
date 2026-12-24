// Recipe reader: JSON from a recipe bank to operations for the kernel, with exact number notation.
#include "route/recipe.h"
#include "features/feature_model.h"
#include "features/profile_sweep.h"
#include "core/read_double.h"
#include "nurbs/spline.h"

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

// Keep the original number notation per case.
struct Value {
    char kind;
    std::string key, text;
    std::vector<Value> members;

    const Value* field(std::string_view name) const {
        for (const auto& member : members)
            if (std::string_view(member.key) == name) return &member;
        return nullptr;
    }

    const Value& required(std::string_view name) const {
        const auto* member = field(name);
        if (!member) throw std::runtime_error("missing field " + std::string(name));
        return *member;
    }
};

class Reader {
    std::string_view source;
    std::size_t pos = 0;

    [[noreturn]] void error() const {
        throw std::runtime_error("invalid JSON at byte " + std::to_string(pos));
    }
    char look() const { return pos < source.size() ? source[pos] : '\0'; }
    bool take(char c) {
        if (look() != c) return false;
        ++pos;
        return true;
    }
    void white() {
        while (take(' ') || take('\t') || take('\n') || take('\r')) {}
    }
    void digits() {
        const auto begin = pos;
        while (look() >= '0' && look() <= '9') ++pos;
        if (pos == begin) error();
    }
    std::string number() {
        const auto begin = pos;
        take('-');
        if (!take('0')) digits();
        if (take('.')) digits();
        if (take('e') || take('E')) {
            if (!take('-')) take('+');
            digits();
        }
        return std::string(source.substr(begin, pos - begin));
    }
    unsigned hex4() {
        if (source.size() - pos < 4) error();
        const char* p = source.data() + pos;
        unsigned code = 0;
        if (std::from_chars(p, p + 4, code, 16).ptr != p + 4) error();
        pos += 4;
        return code;
    }
    void unicode(std::string& s) {
        unsigned u = hex4();
        if (u >= 0xd800 && u <= 0xdbff) {
            if (!take('\\') || !take('u')) error();
            unsigned low = hex4();
            if (low < 0xdc00 || low > 0xdfff) error();
            u = 0x10000 + (u - 0xd800) * 1024 + (low - 0xdc00);
        } else if (u >= 0xdc00 && u <= 0xdfff) error();
        if (u < 128) {
            s += char(u);
            return;
        }
        int n = u < 2048 ? 1 : u < 65536 ? 2 : 3;
        s += char((n == 1 ? 0xc0 : n == 2 ? 0xe0 : 0xf0) | (u >> (6 * n)));
        while (n--) s += char(0x80 | ((u >> (6 * n)) & 63));
    }
    std::string text_value() {
        if (!take('"')) error();
        std::string s;
        while (!take('"')) {
            if (take('\\')) {
                if (take('u')) { unicode(s); continue; }
                const auto i = std::string_view("\"\\/bfnrt").find(look());
                if (i == std::string_view::npos) error();
                s += "\"\\/\b\f\n\r\t"[i];
                ++pos;
            } else {
                const auto c = static_cast<unsigned char>(look());
                if (c < 32 || (c >= 0x80 && c < 0xc2) || c > 0xf4) error();
                s += source[pos++];
                if (c < 128) continue;
                // Refuse overlong UTF-8 codes, surrogates and values above U+10FFFF.
                const auto d = static_cast<unsigned char>(look());
                if ((c == 0xe0 && d < 0xa0) || (c == 0xed && d >= 0xa0) ||
                    (c == 0xf0 && d < 0x90) || (c == 0xf4 && d >= 0x90)) error();
                for (int n = c < 0xe0 ? 1 : c < 0xf0 ? 2 : 3; n; --n) {
                    if ((look() & 0xc0) != 0x80) error();
                    s += source[pos++];
                }
            }
        }
        return s;
    }
    template<class F> void series(char ending, F read) {
        white();
        if (take(ending)) return;
        do {
            white();
            read();
            white();
        } while (take(','));
        if (!take(ending)) error();
    }
    Value value(int depth) {
        if (depth > 128) error();
        Value w{};
        w.kind = look();
        if (take('{')) {
            series('}', [&] {
                auto key = text_value();
                if (w.field(key)) error();
                white();
                if (!take(':')) error();
                white();
                w.members.push_back(value(depth + 1));
                w.members.back().key = std::move(key);
            });
        } else if (take('[')) {
            series(']', [&] { w.members.push_back(value(depth + 1)); });
        } else if (look() == '"') {
            w.text = text_value();
        } else if (look() == 'n' || look() == 't' || look() == 'f') {
            std::string_view word = look() == 'n' ? "null" : look() == 't' ? "true" : "false";
            if (source.substr(pos, word.size()) != word) error();
            pos += word.size();
        } else {
            w.kind = '#';
            w.text = number();
        }
        return w;
    }

public:
    explicit Reader(std::string_view s) : source(s) {}

    template<class F> void bank(F process) {
        if (source.substr(0, 3) == "\xef\xbb\xbf") pos += 3;
        white();
        if (!take('[')) error();
        series(']', [&] { process(value(0)); });
        white();
        if (pos != source.size()) error();
    }
};

// Shift the decimal point without intermediate rounding.
std::int64_t micrometer(const Value& w, int places = 3) {
    if (w.kind != '#') throw std::runtime_error("number expected");
    const auto e = w.text.find_first_of("eE");
    auto digits = w.text.substr(0, e);
    if (digits.find_first_not_of("-0.") == std::string::npos) return 0;
    std::int64_t power = 0;
    if (e != std::string::npos) {
        const auto* begin = w.text.data() + e + 1;
        if (*begin == '+') ++begin;
        const auto* ending = w.text.data() + w.text.size();
        if (std::from_chars(begin, ending, power).ec != std::errc{} ||
            power < -static_cast<std::int64_t>(digits.size()) - places ||
            power > static_cast<std::int64_t>(digits.size()) + 18)
            throw std::runtime_error("exponent out of range");
    }
    power += places;
    const auto point = digits.find('.');
    if (point != std::string::npos) {
        power -= static_cast<std::int64_t>(digits.size() - point - 1);
        digits.erase(point, 1);
    }
    while (power < 0 && digits.back() == '0') {
        digits.pop_back();
        ++power;
    }
    if (power < 0) throw std::runtime_error(places == 3 ? "not a whole number of µm" : "not a whole number of nm");
    std::int64_t n = 0;
    if (power > 18) throw std::runtime_error("size out of range");
    digits.append(static_cast<std::size_t>(power), '0');
    if (std::from_chars(digits.data(), digits.data() + digits.size(), n).ec != std::errc{})
        throw std::runtime_error("size out of range");
    return n;
}

Point point(const Value& w, int places = 3) {
    if (w.kind != '[' || w.members.size() != 3)
        throw std::runtime_error("three numbers expected");
    return {micrometer(w.members[0],places), micrometer(w.members[1],places), micrometer(w.members[2],places)};
}

void profile(Operation& b, const Value& row, std::size_t minimum) {
    if (row.kind != '[' || row.members.size() < minimum)
        throw std::runtime_error("too few profile points");
    for (const auto& p : row.members) {
        if (p.kind != '[' || p.members.size() != 2)
            throw std::runtime_error("two numbers expected");
        b.profile.push_back({micrometer(p.members[0]), micrometer(p.members[1])});
    }
}

Coord distance(Coord a, Coord b) {
    if (a >= b || (a < 0 && b > (std::numeric_limits<Coord>::max)() + a))
        throw std::runtime_error("invalid edge length");
    return b - a;
}

Coord radius(const Value& w) {
    const auto r = micrometer(w);
    if (r <= 0) throw std::runtime_error("non-positive radius or chamfer size");
    return r;
}

bool is_prism(const std::string& s) { return s == "prism_x" || s == "prism_y" || s == "prism_z"; }

Operation operation(const Value& op) {
    const auto& row = op.members;
    if (op.kind != '[' || row.empty() || row[0].kind != '"')
        throw std::runtime_error("invalid operation");
    const auto& name = row[0].text;
    Operation b{};
    if (name == "chamfer" || name == "fillet") {
        b.kind = name == "chamfer" ? OpKind::chamfer : OpKind::fillet;
        if (row.size() != 3 || row[1].kind != '{')
            throw std::runtime_error("invalid edge selection");
        const auto& sel = row[1];
        const auto& kind = sel.required("kind").text;
        b.radius = radius(row[2]);
        if (kind == "top_edges") {
            const auto& frame = sel.required("xyxy");
            if (frame.kind != '[' || frame.members.size() != 4)
                throw std::runtime_error("invalid top edge");
            b.upper = true;
            b.corner[2] = micrometer(sel.required("z"));
            for (int i = 0; i < 2; ++i) {
                b.corner[i] = micrometer(frame.members[i]);
                b.sizes[i] = distance(b.corner[i], micrometer(frame.members[i+2]));
            }
        } else if (kind == "along_y") {
            profile(b, sel.required("points"), 1);
            b.sizes[1] = micrometer(sel.required("min"));
        } else if (kind == "edges" || kind == "names") {
            const auto& list = sel.required("list");
            if (list.kind != '[') throw std::runtime_error("list of edge choices expected");
            b.choice = kind == "edges" ? Choice::edges : Choice::names;
            if (b.choice == Choice::edges) b.scale = 1000;
            for (const auto& w : list.members) {
                if (b.choice == Choice::names) {
                    if (w.kind != '"') throw std::runtime_error("edge name expected");
                    b.names.push_back(w.text);
                } else {
                    if (w.kind != '[' || w.members.size() != 2)
                        throw std::runtime_error("two edge points expected");
                    b.edges.push_back({point(w.members[0],6),point(w.members[1],6)});
                }
            }
        } else throw Unsupported("unknown edge selection " + kind);
        return b;
    }

    if (name == "base") b.kind = OpKind::base;
    else if (name == "subtract") b.kind = OpKind::min;
    else if (name == "add") b.kind = OpKind::plus;
    else throw Unsupported("unknown operation " + name);
    if (row.size() != 2 || row[1].kind != '[' ||
        row[1].members.empty() || row[1].members[0].kind != '"')
        throw std::runtime_error("invalid shape");
    const auto& shape = row[1].members;
    if (shape[0].text == "box") {
        if (shape.size() != 3) throw std::runtime_error("invalid box");
        b.corner = point(shape[1]);
        b.sizes = point(shape[2]);
    } else if (shape[0].text == "cyl") {
        if (shape.size() != 5 || shape[4].kind != '"')
            throw std::runtime_error("invalid cylinder");
        const auto& axis = shape[4].text;
        if (axis != "x" && axis != "y" && axis != "z") throw Unsupported("unknown axis " + axis);
        b.axis = axis[0] - 'x';
        b.shape = Shape::cyl;
        b.direction[b.axis] = 1;
        b.corner = point(shape[1]);
        b.radius = radius(shape[2]);
        b.length = b.sizes[b.axis] = micrometer(shape[3]);
    } else if (is_prism(shape[0].text)) {
        b.shape = Shape::prism;
        if (shape.size() != 4) throw std::runtime_error("invalid prism");
        profile(b, shape[1], 3);
        b.axis = shape[0].text.back() - 'x';
        b.corner[b.axis] = micrometer(shape[2]);
        b.sizes[b.axis] = micrometer(shape[3]);
    } else throw Unsupported("unknown shape " + shape[0].text);
    return b;
}

// One common decimal grid per recipe. A direction vector has its own scale, which cancels exactly in the
// normalization.
int decimals(const Value& w,int maximum=18) {
    if (w.kind != '#') throw std::runtime_error("number expected");
    const auto& s = w.text;
    const auto e = s.find_first_of("eE");
    const int exp = e == s.npos ? 0 : std::stoi(s.substr(e+1));
    auto digits = s.substr(0,e);
    auto i = digits.find('.');
    if (i == s.npos) i = digits.size();
    else digits.erase(i,1);
    if (digits.find_first_not_of("-0") == s.npos) return 0;
    while (digits.back() == '0') digits.pop_back();
    const auto n = std::int64_t(digits.size()) - std::int64_t(i) - exp;
    if (n > maximum) throw Unsupported("decimal scale out of range");
    return int(std::max<std::int64_t>(0,n));
}

Point direction(const Value& w) {
    if (w.kind == '"' && (w.text=="x" || w.text=="y" || w.text=="z")) {
        Point a{};
        a[w.text[0]-'x'] = 1;
        return a;
    }
    if (w.kind != '[' || w.members.size()!=3) throw std::runtime_error("invalid axis");
    int n = 0;
    for (auto& x : w.members) n = std::max(n,decimals(x));
    auto a = point(w,n);
    Coord d = 0;
    for (auto x : a) {
        if (x == INT64_MIN) throw Unsupported("axis out of range");
        d = std::gcd(d,x);
    }
    if (!d) throw std::runtime_error("zero axis");
    for (auto& x : a) x /= d;
    return a;
}

// A sphere rotated about its center stays the same sphere, also for a chain of nested rotations. Check the
// whole placement and compare on the decimal grid, without an angle tolerance.
const Value* fixed_sphere(const Value& v) {
    auto& a=v.members;
    if (a.size()==3 && a[0].text=="sphere") return &v;
    if (a.size()!=6 || a[0].text!="rotate" || a[3].kind!='#') return nullptr;
    auto sphere=fixed_sphere(a[1]);
    if (!sphere) return nullptr;
    if (a[2].kind!='[' || direction(a[2])==Point{}) return nullptr;
    int n=0;
    for (auto p:{&a[4],&a[5],&sphere->members[1]})
        for (auto& x:p->members) n=std::max(n,decimals(x));
    if (point(a[5],n)!=Point{} || point(a[4],n)!=point(sphere->members[1],n)) return nullptr;
    return sphere;
}

const Value& pack(const Value& v, std::shared_ptr<const Placement>& rotate) {
    if (v.kind!='[' || v.members.empty()) throw std::runtime_error("shape expected");
    if (v.members[0].text!="rotate") return v;
    if (v.members.size()!=6) throw std::runtime_error("invalid rotation");
    const auto& shape=v.members[1];
    if (shape.kind!='[' || shape.members.empty()) throw std::runtime_error("missing shape in rotation");
    const Value* kernel=&shape;
    std::shared_ptr<const Placement> inner;
    if (shape.members[0].text=="rotate") {
        if (auto sphere=fixed_sphere(v)) return *sphere;
        // Nested rotation: the innermost placement works first.
        kernel=&pack(shape,inner);
    }
    auto p = std::make_shared<Placement>();
    p->inner = inner;
    int j=0;
    for (int i=2;i<6;++i) {
        auto& a = v.members[i];
        if (i==3) {
            if (a.kind!='#') throw std::runtime_error("angle expected");
            p->numbers[j++] = a.text;
        } else {
            if (a.kind!='[' || a.members.size()!=3) throw std::runtime_error("vector expected");
            for (auto& x:a.members) {
                if (x.kind!='#') throw std::runtime_error("coordinate expected");
                p->numbers[j++] = x.text;
            }
        }
    }
    rotate = p;
    return *kernel;
}

// For intersecting axes with very fine start positions the origin can move to the exact intersection point. One
// rational parameter per axis remains.
BigInt grid(const Value& w,int n) {
    const auto i=w.text.find_first_of("eE");
    auto digits=w.text.substr(0,i);
    auto comma=digits.find('.');
    auto e=std::int64_t(n)+(i==digits.npos ? 0 : std::stoi(w.text.substr(i+1)));
    if (comma!=digits.npos) {
        e-=std::int64_t(digits.size()-comma-1);
        digits.erase(comma,1);
    }
    if (digits.find_first_not_of("-0")==digits.npos) return 0;
    while (e<0 && digits.back()=='0') { digits.pop_back(); ++e; }
    if (e<0 || e>256) throw Unsupported("decimal axis position out of range");
    digits.append(std::size_t(e),'0');
    return BigInt::read(digits);
}
void place_axes(Case& g,const Value& ops,int n,int m) {
    auto& a=g.ops[0]; auto& b=g.ops[1];
    auto& u=a.direction; auto& v=b.direction;
    std::shared_ptr<const Placement> d;
    const auto& p=pack(ops.members[0].members[1],d).members[1].members;
    const auto& q=pack(ops.members[1].members[1],d).members[1].members;
    if (p.size()!=3 || q.size()!=3) throw std::runtime_error("start point expected");
    BigInt scale=1;
    for (int j=n;j<m;++j) scale=scale*10;
    std::array<BigInt,3> P,Q;
    BigInt uu,vv,uv,up,vp;
    for (int j=0;j<3;++j) {
        P[j]=grid(p[j],m);
        Q[j]=grid(q[j],m);
        uu+=BigInt(u[j])*u[j]; vv+=BigInt(v[j])*v[j]; uv+=BigInt(u[j])*v[j];
        up+=u[j]*(P[j]-Q[j]); vp+=v[j]*(P[j]-Q[j]);
    }
    BigInt det=uu*vv-uv*uv;
    if (!det.sign()) throw Unsupported("fine start with parallel axes");
    AxisPlacement s{{},up*vv-vp*uv,det*scale};
    BigInt t=up*uv-vp*uu;
    for (int j=0;j<3;++j) {
        s.origin[j]=P[j]*det-u[j]*s.parameter;
        if (compare(s.origin[j],Q[j]*det-v[j]*t))
            throw Unsupported("fine start with skew axes");
    }
    a.axis_placement=std::make_shared<AxisPlacement>(s);
    s.parameter=t;
    b.axis_placement=std::make_shared<AxisPlacement>(std::move(s));
}

void general(Case& g, const Value& ops) {
    int n = 3;
    bool axis_placement=ops.members.size()==2;
    int start=3;
    auto old=[](const Value& op) {
        if (op.members.empty()) return false;
        const auto& s=op.members[0].text;
        return s=="chamfer" || s=="fillet" || (op.members.size()==2 &&
            !op.members[1].members.empty() && is_prism(op.members[1].members[0].text));
    };
    for (const auto& op : ops.members) {
        if (old(op)) { axis_placement=false; continue; }
        if (op.kind!='[' || op.members.size()!=2) throw Unsupported("free edge operation");
        if (op.members[0].text=="fillet_all") { axis_placement=false; n=std::max(n,decimals(op.members[1])); continue; }
        std::shared_ptr<const Placement> rotate;
        const auto& v=pack(op.members[1],rotate).members;
        if (v.empty()) throw std::runtime_error("missing shape");
        const auto& name=v[0].text;
        if (name!="cyl" || v.size()!=5) axis_placement=false;
        auto sizes=[&](auto& self_index,const Value& w)->void {
            if (w.kind=='[') for (auto& x:w.members) self_index(self_index,x);
            else if (w.kind=='#') n=std::max(n,decimals(w));
        };
        for (std::size_t i=1;i<v.size();++i) {
            if (i==1 && name=="cyl" && v[i].kind=='[') {
                for (auto& x:v[i].members) start=std::max(start,decimals(x,256));
            } else if (i+1!=v.size() || (name!="cyl" && name!="cone")) sizes(sizes,v[i]);
        }
    }
    axis_placement=axis_placement && start>n && start>17;
    if (!axis_placement) n=std::max(n,start);
    if (n>18) throw Unsupported("decimal scale out of range");
    Coord scale=1;
    for (int i=3;i<n;++i) scale*=10;
    for (const auto& op : ops.members) {
        auto& b=g.ops.emplace_back(Operation{});
        b.general=true;
        b.unit=scale;
        if (old(op)) {
            if (n!=3) throw Unsupported("edge operation off the µm grid");
            b=operation(op); b.general=true;
            continue;
        }
        const auto& s=op.members[0].text;
        if (s=="base") b.kind=OpKind::base;
        else if (s=="subtract") b.kind=OpKind::min;
        else if (s=="intersect") b.kind=OpKind::cut;
        else if (s=="add") b.kind=OpKind::plus;
        else if (s=="fillet_all") {
            b.kind=OpKind::fillet_all;
            b.radius=micrometer(op.members[1],n);
            if (b.radius<=0) throw std::runtime_error("invalid fillet");
            continue;
        } else throw Unsupported("unknown operation "+s);
        auto& v=pack(op.members[1],b.rotation).members;
        const auto& name=v[0].text;
        if (name=="revolved" && v.size()==3) {
            b.shape=Shape::rev;
            b.direction={0,0,1};
            b.corner=point(v[2],n);
            for (auto& q:v[1].members) {
                if (q.members.size()!=2) throw std::runtime_error("invalid profile");
                b.profile.push_back({micrometer(q.members[0],n),micrometer(q.members[1],n)});
            }
            if (b.profile.size()<3) throw std::runtime_error("incomplete profile");
            continue;
        }
        if (v.size()<3) throw Unsupported("unknown shape "+name);
        if (!axis_placement) b.corner=point(v[1],n);
        if (name=="box" && v.size()==3) {
            b.sizes=point(v[2],n);
            for (auto x:b.sizes) if (x<=0) throw std::runtime_error("invalid box");
            continue;
        }
        b.radius=micrometer(v[2],n);
        if (name=="sphere" && v.size()==3) b.shape=Shape::sphere;
        else if ((name=="cyl" && v.size()==5) || (name=="cone" && v.size()==6)) {
            b.shape=name=="cyl" ? Shape::cyl : Shape::cone;
            b.direction=direction(v.back());
            b.length=micrometer(v[v.size()-2],n);
            for (int j=0;j<3;++j) {
                Point axis{}; axis[j]=1;
                if (b.direction==axis) { b.axis=j; b.sizes[j]=b.length; }
            }
            b.end_radius=name=="cyl" ? b.radius : micrometer(v[3],n);
            if (b.length<=0 || b.end_radius<0) throw std::runtime_error("invalid height or radius");
            if (b.radius==b.end_radius) b.shape=Shape::cyl;
        } else if (name=="torus" && v.size()==6) {
            b.shape=Shape::torus;
            b.direction={0,0,1};
            b.end_radius=micrometer(v[3],n);
            b.angles={micrometer(v[4],3),micrometer(v[5],3)};
            if (b.end_radius<=0) throw std::runtime_error("invalid tube radius");
        } else throw Unsupported("unknown shape "+name);
        if (b.radius<0 || (!b.radius && b.shape!=Shape::cone)) throw std::runtime_error("invalid radius");
    }
    if (axis_placement) place_axes(g,ops,n,start);
}

// No conversion via double for a very fine axis or a large translation. Keep the old grid when it fits, so that
// the existing algebraic charts and the exact common axis position can be used.
bool fine(Case& g,const Value& ops) {
    std::vector<Operation> row;
    for (auto& op:ops.members) {
        if (op.kind!='[' || op.members.size()!=2) return false;
        auto& b=row.emplace_back(Operation{});
        b.general=true;
        auto& s=op.members[0].text;
        if (s=="base") b.kind=OpKind::base;
        else if (s=="subtract") b.kind=OpKind::min;
        else if (s=="add") b.kind=OpKind::plus;
        else if (s=="intersect") b.kind=OpKind::cut;
        else return false;
        auto& v=pack(op.members[1],b.rotation).members;
        if (v.empty()) return false;
        auto& name=v.front().text;
        if (name=="box" && v.size()==3) b.shape=Shape::box;
        else if (name=="sphere" && v.size()==3) b.shape=Shape::sphere;
        else if (name=="cyl" && v.size()==5) b.shape=Shape::cyl;
        else if (name=="cone" && v.size()==6) b.shape=Shape::cone;
        else return false;
        auto q=std::make_shared<FineSizes>();
        int n=3;
        for (std::size_t j=1;j<v.size();++j) {
            if (v[j].kind=='[') for (auto& x:v[j].members) n=std::max(n,decimals(x,256));
            else if (v[j].kind=='#') n=std::max(n,decimals(v[j],256));
        }
        q->denominator=1;
        for (int j=3;j<n;++j) q->denominator=q->denominator*10;
        auto size=[&](const Value& x){
            if (x.kind!='#') throw std::runtime_error("number expected");
            return grid(x,n);
        };
        auto vector=[&](const Value& x){
            if (x.kind!='[' || x.members.size()!=3) throw std::runtime_error("three numbers expected");
            return std::array<BigInt,3>{size(x.members[0]),size(x.members[1]),size(x.members[2])};
        };
        q->corner=vector(v[1]);
        if (b.shape==Shape::box) {
            q->sizes=vector(v[2]);
            for (auto& x:q->sizes) if (x.sign()<=0) return false;
        } else {
            q->radius=size(v[2]);
            if (q->radius.sign()<0 || (!q->radius.sign() && b.shape!=Shape::cone)) return false;
            if (b.shape!=Shape::sphere) {
                q->length=size(v[v.size()-2]);
                q->end_radius=b.shape==Shape::cyl?q->radius:size(v[3]);
                if (q->length.sign()<=0 || q->end_radius.sign()<0 ||
                    (!q->radius.sign() && !q->end_radius.sign())) return false;
                if (!compare(q->radius,q->end_radius)) b.shape=Shape::cyl;
                if (v.back().kind=='"') {
                    auto axis=direction(v.back());
                    for (int j=0;j<3;++j) q->direction[j]=axis[j];
                } else q->direction=vector(v.back());
                if (!q->direction[0].sign() && !q->direction[1].sign() && !q->direction[2].sign()) return false;
            }
        }
        b.fine=std::move(q);
    }
    g.ops=std::move(row);
    return true;
}

bool identical(const Value& a, const Value& b) {
    return a.kind == b.kind && a.text == b.text && a.key == b.key &&
           std::equal(a.members.begin(),a.members.end(),b.members.begin(),b.members.end(),identical);
}

// Only directly after base A is the current material all of A. A minus (B intersect A) = A minus B. Also A
// intersect (B intersect A) = A intersect B. Compare the whole input tree, including the original number
// notations.
std::optional<Value> simplify(const Value& ops) {
    if (ops.members.size() < 2) return {};
    const auto& a = ops.members[0];
    const auto& b = ops.members[1];
    if (a.kind != '[' || b.kind != '[' || a.members.size() != 2 || b.members.size() != 2 ||
        a.members[0].text != "base" || (b.members[0].text != "subtract" && b.members[0].text != "intersect"))
        return {};
    const auto& base = a.members[1];
    const auto& shape = b.members[1];
    const bool rotate = shape.kind == '[' && shape.members.size() == 6 && shape.members[0].text == "rotate";
    if (rotate && (base.kind != '[' || base.members.size() != 6 || base.members[0].text != "rotate" ||
                  !std::equal(shape.members.begin()+2,shape.members.end(),base.members.begin()+2,identical)))
        return {};
    const auto& slice = rotate ? shape.members[1] : shape;
    if (slice.kind != '[' || slice.members.size() != 3 || slice.members[0].text != "intersection") return {};
    for (int j : {1,2}) {
        if (!identical(rotate ? base.members[1] : base,slice.members[j])) continue;
        Value out = ops;
        auto& v = out.members[1].members[1];
        (rotate ? v.members[1] : v) = slice.members[3-j];
        return out;
    }
    return {};
}

bool is_slice(const Value& w) {
    if (w.kind!='[' || w.members.empty()) return false;
    auto& name=w.members.front().text;
    return name=="intersection" || (name=="rotate" && w.members.size()==6 && is_slice(w.members[1]));
}

bool nested_slice(const Value& ops) {
    return std::any_of(ops.members.begin(),ops.members.end(),[](auto& op) {
        return op.members.size()==2 && is_slice(op.members[1]);
    });
}

// Every nested intersection is a conjunction. Keep all shape conditions with the same operand, also for
// subtract and add. A placement of the whole intersection acts on every leaf. The size reader sees one shared
// grid.
Value split_slices(const Value& ops,std::vector<std::size_t>& continuation,bool with_operation) {
    Value row{'['};
    const Value cut{'"',{},"intersect"};
    for (auto& op:ops.members) {
        if(with_operation && (op.members.size()!=2 || !is_slice(op.members[1]))){
            row.members.push_back(op);
            continue;
        }
        if (op.kind!='[' || op.members.size()!=2 || op.members[0].kind!='"')
            throw Unsupported("shape operation expected in an intersection");
        auto& kind=op.members[0];
        if (kind.text!="base" && kind.text!="add" && kind.text!="subtract" && kind.text!="intersect")
            throw Unsupported("edge operation in an intersection");
        const auto begin=row.members.size();
        auto append=[&](auto& self_index,const Value& w,const Value* rotate)->void {
            if (w.kind!='[' || w.members.empty()) throw Unsupported("missing shape in an intersection");
            auto& name=w.members[0].text;
            if (name=="intersection") {
                if (w.members.size()!=3) throw Unsupported("an intersection expects two shapes");
                self_index(self_index,w.members[1],rotate);
                self_index(self_index,w.members[2],rotate);
                return;
            }
            if (name=="rotate" && w.members.size()==6 && is_slice(w.members[1])) {
                if (rotate) throw Unsupported("nested rotations of an intersection");
                self_index(self_index,w.members[1],&w);
                return;
            }
            const auto i=row.members.size();
            if (i!=begin) continuation.push_back(i);
            Value v=w;
            if (rotate) {
                Value d{'[',{},{},{rotate->members[0],std::move(v)}};
                d.members.insert(d.members.end(),rotate->members.begin()+2,rotate->members.end());
                v=std::move(d);
            }
            row.members.push_back({'[',{},{},{i==begin ? kind:cut,std::move(v)}});
        };
        append(append,op.members[1],nullptr);
    }
    return row;
}
void read_slices(Case& g,const Value& ops) {
    std::vector<std::size_t> continuation;
    auto row=split_slices(ops,continuation,false);
    try { general(g,row); }
    catch (const std::runtime_error&) { if (!fine(g,row)) throw; }
    for (auto i:continuation) g.ops[i].kind=OpKind::section;
}

// A length, angle or selection query need not lie on the grid of the older recipe format. Keep the last digit
// of the input too.
namespace operations {
using namespace feat;
void require(bool ok,const std::string& what){
    if(!ok) throw Unsupported(what);
}
void fields(const Value& w,std::initializer_list<std::string_view> names){
    require(w.kind=='{',"options expected");
    for(auto& x:w.members)
        require(std::find(names.begin(),names.end(),x.key)!=names.end(),"unknown option "+x.key);
}
const auto& list(const Value& w,std::size_t n=0){
    require(w.kind=='[' && (!n || w.members.size()==n),"invalid list in operation");
    return w.members;
}
R number(const Value& w){
    int n=decimals(w,256);
    Z d(1);
    for(int j=0;j<n;++j) d=d*10;
    return R(Q(grid(w,n),d));
}
R positive(const Value& w){
    auto d=number(w);
    require(d>0,"positive size expected");
    return d;
}
P point3(const Value& w){
    const auto& a=list(w,3);
    return {number(a[0]),number(a[1]),number(a[2])};
}
void shape(Op& b,const Value& w){
    auto& a=list(w);
    require(!a.empty() && a[0].kind=='"',"missing shape");
    b.shape=a[0].text;
    auto& s=b.shape;
    if(s=="rotate" && !b.rotate && a.size()==6){
        b.rotate=true;
        b.rot_axis=point3(a[2]); b.degrees=number(a[3]);
        b.center=point3(a[4]); b.shift=point3(a[5]);
        require(b.rot_axis!=P{},"missing rotation axis");
        shape(b,a[1]);
    } else if(s=="box" && a.size()==3){
        b.angle=point3(a[1]); b.sizes=point3(a[2]);
        for(auto& x:b.sizes) require(x>0,"invalid box");
    } else if((s=="cyl" && a.size()==5)||(s=="cone" && a.size()==6)){
        b.angle=point3(a[1]); b.radius=number(a[2]);
        b.end_radius=s=="cyl"?b.radius:number(a[3]);
        require(b.radius>=0 && b.end_radius>=0 && b.radius+b.end_radius>0,"invalid radii");
        b.length=positive(a[a.size()-2]);
        if(a.back().kind=='"'){
            b.axis=int(std::string("xyz").find(a.back().text));
            require(a.back().text.size()==1 && b.axis>=0,"invalid axis");
            b.direction=axis(b.axis);
        } else {
            b.direction=point3(a.back());
            require(b.direction!=P{},"as missing");
            b.axis=-1;
            for(int j=0;j<3;++j) if(b.direction[j]>0 && b.direction==b.direction[j]*axis(j)) b.axis=j;
        }
        if(b.axis>=0) b.sizes[b.axis]=b.length;
    } else if((s=="sphere" && a.size()==3)||(s=="torus" && a.size()==6)){
        b.angle=point3(a[1]); b.radius=positive(a[2]);
        if(s=="torus"){
            b.end_radius=positive(a[3]); b.begin=number(a[4]); b.end=number(a[5]);
            b.direction=axis(2);
        }
    } else if((s=="revolved" && a.size()==3) ||
              (is_prism(s) && a.size()==4)){
        for(auto& p:list(a[1])){
            auto& v=list(p,2);
            b.profile.push_back({number(v[0]),number(v[1])});
        }
        require(b.profile.size()>=3,"incomplete profile");
        if(s=="revolved") b.angle=point3(a[2]);
        else {
            b.axis=s.back()-'x';
            b.angle[b.axis]=number(a[2]);
            b.sizes[b.axis]=b.length=positive(a[3]);
        }
    } else throw Unsupported("unknown or invalid shape "+s);
}
std::vector<sweep::Loop10> section(const Value& w){
    std::vector<sweep::Loop10> out;
    for(auto& loop:list(w)){
        auto& l=list(loop);
        auto& v=out.emplace_back();
        if(l.size()==3 && l[0].text=="circle"){
            v.points.push_back(point3(l[1]));
            v.radius=positive(l[2]);
        } else {
            require(l.size()==2 && l[0].text=="polygon","invalid profile loop");
            for(auto& p:list(l[1])) v.points.push_back(point3(p));
            require(v.points.size()>=3,"profile loop too short");
        }
    }
    require(!out.empty(),"empty sweep profile");
    return out;
}

SweepRecipe read_sweep(const Value& ops){
    if(ops.members.empty()) return {};
    auto& base=ops.members.front().members;
    if(base.size()<2 || base[0].text!="base" || base[1].members.empty() ||
       base[1].members[0].text!="sweep") return {};
    list(ops);
    list(ops.members.front(),2);
    auto& w=list(base[1],2)[1];
    auto& path=list(w.required("path"));
    require(!path.empty(),"empty sweep path");
    auto o=std::make_shared<sweep::Recipe>();
    o->kind=path[0].text;
    if(o->kind=="arc" && path.size()==4){
        // The sweep route knows only a fixed profile and planar ends.
        fields(w,{"profile","path"});
        require(ops.members.size()==1,"operation after a partial revolution not supported");
        o->profile=section(w.required("profile"));
        o->path={point3(path[1]),point3(path[2])};
        o->degrees=positive(path[3]);
        return o;
    }
    o->profile=section(w.required("profile"));
    if(o->kind=="polygon_path"){
        fields(w,{"profile","path"});
        require(path.size()==3,"polygon path without corner kind");
        o->angle=path[2].text;
        require(o->angle=="round" || o->angle=="miter","unknown corner kind");
        for(auto& node:list(path[1])){
            P p;
            int j=0;
            for(auto& x:list(node,3)){
                if(x.kind=='['){
                    auto& a=list(x,2);
                    require(a[0].text=="sqrt","unknown path coordinate");
                    p[j++]=root(number(a[1]));
                } else p[j++]=number(x);
            }
            o->path.push_back(p);
        }
        require(o->path.size()>=3,"polygon path too short");
    } else if(o->kind=="helix"){
        fields(w,{"profile","path","orientation","ending"});
        require(path.size()==5,"incomplete helix");
        o->path={point3(path[1]),point3(path[2])};
        o->pitch=number(path[3]);
        o->windings=positive(path[4]);
        if(auto p=w.field("ending")) o->ending=p->text;
        if(auto p=w.field("orientation")) o->orientation=p->text;
    } else {
        fields(w,{"profile","path","end_profile"});
        require(((o->kind=="arc" && path.size()==5) || (o->kind=="line" && path.size()==4))
            && path.back().text=="linear","unknown path or profile variation");
        o->path={point3(path[1]),point3(path[2])};
        if(o->kind=="arc") o->degrees=positive(path[3]);
        o->end_profile=section(w.required("end_profile"));
    }
    if(ops.members.size()!=1){
        auto& plus=list(list(ops,2)[1],2);
        require(plus[0].text=="add","unknown operation after the sweep");
        shape(o->addition.emplace(),plus[1]);
    }
    return o;
}

void edge(Op& b,const Value& sel,const Value& a){
    fields(sel,{"kind","list"});
    require(sel.required("kind").text=="edges","edge choice expected");
    for(auto& e:list(sel.required("list"))){
        auto& v=list(e,2);
        b.edges.push_back({point3(v[0]),point3(v[1])});
    }
    require(!b.edges.empty(),"empty edge choice");
    if(a.kind=='#'){ b.d=b.d2=positive(a);return; }
    bool round=b.kind=="fillet";
    if(auto p=a.field("face")){
        auto& v=list(*p);
        require(!v.empty(),"empty reference face");
        if(v[0].kind=='[') for(auto& q:v) b.points.push_back(point3(q));
        else b.points.push_back(point3(*p));
    }
    if(auto w=a.field("variation")){
        if(round) fields(a,{"variation"});
        else fields(a,{"variation","face"});
        for(auto& k:list(*w)){
            auto& v=list(k,round?2:3);
            auto x=number(v[1]),y=round?x:number(v[2]);
            require(x>=0 && y>=0 && (round||x>0||y>0),"invalid radius course");
            require(!b.points.empty() || x==y,"missing reference face");
            b.course.push_back({point3(v[0]),x,y});
        }
        require(b.course.size()>=2,"incomplete radius course");
    } else {
        require(!round && !b.points.empty(),"invalid edge parameters");
        if(auto pairing=a.field("distances")){
            fields(a,{"distances","face"});
            auto& v=list(*pairing,2);
            b.d=positive(v[0]); b.d2=positive(v[1]);
        } else {
            fields(a,{"distance","angle","face"});
            b.d=positive(a.required("distance"));
            b.angle_degrees=positive(a.required("angle")); b.with_angle=true;
            require(b.angle_degrees<180,"invalid chamfer angle");
        }
    }
}
Ops read(const Value& row){
    if(nested_slice(row)){
        std::vector<std::size_t> continuation;
        auto out=read(split_slices(row,continuation,true));
        // Only for base and intersect may the conjunction be flattened. Keep the grouping of a composite add or
        // subtract operand.
        for(auto j:continuation) if(out[j-1].kind!="base" && out[j-1].kind!="intersect")
            out[j].kind="intersection";
        return out;
    }
    Ops out;
    for(auto& op:list(row)){
        auto& v=list(op);
        require(v.size()>=2 && v[0].kind=='"',"incomplete operation");
        auto& b=out.emplace_back();
        auto& s=b.kind=v[0].text;
        require((s=="base")== (out.size()==1),"a base is expected as the first operation");
        if(s=="base"||s=="subtract"||s=="add"||s=="intersect"){
            list(op,2); shape(b,v[1]);
        } else if(s=="chamfer"||s=="fillet"){
            list(op,3); edge(b,v[1],v[2]);
        } else {
            const bool direct=s=="delete_faces" || s=="move_faces" || s=="offset_faces";
            require(direct||s=="draft"||s=="shell"||s=="thicken"||s=="offset","unknown operation "+s);
            std::size_t n=s=="draft"?5:(s=="offset"||s=="delete_faces")?2:3;
            require(v.size()==n || (!direct && v.size()==n+1),"number of parameters of "+s);
            if(s!="offset"){
                fields(v[1],{"kind","points"});
                require(v[1].required("kind").text=="faces","face choice expected");
                for(auto& p:list(v[1].required("points"))) b.points.push_back(point3(p));
            }
            if(direct){
                require(!b.points.empty(),"empty face choice");
                if(s=="move_faces") b.shift=point3(v[2]);
                if(s=="offset_faces") b.d=number(v[2]);
            } else if(s=="draft"){
                b.direction=point3(v[2]); b.neutral=point3(v[3]); b.angle_degrees=number(v[4]);
                require(b.direction!=P{} && abs(b.angle_degrees)<90,"invalid draft");
                if(v.size()>n){
                    fields(v[n],{"parting"});
                    if(auto p=v[n].field("parting")){
                        require(p->kind=='t'||p->kind=='f',"boolean separation expected");
                        b.separation=p->kind=='t';
                    }
                }
            } else {
                b.d=s=="offset"?number(v[1]):positive(v[2]);
                b.side=s=="shell"?"inside":"outside";
                if(v.size()>n){
                    if(s=="offset") fields(v[n],{"join"});
                    else fields(v[n],{"join","side"});
                    if(auto p=v[n].field("join")){
                        require(p->text=="arc"||p->text=="intersection","unknown connection");
                        b.cut=p->text=="intersection";
                    }
                    if(auto p=v[n].field("side")){
                        b.side=p->text;
                        require(b.side=="inside"||b.side=="outside"||(s=="thicken"&&b.side=="both"),"unknown side");
                    }
                }
            }
        }
    }
    require(!out.empty(),"empty operation");
    return out;
}
}

// Pattern of a tool: ["subtract" | "add", ["pattern", shape, [step, count], ...]] is the same operation with the
// shape at every grid point of the pattern (the shape shifted by i * step per direction, i = 0 .. count - 1),
// like a series of drillings at once. The shape has its placement point as first argument (box, cyl, sphere,
// cone, torus). Added up in exact decimals.
struct Decimal { std::int64_t m = 0; int e = 0; }; // m * 10^e
Decimal decimal(const std::string& t) {
    Decimal d;
    std::size_t i = 0;
    bool min = i < t.size() && t[i] == '-';
    if (min || (i < t.size() && t[i] == '+')) ++i;
    bool point = false;
    for (; i < t.size() && t[i] != 'e' && t[i] != 'E'; ++i) {
        if (t[i] == '.') { point = true; continue; }
        if (t[i] < '0' || t[i] > '9') throw std::runtime_error("pattern: invalid number");
        if (d.m > (std::int64_t(1) << 58)) throw Unsupported("pattern: number too long");
        d.m = d.m*10+(t[i]-'0');
        if (point) --d.e;
    }
    if (i < t.size()) d.e += std::stoi(t.substr(i+1));
    if (min) d.m = -d.m;
    return d;
}
std::string text(Decimal d) {
    while (d.e > 0) { d.m *= 10; --d.e; }
    std::string t = std::to_string(d.m < 0 ? -d.m : d.m);
    if (d.e < 0) {
        const std::size_t k = std::size_t(-d.e);
        if (t.size() <= k) t.insert(0,k+1-t.size(),'0');
        t.insert(t.size()-k,".");
    }
    return (d.m < 0 ? "-" : "")+t;
}
Decimal sum(Decimal a, Decimal b) {
    while (a.e > b.e) { a.m *= 10; --a.e; }
    while (b.e > a.e) { b.m *= 10; --b.e; }
    return {a.m+b.m,a.e};
}
std::optional<Value> patterns(const Value& ops) {
    auto is_pattern = [](const Value& op) {
        return op.kind == '[' && op.members.size() == 2 && op.members[1].kind == '[' &&
               !op.members[1].members.empty() && op.members[1].members[0].text == "pattern";
    };
    if (std::none_of(ops.members.begin(),ops.members.end(),is_pattern)) return {};
    Value out = ops;
    out.members.clear();
    for (const auto& op : ops.members) {
        if (!is_pattern(op)) { out.members.push_back(op); continue; }
        const auto& p = op.members[1].members;
        if (op.members[0].text != "subtract" && op.members[0].text != "add")
            throw Unsupported("pattern only for subtract or add");
        if (p.size() < 3 || p[1].kind != '[' || p[1].members.size() < 2 || p[1].members[1].kind != '[' ||
            p[1].members[1].members.size() != 3)
            throw std::runtime_error("pattern: shape with a placement point expected");
        const auto& name = p[1].members[0].text;
        if (name != "box" && name != "cyl" && name != "sphere" && name != "cone" && name != "torus")
            throw Unsupported("pattern of a " + name);
        std::vector<std::pair<std::array<Decimal,3>,long>> directions;
        for (std::size_t j = 2; j < p.size(); ++j) {
            const auto& r = p[j];
            if (r.kind != '[' || r.members.size() != 2 || r.members[0].kind != '[' || r.members[0].members.size() != 3 ||
                r.members[1].kind != '#')
                throw std::runtime_error("pattern: [step, count] expected");
            std::array<Decimal,3> step;
            for (int k = 0; k < 3; ++k) step[k] = decimal(r.members[0].members[k].text);
            const long n = std::stol(r.members[1].text);
            if (n < 1 || n > 100000) throw Unsupported("pattern: count out of range");
            directions.push_back({step,n});
        }
        std::array<Decimal,3> base;
        for (int k = 0; k < 3; ++k) base[k] = decimal(p[1].members[1].members[k].text);
        std::vector<long> i(directions.size(),0);
        for (;;) {
            Value w = op;
            w.members[1] = p[1];
            for (int k = 0; k < 3; ++k) {
                Decimal x = base[k];
                for (std::size_t j = 0; j < directions.size(); ++j)
                    x = sum(x,{directions[j].first[k].m*i[j],directions[j].first[k].e});
                w.members[1].members[1].members[k].text = text(x);
            }
            out.members.push_back(std::move(w));
            std::size_t j = directions.size();
            while (j-- > 0) {
                if (++i[j] < directions[j].second) break;
                i[j] = 0;
            }
            if (j == std::size_t(-1)) break;
        }
    }
    return out;
}

void fill(Case& g, const Value& w, bool phase5) {
    const auto* name = w.field("name");
    if (!name || name->kind != '"') throw std::runtime_error("name missing");
    g.name = name->text;
    const auto* group = w.field("group");
    if (group && group->kind == '"') g.group = group->text;
    const auto* ref = w.field("ref");
    if (ref && ref->kind != 'n') {
        const char* begin = ref->text.data();
        const char* ending = begin + ref->text.size();
        if (ref->kind != '#' || read_double(begin, ending, g.ref.emplace()).ec != std::errc{})
            throw std::runtime_error("invalid reference");
    }
    const auto* exact = w.field("exact");
    if (exact && exact->kind == '"') g.exact = exact->text;
    const auto* ops = w.field("ops");
    if (!ops || ops->kind != '[' || ops->members.empty())
        throw std::runtime_error("no operations");
    const auto written_out = patterns(*ops);
    if (written_out) ops = &*written_out;
    g.ops.reserve(ops->members.size());
    if (phase5) {
        const auto shorter = simplify(*ops);
        if (shorter) ops = &*shorter;
        try {
            for (const auto& op : ops->members) g.ops.push_back(operation(op));
            const auto cyl=[](auto& b){return b.shape==Shape::cyl;};
            if (!std::all_of(g.ops.begin(),g.ops.end(),cyl) &&
                !(g.ops.size()==2 && g.ops[0].shape==Shape::box && cyl(g.ops[1]) && g.ops[1].axis!=1))
                return;
        } catch (const std::runtime_error&) {}
        g.ops.clear();
        if (nested_slice(*ops)) {
            read_slices(g,*ops);
            return;
        }
        try { general(g,*ops); }
        catch (const std::runtime_error&) { if (!fine(g,*ops)) throw; }
    } else for (const auto& op : ops->members) g.ops.push_back(operation(op));
}

}

std::vector<Case> read_bank(std::string_view json, bool phase5) {
    std::vector<Case> cases;
    Reader(json).bank([&](const Value& w) {
        auto& g = cases.emplace_back();
        try {
            fill(g, w, phase5);
        } catch (const Unsupported& e) {
            g.supported = false;
            g.error = e.what();
        } catch (const std::runtime_error& e) {
            g.error = e.what();
        }
    });
    return cases;
}

Recipe find_recipe(std::string_view json,std::string_view name,FeatRecipe* extra,SweepRecipe* sweep_op) {
    Recipe recipe;
    if(extra) *extra={};
    if(sweep_op) sweep_op->reset();
    Reader(json).bank([&](Value w) {
        const auto* id=w.field("name");
        if (!id || id->kind!='"' || id->text!=name) return;
        if (recipe) throw Unsupported("duplicate recipe name");
        w.members.erase(std::remove_if(w.members.begin(),w.members.end(),[](const Value& v) {
            return v.key!="name" && v.key!="ops";
        }),w.members.end());
        if(sweep_op) if(auto row=w.field("ops")) *sweep_op=operations::read_sweep(*row);
        if(extra) if(auto row=w.field("ops")) {
            for(auto& v:row->members) if(!v.members.empty()){
                auto& s=v.members[0].text;
                if((s=="chamfer"||s=="fillet") && v.members.size()>1){
                    auto k=v.members[1].field("kind");
                    if(k && (k->text=="top_edges" || k->text=="along_y" || k->text=="names"))
                        continue;
                }
                if(s=="chamfer"||s=="fillet"||s=="draft"||s=="shell"||s=="thicken"||s=="offset"||
                   s=="delete_faces"||s=="move_faces"||s=="offset_faces"){
                    *extra=[r=*row]{ return operations::read(r); };
                    break;
                }
            }
        }
        recipe=[w=std::move(w)] {
            Case g;
            try { fill(g,w,true); }
            catch (const std::runtime_error& e) {
                if (auto* ops=w.field("ops"); ops && nested_slice(*ops))
                    throw Unsupported(e.what());
                throw;
            }
            return std::move(g.ops);
        };
    });
    return recipe;
}

// The same JSON reader as for find_recipe. Only the shape and its size rows go to the arithmetic route, even
// when the recipe contains reference fields.
static std::optional<spline11::Command> size_rows(std::string_view bank,std::string_view name,
                                                std::string_view route) {
    using spline11::require;
    std::optional<spline11::Command> command;
    if (bank.find(route)==std::string_view::npos) return {};
    Reader(bank).bank([&](const Value& w) {
        const auto* id=w.field("name");
        const auto* ops=w.field("ops");
        if (!id || id->text!=name || !ops || ops->members.empty()) return;
        const auto& op=ops->members.front();
        const auto& a=op.members;
        if (a.empty() || a[0].text!=route) return;
        require(!command && ops->kind=='[' && ops->members.size()==1 && op.kind=='[' &&
            a.size()==3 && a[1].kind=='"' && a[2].kind=='{',"invalid spline command");
        auto& o=command.emplace();
        o.kind=a[1].text;
        for (const auto& field:a[2].members) {
            require(field.kind=='[' && !field.members.empty(),"empty size row");
            auto& row=o.sizes[field.key];
            for (const auto& g:field.members) {
                double x=0;
                const auto* end=g.text.data()+g.text.size();
                auto p=read_double(g.text.data(),end,x);
                require(g.kind=='#' && p.ec==std::errc{} && p.ptr==end && std::abs(x)<=1e5,
                    "invalid number in spline command");
                row.push_back(x);
            }
        }
    });
    return command;
}

std::optional<spline11::Command> spline11::find(std::string_view bank,std::string_view name) {
    return size_rows(bank,name,"spline11");
}

std::vector<Case> read_test_bank(std::string_view json) {
    auto bank = read_bank(json);
    bank.erase(std::remove_if(bank.begin(),bank.end(),[](const auto& g) {
        return g.group.compare(0,8,"general ") == 0;
    }),bank.end());
    return bank;
}

std::string quote(std::string_view text) {
    constexpr char hex[] = "0123456789abcdef";
    std::string s = "\"";
    for (char c : text) {
        const auto u = static_cast<unsigned char>(c);
        if (u < 32) {
            s += "\\u00";
            s += hex[u >> 4];
            s += hex[u & 15];
        } else {
            if (c == '"' || c == '\\') s += '\\';
            s += c;
        }
    }
    return s + '"';
}

}
