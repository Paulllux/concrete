// The offset of paths of segments and circular arcs (see path_offset.h), on the arrangement of their level lines.
//
// D = {x : distance(x, paths) <= d}. Its boundary consists of parts of the level lines: a line or arc parallel to every piece, an
// arc about every corner and about the ends of an open path. A part is on the boundary when no piece is nearer than d and D lies on
// one side of it only; both are exact. Sources per decision: proeven/kern/literatuur/path_offset.md.
#include "exact/path_offset.h"
#include "exact/arrangement.h"
#include "core/libm.h"
#include <algorithm>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace wkern::face_exact {
namespace {

[[noreturn]] void refuse(const std::string& before, const Pt& p, const std::string& after = "") {
    throw RefusedAt(before,dbl(p.r),dbl(p.t),after);
}

bool is_corner(const Cand& k) { return k.sector && k.own.size() == 2; }

// Both sides at a corner, extended until they meet: from the end of `before` to the meeting point, and on to the begin of `behind`.
// Two circles may meet twice: the first meeting point along both, and otherwise the one nearest to the corner.
struct Extension { Piece first, second; };
std::optional<Extension> extended(const Piece& before, const Piece& behind, const Pt& corner) {
    const Piece back = reversed(behind);
    std::optional<Pt> meet;
    for (const auto& x : cut_surfaces(before,behind)) {
        if (!past(before,x) || !past(back,x)) continue;
        if (!meet) { meet = x; continue; }
        const int first = after(before,x,*meet), second = after(back,x,*meet);
        if (first == second ? first < 0 : vgl(inw(x - corner,x - corner),inw(*meet - corner,*meet - corner)) < 0) meet = x;
    }
    if (!meet) return std::nullopt;
    Extension e{before,behind};
    e.first.p = before.q; e.first.q = *meet;
    e.second.p = *meet; e.second.q = behind.p;
    return e;
}

class Offset {
public:
    Offset(const Paths& paths, const Ex& distance, int which, bool is_sharp) : given(paths), side(which), sharp(is_sharp) {
        Pred near;
        near.kind = Pred::distance;
        near.d = distance;
        for (std::size_t k = 0; k < given.pieces.size(); ++k) {
            Chain chain;
            chain.is_closed = given.closed;
            for (std::size_t i = 0; i < given.pieces[k].size(); ++i) {
                chain.pieces.push_back(int(near.opw.size()));
                near.opw.push_back(given.pieces[k][i]);
                origin.push_back(given.origin.at(k).at(i));
            }
            chains.push_back(std::move(chain));
        }
        preds.push_back(std::move(near));
        // An open path is cut against all of its surroundings, also for the offset on one side.
        for (int z : given.closed ? std::vector<int>{side} : std::vector<int>{1,-1}) add_level_lines(z);
    }
    std::vector<OffsetPath> build() {
        const bool inward = given.closed && side > 0;
        const auto edges = arrange(preds,cand,[&](const std::vector<bool>& in) {
            bool filled = in[0];
            for (std::size_t p = 1; p < in.size(); ++p) if (int(p) != body) filled = filled || in[p];
            if (inward) return !filled && (body < 0 || in[std::size_t(body)]);
            return filled || (body > 0 && in[std::size_t(body)]);
        },true);
        std::vector<OffsetPath> out;
        for (const auto& loop : loops(edges,[&](const Edge& a, const Edge& b) { return one_source(a,b); },true)) take(loop,out);
        return out;
    }

private:
    const Paths& given;
    const int side;
    const bool sharp;
    std::vector<int> origin;     // per piece, all paths in a row
    std::vector<Chain> chains;
    std::vector<Pred> preds;     // the distance to the paths, the inside of closed paths (only for sharp corners), the corners
    std::vector<Cand> cand;
    std::vector<int> side_of;    // per candidate
    int body = -1;

    void add_level_lines(int z) {
        const std::size_t first = cand.size();
        level_lines(preds[0],chains,z,0,cand);
        if (sharp && (!side || z == side)) add_sharp_corners(first,z);
        side_of.resize(cand.size(),z);
    }
    void add_sharp_corners(std::size_t first, int z) {
        if (given.closed && body < 0) {
            body = int(preds.size());
            Pred inside;
            inside.g = given.pieces;
            preds.push_back(std::move(inside));
        }
        std::map<int,std::size_t> parallel;
        const std::size_t last = cand.size();
        for (std::size_t i = first; i < last; ++i) if (!cand[i].sector) parallel[cand[i].own.front()] = i;
        for (std::size_t i = first; i < last; ++i) if (is_corner(cand[i])) {
            const int e1 = cand[i].own[0], e2 = cand[i].own[1];
            if (!parallel.count(e1) || !parallel.count(e2)) continue;
            // Both along the path; right of it the level lines run along with it.
            Piece before = cand[parallel[e1]].s, behind = cand[parallel[e2]].s;
            if (z > 0) { before = reversed(before); behind = reversed(behind); }
            const Pt mid = cand[i].mid;
            const auto e = extended(before,behind,mid);
            if (!e) continue;
            Cycle corner{line(mid,e->first.p),e->first,e->second,line(e->second.q,mid)};
            if (meets_itself(corner)) continue;
            if (z > 0) { std::reverse(corner.begin(),corner.end()); for (auto& s : corner) s = reversed(s); }
            // The lines to the corner itself lie nearer to it than d.
            for (int k : {1,2}) {
                Cand c;
                c.s = corner[std::size_t(k)];
                c.pred = int(preds.size());
                const int beside = (k == 1) == (z < 0) ? e1 : e2;
                c.own = {beside};
                c.along = int(parallel[beside]);
                c.skip = {int(i)}; // it touches the arc about the corner where it begins
                cand.push_back(std::move(c));
            }
            Pred filled;
            filled.g = {std::move(corner)};
            preds.push_back(std::move(filled));
        }
    }

    // The origin of a candidate, and whether it goes about the corner behind that piece.
    std::pair<int,bool> source(int i) const {
        const Cand& k = cand[std::size_t(i)];
        if (k.sector && k.own.size() == 1 && same(k.mid,preds[0].opw.front().p)) return {-1,true};
        return {origin[std::size_t(k.own.front())],k.sector};
    }
    bool one_source(const Edge& a, const Edge& b) const {
        return std::any_of(a.members.begin(),a.members.end(),[&](int i) {
            return std::any_of(b.members.begin(),b.members.end(),[&](int j) { return source(i) == source(j); });
        });
    }
    bool wanted(const Edge& e) const {
        if (given.closed || !side) return true;
        return std::any_of(e.members.begin(),e.members.end(),[&](int i) {
            const Cand& k = cand[std::size_t(i)];
            return side_of[std::size_t(i)] == side && (!k.sector || is_corner(k));
        });
    }
    void require_sharp(const Edge& e) const {
        const Cand& k = cand[std::size_t(e.members.front())];
        if (sharp && is_corner(k)) refuse("no sharp join at the corner ",k.mid,": the sides do not meet when they are extended");
    }

    void take(const std::vector<Edge>& loop, std::vector<OffsetPath>& out) const {
        const std::size_t n = loop.size();
        std::size_t start = 0;
        bool whole = true;
        for (std::size_t i = 0; i < n; ++i) if (!wanted(loop[i])) { whole = false; start = i; }
        OffsetPath run{{},whole};
        auto finish = [&] {
            if (run.pieces.empty()) return;
            if (!given.closed && side > 0) { // the level lines have the path on their left
                std::reverse(run.pieces.begin(),run.pieces.end());
                for (auto& p : run.pieces) p.s = reversed(p.s);
            }
            out.push_back(std::move(run));
            run = OffsetPath{{},whole};
        };
        for (std::size_t i = 0; i < n; ++i) {
            const Edge& e = loop[(start + i) % n];
            if (!wanted(e)) { finish(); continue; }
            require_sharp(e);
            const auto [piece,corner] = source(e.members.front());
            run.pieces.push_back({e.s,cand[std::size_t(e.members.front())].own.front(),piece,corner});
        }
        finish();
    }
};

void check_boundaries(const std::vector<std::vector<Piece>>& loops) {
    if (const auto x = meets(loops)) refuse("the path meets itself at ",*x);
    for (std::size_t i = 0; i < loops.size(); ++i) {
        int around = 0;
        for (std::size_t j = 0; j < loops.size(); ++j) if (j != i) around += surrounds(loops[j],loops[i].front().p);
        if (around != (i ? 1 : 0)) throw std::runtime_error("a hole outside the outer path, or inside another hole");
    }
}
} // namespace

std::vector<OffsetPath> offset_paths(const Paths& paths, const Ex& d, int side, bool sharp) {
    if (paths.pieces.empty() || sign(d) <= 0 || (paths.closed && !side) || (!paths.closed && paths.pieces.size() != 1))
        throw std::logic_error("offset of paths: no path, distance or side");
    if (paths.closed) check_boundaries(paths.pieces);
    return Offset(paths,d,side,sharp).build();
}

} // namespace wkern::face_exact
