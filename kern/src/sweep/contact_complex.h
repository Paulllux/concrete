#pragma once
// The closed complex of surfaces that contains the boundary of what a moving solid sweeps (Blackmore, Leu and Wang 1997; Peternell and
// Pottmann 2005; Adsul, Machchhar and Sohoni 2014):
//   sheets  the points of a face at the moment that the face slides along itself, g = n . V = 0;
//   strips  the points of a sharp edge at the moments that V points between the tangent planes of its faces;
//   caps    the parts of the faces of the first position with g < 0 and of the last position with g > 0.
//
// Time is divided into slabs. Per slab every sheet and strip falls apart into regions, each with a boundary of arcs. An arc is made
// once and used by both its neighbors, so the complex closes by construction if every arc is used once in either direction. That is
// checked on the regions (check()), without any distance.
#include "sweep/body_motion.h"
#include "sweep/contact_body.h"
#include <map>
#include <tuple>
#include <vector>

namespace wkern::body_sweep {
// A curve s in [0, 1] shared by the regions.
struct ContactArc {
    enum Kind {
        belt,     // q(s) = (rim parameter, t): the contact point on an edge
        across,   // q(s) = (u, v) on a panel at the fixed moment `level`: the contact curve there
        edge,     // the rim itself at the fixed moment `level`, s its parameter
        path,     // the path of a vertex through a slab, s linear in t
        pole      // a side of a patch that is one point, at the moment t; no curve in space
    } kind;
    int rim=-1,side=-1,panel=-1,vertex=-1,level=-1;   // level: number of the moment, or of the slab for belt and path
    double t=0;                                        // pole
    Series<2> q;
    // across: from the face to the exact end points on the edges, in space; linear in between.
    std::array<P,2> off{};
};
// Part of an arc, walked from s0 to s1. place: for a path the parameter of its vertex on the edge of the strip; for an arc on an edge
// seen from a panel the half rim of that panel.
struct ContactLink { int arc; double s0,s1; double place=0; };
struct ContactRegion {
    enum Kind { sheet,strip,first,last } kind;
    int panel=-1,rim=-1,level=-1;                      // level: the slab of a sheet or strip
    std::vector<ContactLink> loop;                     // directed: outward normal of the envelope where h < 0
};

class ContactComplex {
public:
    ContactComplex(const ContactBody& b,const BodyMotion& m);
    const ContactBody& body;
    const BodyMotion& motion;
    std::vector<double> levels;
    std::vector<BodyMotion::Moment> moments;           // at the levels
    std::vector<ContactArc> arcs;
    std::vector<ContactRegion> regions;
    // What the caps leave of the first position (g > 0): not part of the complex, but with its caps the whole surface of the solid.
    std::vector<ContactRegion> covered;
    // Number of stretches of an arc that are not used exactly once in either direction.
    struct Check { int arcs=0,uses=0,open=0,wrong_way=0; std::string first; };
    Check check() const;
    // g on a rim (side s) with its derivatives in the rim parameter and in t; at a kink as seen from [lo, hi].
    std::array<double,3> on_rim(const Rim& r,int side,double x,const BodyMotion::Moment& m,double lo=0,double hi=1) const;
    // g on a face with its derivatives in u, v and t.
    struct OnFace { P p; double g,gu,gv,gt; };
    OnFace on_face(int face,const Span& s,Uv q,const BodyMotion::Moment& m) const;
private:
    // A node where arcs meet: (kind, a, b, c, d); see the makers in contact_complex.cpp.
    using Node=std::array<int,5>;
    struct Stop { double s; Node node; };
    struct Belt {
        std::vector<double> cut;                       // pieces of the rim without a kink
        std::vector<std::vector<double>> root;         // per level: zeros of g along the rim
        std::vector<std::vector<int>> arcs;            // per slab
    };
    struct LevelArc { int arc; Node a,b; };
    std::vector<std::vector<double>> events;           // per corner: the moments that its velocity lies in the tangent plane
    std::vector<std::array<Belt,2>> belts;             // per rim and side (smooth: side 0 only)
    std::vector<std::vector<Stop>> stops;              // per arc: ends and marks, by s
    std::vector<std::vector<std::vector<LevelArc>>> level_arcs;   // per panel and level
    std::map<std::pair<int,int>,int> edge_arc,path_arc;           // (rim, level), (vertex, slab)

    void find_events();
    void choose_levels();
    void make_belts();
    void make_level_arcs();
    void sheets();
    void strips();
    void caps();
    int slab_count() const { return int(levels.size())-1; }
    int edge_at(int rim,int level);
    int path_at(int vertex,int slab);
    struct Link { ContactLink l; Node a,b; };
    std::vector<std::vector<ContactLink>> cycles(const std::vector<Link>& links,const char* what) const;
};
}
