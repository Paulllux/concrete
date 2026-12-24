#pragma once
// Project: many elements (editable models) in their place, and fast.
//
//   using namespace concrete;
//   Project p;
//   p.kind("culvert", Model::read(text));                    // a kind: a model with parameters
//   p.place("k1", "culvert", {{0, 0, 0}});                   // an element: kind + placement
//   p.place("k2", "culvert", {{0, 1000, 0}});
//   p.set_parameter("k2", "L", 1200);                      // own value for one element
//   p.set_kind_parameter("culvert", "B", 2200);              // all elements of the kind follow
//   p.compute();                                           // only what changed, divided over the threads
//   const Display& w = p.display(p.index("k1"));           // mesh in the element's own frame
//   auto pairs = p.clashes();                              // overlaps (exact), via the spatial index
//
// Three techniques, all three without any tolerance:
//   - Instances: elements of the same kind with the same parameters are built, named and meshed once; every
//     element is that solid with a rigid placement. A change of the kind goes to all elements.
//   - Threads (src/core/threads.h): the solids, the meshes and the pairs of clashes() are divided over the
//     threads with a fixed assignment; every result is bit for bit the same for any number of threads.
//   - Spatial index: a tree of bounding boxes over all elements. Elements whose boxes do not touch are never
//     compared; hit() tests only the elements whose box lies on the ray.
//
// Placement: world = rotation(x + translation). The translation lies on the µm grid, the rotation (about the
// origin) stays symbolic as in Solid::rotated. Elements with the same rotation (a row of culverts along an
// oblique axis) stand in their shared frame at a grid translation from each other: there their relative
// position is decided exactly, as if every element had been built in its place. Turns that carry the
// coordinate axes onto each other (quarter turns, one after the other about any of them) are exact and comparable with everything
// that stands straight.
#include "model.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace concrete {

struct Placement {
    P translation;  // mm, in the frame of the rotation (before the rotation)
    P axis{0,0,1};     // rotation axis through the origin
    double degrees=0; // 0: no rotation
};

// A placement as numbers: world = turn (x + shift). Quarter turns are exact; the axis, the angle and the shift are on their grid.
struct Rigid {
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    P shift;
    P turn(P v) const;    // a direction to world axes, ...
    P back(P v) const;    // ... and back
    P world(P x) const { return turn({x.x+shift.x,x.y+shift.y,x.z+shift.z}); }
    P local(P w) const { const P v=back(w); return {v.x-shift.x,v.y-shift.y,v.z-shift.z}; }
};
Rigid rigid(const Placement&);

// Solids in their place as an assembly in one STEP file: every part under its name, the solid of copies written once.
struct Part { std::string name; Solid solid; Placement at; };
void write_step(const std::vector<Part>&,const std::string& path,const std::string& assembly="Concrete");

class Project {
public:
    struct Setting {
        bool instances=true; // false: every element its own build (for comparison)
        bool index=true;      // false: clashes() tests all pairs of boxes (for comparison)
        double chord=0.5;    // mesh of the display, mm
    };
    enum class Verdict { loose, overlap, undecided };
    // A pair of elements whose boxes touch or overlap. free: the interiors do not overlap (touching is
    // allowed); overlap: they do; undecided: cannot be decided exactly, reason says why.
    struct Pair { int a=-1,b=-1; Verdict verdict=Verdict::undecided; std::string reason; };
    struct Hit { int element=-1,face=-1; P point; double distance=0; };
    struct Measurement {
        int elements=0,shapes=0,built=0,threads=1;
        double ms=0,ms_keys=0,ms_build=0,ms_mesh=0,ms_boxes=0,ms_index=0;
        Model::Measurement model; // sum over the built shapes (times per step, added over the threads)
        // clashes()
        long long pairs=0;   // n(n-1)/2
        long long box_checks=0;
        int candidates=0,distinct=0,exact=0,loose=0,overlap=0,undecided=0;
        double ms_collision=0;
    };

    Project();
    Project(const Project&)=delete;
    Project& operator=(const Project&)=delete;
    Project(Project&&)=default;
    Project& operator=(Project&&)=default;

    void setting(const Setting&);
    Setting setting() const;

    // Kinds. A new version of a kind holds at once for all its elements.
    void kind(const std::string& name,const Model& model);
    const Model& kind(const std::string& name) const;
    std::vector<std::string> kinds() const;
    void set_kind_parameter(const std::string& kind,const std::string& variable,double value);

    // Elements.
    void place(const std::string& element,const std::string& kind,const Placement& p={});
    void displace(const std::string& element,const Placement& p);
    void set_parameter(const std::string& element,const std::string& variable,double value);
    void remove(const std::string& element);
    int count() const;
    int index(const std::string& element) const; // -1 when unknown
    std::string name(int element) const;
    std::string kind_of(int element) const;
    Placement placement(int element) const;

    // Computes what changed. A refusal of the kernel stays with the element (error()), the rest goes on.
    void compute() const;
    std::string error(int element) const;   // "" when the element is built
    const Model& model(int element) const; // the filled-in model (shared by the instances)
    Solid solid(int element) const;    // in its own frame
    const Display& display(int element) const; // in its own frame, chord from the setting
    // The shared solid of the element: the same number = the same solid and mesh. A new number after every new
    // build (never reused), so that a cache of meshes knows what changed.
    std::uint64_t shape(int element) const;
    int num_shapes() const;
    Mass mass(int element) const; // in world axes
    Box box(int element) const;   // bounding box in world axes (certainly contains the solid)
    bool box_exact(int element) const; // exact from the recipe (on the µm grid) or rounded generously

    // Queries on the whole project.
    std::vector<Pair> collisions() const;
    Hit touch(P origin,P direction) const; // closest face along the ray (t > 0), via the mesh
    Measurement measurement() const;

    struct Inner;
private:
    std::shared_ptr<Inner> b_;
};

} // namespace concrete
