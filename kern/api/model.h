#pragma once
// Model: an editable 3D model as a build tree (see native/kern/docs/API.md).
//
//   using namespace concrete;
//   Model m = Model::read(text);                  // a recipe (the kernel's recipe format) with names
//   Solid s = m.solid();                          // computes what is needed
//   m.set_variable("H", 2000);                    // or m.set_parameter("manhole", "height", 2000)
//   m.push("manhole/top", 200);                     // face along its normal: becomes H += 200
//   m.remove("hole1/wall");                        // the opening gone (operation hole1 out of the tree)
//   int id = m.face("manhole/top");                 // face id in m.solid()
//
// The model IS the recipe: an ordered list of operations in the kernel's recipe format
// (proeven/kern/varianten/BEWERKINGEN.md), with public parameters and expressions ("=H-150",
// src/core/recipe_json.h). In addition every operation has a name, and operations that choose edges or faces
// refer by stable names ("manhole/front|manhole/top") instead of coordinates. At every computation those names are
// resolved on the solid of the previous step; the resolved recipe is an ordinary recipe that the runner builds
// too (recipe()).
//
// Two shapes and an operation exist only here, recipe() has them in other terms: ["wall_z", line, left, right, closed, begin, height]
// is a wall along a line of corners, `left` and `right` thick on the sides of that line; a corner [x, y, r] of a wall or a prism begins
// an arc of radius |r|, counter-clockwise when r > 0; ["mirror", "x"] reflects everything before it.
//
// Stable names: a face is named after the operation and the element that made it ("manhole/top", "hole1/wall",
// "prism1/side3"); a face of an edge or shell operation after the edge or face it arose from
// ("bevel[manhole/front|manhole/top]"); an edge after its two faces ("A|B"). A split face gets "#1", "#2" ..., a
// repeated edge "~1", "~2" .... References without a suffix take all parts.
#include "concrete.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace concrete {

struct ModelParameter {
    std::string name;   // "height", "radius", "base", "distance", ...
    std::string kind;  // "number", "point", "text", "list", "choice"
    double number=0;     // filled-in value (number)
    P point;             // filled-in value (point)
    std::string text;  // as stored: number, expression ("=H/2"), axis ("x"), JSON
};

struct ModelOperation {
    std::string name;   // "hole1"
    std::string kind;  // base, subtract, add, intersect, chamfer, fillet, draft, shell, thicken, offset,
                        // delete_faces, move_faces, offset_faces, mirror
    std::string shape;   // box, cyl, cone, sphere, torus, revolved, prism_x/y/z, wall_x/y/z ("" for another operation)
    bool active=true;   // false: ["if", condition, ...] with condition 0
    std::vector<ModelParameter> parameters;
    std::vector<std::string> references;
};

// Where a face comes from, and what a push/pull on it would change.
struct Provenance {
    std::string face;        // stable name
    std::string operation;   // name of the operation that made it ("" unknown)
    std::string element;     // "top", "wall", "side3", "[manhole/top|manhole/front]", ...
    std::string kind;       // "shape", "edge", "corner", "derived", "displaced", "unknown"
    std::string grip;       // size that push changes: "H", "hole1.radius", ... ("" = none, a direct operation)
    double value=0;         // current value of that parameter
};

class Model {
public:
    Model();
    // A case {"name", "parameters", "ops", "tree"}, a bank (first case) or a bare list of operations.
    static Model read(const std::string& json);
    // The same model with its own, empty cache (an ordinary copy shares the cache): for models that compute in
    // different threads at once (project.h).
    Model separate() const;
    std::string json() const;    // the model itself: expressions, names, references
    std::string recipe() const;  // resolved: fixed numbers and choices by coordinates (runner-ready)

    // Public parameters (variables in the expressions).
    std::vector<std::pair<std::string,double>> variables() const;
    double variable(const std::string& name) const;
    void set_variable(const std::string& name,double value);

    // The tree. Add an operation (JSON in the recipe format). For an edge or face choice the choice may be
    // empty ({"kind": "edges", "list": []}): the references determine it. Returns the (unique) name.
    std::string add(const std::string& operation,const std::string& name={},
                         const std::vector<std::string>& references={});
    // Another model as the tool of this one: "add", "subtract" or "intersect", turned about the origin and then moved (mm, in the
    // axes of this model). Plain shapes without variables become operations of this tree; anything else comes in whole, with its
    // own tree. Returns the names of the operations.
    std::vector<std::string> combine(const std::string& kind,const Model& tool,P axis={0,0,1},double degrees=0,P translation={});
    // Reflected in the plane through the origin square to an axis, 'x', 'y' or 'z'. Twice is as before. Every size stays editable;
    // where the names of faces are in use the reflection is an operation of its own, and they stay with the faces they named.
    void mirror(char axis);
    void remove_operation(const std::string& name);
    int num_operations() const;
    int index(const std::string& name) const; // -1 when unknown
    ModelOperation operation(int i) const;
    ModelOperation operation(const std::string& name) const;
    // Parameter by name ("height", "base", "base.z", "sizes.2", "profile.3", ...). A parameter that only
    // refers to a variable ("=H") changes the variable. Operation "" = variable. A wall also has a
    // "thickness", both its sides, and a "length", or "length1", "length2", ... for the straight pieces of an open one.
    void set_parameter(const std::string& operation,const std::string& parameter,double value);
    void set_parameter(const std::string& operation,const std::string& parameter,P value);
    void set_parameter(const std::string& operation,const std::string& parameter,const std::string& text);
    void set_references(const std::string& operation,const std::vector<std::string>& names);

    // The result (computes only what changed; throws Error with the operation on a refusal).
    Solid solid() const;
    Solid solid_after(const std::string& operation) const;
    const std::vector<std::string>& face_names() const; // index = face id in solid()
    const std::vector<std::string>& edge_names() const;
    int face(const std::string& name) const;  // -1 when unknown; without a suffix: the first part
    int edge(const std::string& name) const;
    Provenance provenance(const std::string& face) const;
    // Names in the solid after an operation (for references to intermediate states).
    std::vector<std::string> face_names_after(const std::string& operation) const;
    std::vector<std::string> edge_names_after(const std::string& operation) const;

    // Direct operations on the result (face names of solid()). If the face comes from an operation of the tree,
    // it becomes a change of its parameter; otherwise an operation is appended.
    void push(const std::string& face,double distance);  // along the outward normal; cylinder and sphere: radius
    void displace(const std::string& face,P translation);
    void rotate(const std::string& face,P point,P axis,double degrees);
    void remove(const std::string& face);            // with healing
    void set_radius(const std::string& face,double radius);
    // Typing a size: the parameter of provenance(face).grip gets this value, and this face moves; without a grip a push.
    void set_size(const std::string& face,double value);
    std::string message() const; // what the last operation did

    // ms_build: the exact kernel; ms_shell: conversion to the general B-rep; ms_mesh: mesh; ms_names: naming.
    struct Measurement { double ms=0; int built=0,reused=0,named=0; double ms_build=0,ms_shell=0,ms_mesh=0,ms_names=0; };
    Measurement measurement() const; // of the last computation

    // ---- Scripting: the Python module concrete (build123d names) and KernelModel in GDScript build on this.
    static Model created(const std::string& name);
    // A public parameter with default value and range: the editable sizes and handles in Godot.
    void parameter(const std::string& name,double value,double min=-1e300,double max=1e300);
    std::pair<double,double> range(const std::string& name) const;
    // Faces and edges of solid() with their geometry (index = id), for selectors like sort_by and group_by.
    struct FaceInfo {
        std::string name;
        FaceKind kind=FaceKind::plane;
        P middle,normal,point; // centroid (exact in the normal direction on a planar face), normal at point
        double area=0;
    };
    struct EdgeInfo {
        std::string name,kind; // "line", "circle" of "curve"
        P begin,end,middle;    // middle: centroid of the edge
        P center;              // of a circle
        double length=0,radius=0;
    };
    std::vector<FaceInfo> faces_info() const;
    std::vector<EdgeInfo> edges_info() const;

    struct Inner;
private:
    std::shared_ptr<Inner> b_;
    Inner& own();
};

} // namespace concrete
