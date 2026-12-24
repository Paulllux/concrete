# Concrete

**An exact, deterministic B-rep solid modeling kernel in C++17.**
It builds all 705 cases of [brep-bench](https://brepbench.org) (version 1.23, December 2026), with the same result bit for bit on
Windows and Linux.

Concrete is the 3D kernel of my own drafting software for precast concrete, and it is open (MIT), so that
others can use it and improve it.

## Why another kernel

- **Exact where it can be.** Planes, quadrics and tori meet in closed form, following Dupont, Lazard,
  Lazard and Petitjean for the quadric intersection. Every yes/no decision (is this point on that face, do
  these two faces touch, do they coincide) goes through floating-point filters with proven error bounds
  (Melquiond and Pion, Shewchuk-style orientation predicates). Only when the filter cannot decide does it
  fall back to interval and then exact arithmetic.
- **No tolerant modeling.** Many kernels absorb near-tangent and near-coincident cases with per-edge
  tolerances. Concrete decides them exactly, or refuses with a reason. Input from floating-point scripts is
  put on a grid once, and everything after that is exact.
- **Certified where it cannot be exact.** Sweeps along rigid motions, rolling-ball blends, offsets, lofts
  and free-form patches become rational B-spline faces, and their distance to the true surface is
  measured, not assumed.
- **The same bits everywhere.** The kernel uses strict IEEE arithmetic (no FMA contraction, no
  fast-math), its own deterministic elementary functions (after fdlibm), and stable ordering throughout.
  MSVC on Windows and gcc on Linux give identical results.
- **Mass properties from the faces themselves.** Volume, area, centroid and inertia come from exact
  formulas or adaptive quadrature over the trimmed faces, not from a mesh.
- **Honest failure.** An operation the kernel cannot do correctly throws with the reason. It never
  returns a body it knows to be wrong.

## Building

```
cmake -S kern -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Any C++17 compiler works: MSVC, gcc or clang. With `-DKERNEL_PYTHON=<path to python.exe>` (Python 3.12 or
later), the build also makes the Python module `concrete`. It uses the stable C API and has no other
dependencies. To get the brep-bench runner, add
`-DKERNEL_NAME=Concrete -DKERNEL_BINARY=brep-bench-concrete`.

## Using it

### C++ (`kern/api/concrete.h`)

```cpp
#include "concrete.h"
using namespace concrete;

Solid manhole = Solid::block({0,0,0},{2000,1500,1800})
              - Solid::block({150,150,150},{1700,1200,1800})
              - Solid::cylinder({-10,750,900},{1,0,0},250,170);   // base, axis, radius, height
Mass m = manhole.mass();          // volume, area (with error bound), centroid, inertia
manhole.write_step("manhole.step");
```

A body is an immutable value. Every operation returns a new body:
- primitives, sketches extruded or revolved;
- booleans, fillets and chamfers, shells and offsets;
- chamfers with their own distances or angle per edge, draft of chosen faces;
- profiles with holes along a path, extrusions up to a face;
- offsetting and deleting chosen faces;
- lofts through several sections, cutting with a plane, imprinting, filling and splitting closed volumes;
- sewing loose faces into shells and solids, offsetting open and closed paths in the plane;
- a face-by-face builder.

From a body you get its mass properties, a triangle mesh with a fixed id per face and edge, and STEP or STL
output. `drawing` gives views and sections of one or more bodies: visible and hidden lines from the exact shape, cut
faces, and which face is seen where, for a shaded view.

### Python, with build123d names

```python
from concrete import *

@parameters(L=(800, 6000), B=(800, 6000), H=(500, 5000), wall=(80, 400), floor=(80, 400))
def manhole(L=2000, B=1500, H=1800, wall=150, floor=150, r1=250, z1=900, slanted=30):
    part = Box(L, B, H, align=(Align.MIN,) * 3, label="outside")
    part -= Pos(wall, wall, floor) * Box(L - 2*wall, B - 2*wall, H, align=(Align.MIN,) * 3, label="inside")
    part -= Pos(-10, B/2, z1) * Rot(0, 90, 0) * Cylinder(r1, wall + 20, align=(Align.CENTER, Align.CENTER, Align.MIN), label="opening")
    return chamfer(part.edges("outside/top|outside/*"), slanted)   # the top edges of the box
```

- **build123d names:** the module follows build123d's names (`Box`, `Cylinder`, `Pos`, `Rot`, `fillet`,
  `chamfer`, selectors), so simple build123d scripts run on Concrete.
- **Stable names:** every face and edge gets a name (`outside/top` = top face of the body labelled `outside`).
  That name survives later changes, so a model built from parameters stays editable.
- **Examples:** in `kern/api/examples`.

### Recipes (brep-bench)

```
brep-bench-concrete <category>/<case> out.stl [out.step]
```

A recipe is the solid as a list of the kernel's operations, in JSON. The recipes for all brep-bench cases
are in `kern/tests/cases`, and in the brep-bench repository under `kernels/concrete/cases`.

## Layout

- `kern/src`: the kernel, one folder per subject: `core`, `exact` (predicates), `topology`, `csg`, `solids`, `nurbs`,
  `boolean`, `blend`, `offset`, `sweep`, `features`, `io` (STEP), `route` (recipes).
- `kern/api`: the C++ API, the editable model (`model.h`) and the Python module.
- `kern/apps`: the brep-bench runner.
- `kern/tests`: the recipes of all cases with their outcomes on Windows, and a stress test with threads.
- `algebra`: exact integer and rational arithmetic, polynomials, real algebraic numbers.
- `torus`: torus intersections.
- `frans`: semi-static floating-point filters.

The source, its messages and, since version 13, the recipe keywords and the face names are in English. Version 13 also gave
some functions of the C++ API clearer names (`section` became `intersection`, `num_faces` became `face_count`).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Good places to start are the issues labelled
`good first issue`.

## License

MIT, see [LICENSE](LICENSE). Third-party notices (fdlibm, and the inspiration from leancad) are in
[NOTICE](NOTICE).
