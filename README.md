# Concrete

A boundary-representation (B-rep) solid modeling kernel in C++17, built to be exact and fast.

- **Exact where it can be:** planes, quadrics and tori, and their intersections in closed form
  (the quadric intersection follows Dupont, Lazard, Lazard and Petitjean); sign decisions go
  through semi-static filters with proven error bounds (Melquiond and Pion), then interval
  arithmetic, then exact arithmetic.
- **Measured where it cannot be:** sweeps along rigid motions, rolling-ball blends, offsets, lofts
  and free-form patches become rational B-spline faces whose distance to the true surface is
  measured, not assumed.
- **The same bits on every platform:** strict IEEE arithmetic (no FMA contraction, no fast-math),
  its own deterministic elementary functions (`kern/src/wis.cpp`, after fdlibm), stable ordering
  everywhere. Windows (MSVC) and Linux (gcc) produce identical results, bit for bit.
- **Mass properties from the faces themselves:** volume, area, centroid and inertia by exact
  formulas or adaptive quadrature over the trimmed faces, independent of any mesh.
- **Output:** closed, oriented STL and STEP (AP214, advanced B-rep).

On [brep-bench](https://github.com/bmander/brep-bench) it builds 622 of the 624 cases as exact,
valid B-rep solids.

## Building

```
cmake -S kern -B build -DCMAKE_BUILD_TYPE=Release -DKERN_NAAM=Concrete -DKERN_BINAIR=brep-bench-concrete
cmake --build build -j
```

This builds the library with its C++ API (`kern/api/concrete.h`), the brep-bench runner
`brep-bench-concrete`, and two small test programs. Any C++17 compiler: MSVC, gcc or clang.

## Using it

From C++, through `kern/api/concrete.h`: a body is a value (`concrete::Lichaam`); primitives, sketches
extruded or revolved, booleans, fillets and chamfers, shells and offsets, sweeps and lofts are
functions on it; it gives its mass properties, a triangle mesh with a fixed id per face and edge, and
STEP or STL. An error throws `concrete::Fout` with the reason; the kernel never returns a body it
knows to be wrong.

From the command line, the brep-bench runner reads a recipe — the solid as a sequence of the kernel's operations — and writes the
solid:

```
brep-bench-concrete <category>/<case> out.stl [out.step]
```

Recipes are JSON files in `cases/<category>/<case>.json`, in the directory `cases` next to the
runner's own directory; the environment variable `WKERN_RECEPTEN` points elsewhere (a directory of
recipe files, or one JSON list of recipes). `kern/tools/brepbench.cpp` and `kern/tools/invoer.cpp`
define the format and the operations. The recipes for all brep-bench cases are in the brep-bench
repository under `kernels/concrete/cases`.

## Layout

- `kern/src` — the kernel: geometry, booleans, blends, sweeps, the NURBS shell, measurement,
  STL and STEP writers.
- `kern/api` — the C++ API.
- `kern/tools` — the brep-bench runner and its recipe reader.
- `algebra` — exact integer and rational arithmetic, polynomials, real algebraic numbers.
- `torus` — torus intersections.
- `frans` — semi-static floating-point filters.

The source and its comments are written in Dutch.

## Contributing

Improvements are welcome: open an issue or a pull request. Keep the results deterministic
(no platform math functions, no unordered iteration that decides an order, stable sorts).

## License

MIT, see [LICENSE](LICENSE). Third-party notices (fdlibm, and the inspiration from leancad) are
in [NOTICE](NOTICE).
