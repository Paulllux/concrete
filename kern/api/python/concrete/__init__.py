"""Concrete: the B-rep kernel in Python, with the names and the meaning of build123d.

A simple build123d script runs on this kernel with `from concrete import *` instead of `from build123d import *`
(algebra mode and BuildPart/BuildSketch). The result is an editable model (a build tree in the kernel's recipe
format), not a fixed solid. On top of build123d:

- stable names: `face.name`, `edge.name` ("manhole/top", "manhole/front|manhole/top"); `part.edges("manhole/top|manhole/*")`
  chooses by name (with * as wildcard) and that choice keeps choosing the same edges after every change;
- parameters: arguments with a default value, with `@parameters(H=(500, 5000))` also a range; in the model they
  become variables and expressions (`L - 2*wall` stays "=L-2*wall"), the editable sizes in Godot;
- `part.json()`: the model as a JSON build tree; `as_script(json)`: back as a script.

See native/kern/docs/API.md for what works and what does not yet.
"""
import functools as _functools
import inspect as _inspect
import json as _json
import math as _math
from enum import Enum as _Enum

from . import _concrete

Error = _concrete.Error

__all__ = [
    "Align", "Mode", "GeomType", "SortBy", "Keep", "Kind", "Side", "Select", "Vector", "Axis", "Plane", "Location", "Pos",
    "Rot", "Part", "Sketch", "Face", "LooseFace", "Shell", "Edge", "ShapeList", "Box", "Cylinder", "Cone", "Sphere", "Torus",
    "Rectangle", "Circle", "Polygon", "RegularPolygon", "Wire", "Line", "Polyline", "CenterArc", "Bezier", "extrude", "revolve", "fillet", "chamfer", "draft", "offset",
    "split", "mirror", "sweep", "loft", "BuildPart", "BuildSketch", "BuildLine", "Locations", "export_step",
    "export_stl", "parameters", "Dimension", "operation", "as_script", "Error", "sqrt", "sin", "cos", "tan", "MM",
]


# ------------------------------------------------------------------ enumerations (like build123d)
class Align(_Enum):
    MIN = "min"
    CENTER = "center"
    MAX = "max"
    NONE = None


class Mode(_Enum):
    ADD = "add"
    SUBTRACT = "subtract"
    INTERSECT = "intersect"
    REPLACE = "replace"
    PRIVATE = "private"


class GeomType(_Enum):
    PLANE = "plane"
    CYLINDER = "cylinder"
    CONE = "cone"
    SPHERE = "sphere"
    TORUS = "torus"
    BSPLINE = "bspline"
    LINE = "line"
    CIRCLE = "circle"
    OTHER = "curve"


class SortBy(_Enum):
    LENGTH = 1
    RADIUS = 2
    AREA = 3
    VOLUME = 4
    DISTANCE = 5


class Keep(_Enum):
    TOP = 1
    BOTTOM = 2
    BOTH = 3


class Kind(_Enum):
    ARC = 1
    INTERSECTION = 2
    TANGENT = 3


class Side(_Enum):
    LEFT = 0
    RIGHT = 1
    BOTH = 2


class Select(_Enum):
    ALL = 1
    LAST = 2


MM = 1.0


# ------------------------------------------------------------------ sizes: number or expression in the
#   parameters
class Dimension:
    """A number that remembers how it follows from the parameters: `L - 2*wall` has value 1700 and text "L-2*wall".
    Arithmetic and comparisons use the value; the recipe gets the expression."""

    __slots__ = ("w", "t", "p", "vars")

    def __init__(self, w, t=None, p=9, vars=None):
        self.w = float(w)
        self.t = t
        self.p = p
        self.vars = vars or {}

    def text(self):
        return self.t if self.t is not None else _number(self.w)

    def _prec(self):
        if self.t is not None:
            return self.p
        return 3 if self.w < 0 else 9

    def __float__(self):
        return self.w

    def __int__(self):
        return int(self.w)

    def __index__(self):
        return int(self.w)

    def __round__(self, n=None):
        return round(self.w, n)

    def __format__(self, spec):
        return format(self.w, spec)

    def __repr__(self):
        return f"Dimension({self.w:g}, {self.t!r})" if self.t else _number(self.w)

    def __hash__(self):
        return hash(self.w)

    def __eq__(self, o):
        return self.w == float(o)

    def __lt__(self, o):
        return self.w < float(o)

    def __le__(self, o):
        return self.w <= float(o)

    def __gt__(self, o):
        return self.w > float(o)

    def __ge__(self, o):
        return self.w >= float(o)

    def __bool__(self):
        return self.w != 0

    def __add__(self, o):
        return _bin(self, o, "+", 1, lambda a, b: a + b)

    def __radd__(self, o):
        return _bin(o, self, "+", 1, lambda a, b: a + b)

    def __sub__(self, o):
        return _bin(self, o, "-", 1, lambda a, b: a - b)

    def __rsub__(self, o):
        return _bin(o, self, "-", 1, lambda a, b: a - b)

    def __mul__(self, o):
        return _bin(self, o, "*", 2, lambda a, b: a * b)

    def __rmul__(self, o):
        return _bin(o, self, "*", 2, lambda a, b: a * b)

    def __truediv__(self, o):
        return _bin(self, o, "/", 2, lambda a, b: a / b)

    def __rtruediv__(self, o):
        return _bin(o, self, "/", 2, lambda a, b: a / b)

    def __pow__(self, o):
        return _bin(self, o, "**", 4, lambda a, b: a ** b)

    def __neg__(self):
        if self.t is None:
            return Dimension(-self.w)
        t = self.t if self.p >= 3 else f"({self.t})"
        return Dimension(-self.w, "-" + t, 3, self.vars)

    def __pos__(self):
        return self

    def __abs__(self):
        return _function("abs", abs, self)


def _size(x):
    if isinstance(x, Dimension):
        return x
    return Dimension(float(x))


def _bin(a, b, op, p, f):
    a, b = _size(a), _size(b)
    w = f(a.w, b.w)
    if a.t is None and b.t is None:
        return Dimension(w)
    # Leave out neutral numbers: L + 0, 1 * L, L / 1.
    if b.t is None and ((op in "+-" and b.w == 0) or (op in "*/" and b.w == 1)):
        return a
    if a.t is None and ((op == "+" and a.w == 0) or (op == "*" and a.w == 1)):
        return b
    if a.t is None and op == "-" and a.w == 0:
        return -b
    if op == "*" and ((a.t is None and a.w == 0) or (b.t is None and b.w == 0)):
        return Dimension(0.0)
    ta, tb = a.text(), b.text()
    if a._prec() < p:
        ta = f"({ta})"
    if b._prec() < p or (b._prec() == p and op in ("-", "/", "**")):
        tb = f"({tb})"
    return Dimension(w, f"{ta}{op}{tb}", p, {**a.vars, **b.vars})


def _function(name, f, x):
    x = _size(x)
    if x.t is None:
        return Dimension(f(x.w))
    return Dimension(f(x.w), f"{name}({x.t})", 9, x.vars)


def sqrt(x):
    return _function("sqrt", _math.sqrt, x)


def sin(x):
    return _function("sin", _math.sin, x)


def cos(x):
    return _function("cos", _math.cos, x)


def tan(x):
    return _function("tan", _math.tan, x)


def _number(x):
    x = float(x)
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return repr(x)


def _j(x):
    """Value for the recipe: number or "=expression"."""
    if isinstance(x, Dimension) and x.t is not None:
        return "=" + x.t
    x = float(x)
    return int(x) if x == int(x) and abs(x) < 1e15 else x


def _vars(*values):
    v = {}
    for x in values:
        if isinstance(x, Dimension):
            v.update(x.vars)
        elif isinstance(x, (list, tuple)):
            v.update(_vars(*x))
    return v


# ------------------------------------------------------------------ geometry
class Vector:
    __slots__ = ("X", "Y", "Z")

    def __init__(self, x=0.0, y=0.0, z=0.0):
        if isinstance(x, (Vector, tuple, list)):
            x, y, z = (list(x) + [0, 0, 0])[:3] if not isinstance(x, Vector) else (x.X, x.Y, x.Z)
        self.X, self.Y, self.Z = x, y, z

    def __iter__(self):
        return iter((self.X, self.Y, self.Z))

    def __getitem__(self, i):
        return (self.X, self.Y, self.Z)[i]

    def __add__(self, o):
        o = Vector(o)
        return Vector(self.X + o.X, self.Y + o.Y, self.Z + o.Z)

    def __sub__(self, o):
        o = Vector(o)
        return Vector(self.X - o.X, self.Y - o.Y, self.Z - o.Z)

    def __mul__(self, k):
        return Vector(self.X * k, self.Y * k, self.Z * k)

    __rmul__ = __mul__

    def __neg__(self):
        return Vector(-self.X, -self.Y, -self.Z)

    def dot(self, o):
        o = Vector(o)
        return float(self.X) * float(o.X) + float(self.Y) * float(o.Y) + float(self.Z) * float(o.Z)

    def cross(self, o):
        o = Vector(o)
        a, b = [float(v) for v in self], [float(v) for v in o]
        return Vector(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    @property
    def length(self):
        return _math.sqrt(self.dot(self))

    def normalized(self):
        l = self.length
        return Vector(float(self.X) / l, float(self.Y) / l, float(self.Z) / l)

    def __repr__(self):
        return f"Vector({float(self.X):g}, {float(self.Y):g}, {float(self.Z):g})"


class Axis:
    def __init__(self, origin=(0, 0, 0), direction=(0, 0, 1)):
        self.position = Vector(origin)
        self.direction = Vector(direction).normalized()

    def __repr__(self):
        return f"Axis({tuple(self.position)}, {tuple(self.direction)})"


Axis.X = Axis((0, 0, 0), (1, 0, 0))
Axis.Y = Axis((0, 0, 0), (0, 1, 0))
Axis.Z = Axis((0, 0, 0), (0, 0, 1))


def _angle_snap(degrees):
    a = _math.radians(float(degrees))
    c, s = _math.cos(a), _math.sin(a)
    for v in ("c", "s"):
        x = c if v == "c" else s
        if abs(x) < 1e-15:
            x = 0.0
        elif abs(abs(x) - 1) < 1e-15:
            x = 1.0 if x > 0 else -1.0
        if v == "c":
            c = x
        else:
            s = x
    return c, s


def _mat_mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


class Location:
    """Placement: rotation (matrix) and translation (sizes, may be expressions). Location * shape places it."""

    def __init__(self, position=(0, 0, 0), rotation=(0, 0, 0)):
        if isinstance(position, Location):
            self.r, self.t = position.r, position.t
            return
        if isinstance(position, Plane):
            p = position
            self.r = [[p.x_dir[i], p.z_dir.cross(p.x_dir)[i], p.z_dir[i]] for i in range(3)]
            self.t = tuple(p.origin)
            return
        rx, ry, rz = (list(rotation) + [0, 0, 0])[:3]
        m = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        for as_, g in ((0, rx), (1, ry), (2, rz)):  # intrinsic XYZ, like build123d: R = Rx Ry Rz
            c, s = _angle_snap(g)
            if as_ == 0:
                d = [[1, 0, 0], [0, c, -s], [0, s, c]]
            elif as_ == 1:
                d = [[c, 0, s], [0, 1, 0], [-s, 0, c]]
            else:
                d = [[c, -s, 0], [s, c, 0], [0, 0, 1]]
            m = _mat_mul(m, d)
        self.r = m
        p = list(position) + [0, 0, 0]
        self.t = (p[0], p[1], p[2])

    def rotate(self, v):
        return tuple(_sum3(self.r[i], v) for i in range(3))

    def __mul__(self, o):
        if isinstance(o, Location):
            n = Location()
            n.r = _mat_mul(self.r, o.r)
            d = self.rotate(o.t)
            n.t = tuple(_plus(d[i], self.t[i]) for i in range(3))
            return n
        if isinstance(o, (Part, Sketch)):
            return o._placed(self)
        if isinstance(o, (list, tuple)):
            return [self * x for x in o]
        raise TypeError("Location * " + type(o).__name__)

    @property
    def position(self):
        return Vector(*[float(x) for x in self.t])

    def __repr__(self):
        return f"Location({tuple(float(x) for x in self.t)})"


def _plus(a, b):
    if isinstance(a, Dimension) or isinstance(b, Dimension):
        return _size(a) + b
    return a + b


def _sum3(row, v):
    out = 0.0
    for k, x in zip(row, v):
        if k == 0:
            continue
        term = x if k == 1 else (-x if k == -1 else k * x)
        out = _plus(out, term) if not (isinstance(out, float) and out == 0.0) else term
    return out


def Pos(x=0, y=0, z=0):
    if isinstance(x, (tuple, list, Vector)):
        x, y, z = (list(x) + [0, 0, 0])[:3]
    return Location((x, y, z))


def Rot(x=0, y=0, z=0):
    if isinstance(x, (tuple, list)):
        x, y, z = (list(x) + [0, 0, 0])[:3]
    return Location((0, 0, 0), (x, y, z))


class Plane:
    def __init__(self, origin=(0, 0, 0), x_dir=(1, 0, 0), z_dir=(0, 0, 1)):
        self.origin = tuple(origin)
        self.x_dir = Vector(x_dir).normalized()
        self.z_dir = Vector(z_dir).normalized()

    def offset(self, d):
        o = Vector(self.origin) + self.z_dir * float(d)
        return Plane(tuple(o), self.x_dir, self.z_dir)

    @property
    def location(self):
        return Location(self)

    def __mul__(self, o):
        return Location(self) * o


Plane.XY = Plane((0, 0, 0), (1, 0, 0), (0, 0, 1))
Plane.XZ = Plane((0, 0, 0), (1, 0, 0), (0, -1, 0))
Plane.YZ = Plane((0, 0, 0), (0, 1, 0), (1, 0, 0))


def _axis_letter(u):
    for k, l in enumerate("xyz"):
        e = [0, 0, 0]
        e[k] = 1
        if [float(x) for x in u] == e:
            return l, 1
        e[k] = -1
        if [float(x) for x in u] == e:
            return l, -1
    return None, 0


def _as_angle(r):
    """Axis and angle (degrees) of a rotation matrix (for ["rotate", ...])."""
    tr = r[0][0] + r[1][1] + r[2][2]
    c = max(-1.0, min(1.0, (tr - 1) / 2))
    a = _math.acos(c)
    v = Vector(r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1])
    if v.length < 1e-12:
        if c > 0:
            return (0, 0, 1), 0.0
        x = _math.sqrt(max(0.0, (r[0][0] + 1) / 2))
        y = _math.copysign(_math.sqrt(max(0.0, (r[1][1] + 1) / 2)), r[0][1] if x else 1)
        z = _math.copysign(_math.sqrt(max(0.0, (r[2][2] + 1) / 2)), r[0][2] if x else r[1][2])
        return tuple(Vector(x, y, z).normalized()), 180.0
    return tuple(v.normalized()), _math.degrees(a)


# ------------------------------------------------------------------ shapes (one operation of the build tree)
def _align(align, sizes, rounding=False):
    """Position of the local box [min, min + sizes] per axis, like align in build123d."""
    if isinstance(align, Align) or align is None:
        align = (align, align, align)
    out = []
    for a, m in zip(align, sizes):
        if a == Align.MIN:
            out.append(0.0)
        elif a == Align.MAX:
            out.append(-_size(m) if isinstance(m, Dimension) else -m)
        elif a == Align.NONE or a is None:
            out.append(None)
        else:
            out.append(-_size(m) / 2 if isinstance(m, Dimension) else -m / 2)
    return out


def _middle(align, i, r):
    """Center along axis i of a round shape with radius r, like align in build123d."""
    a = align[i] if isinstance(align, (tuple, list)) else align
    if a == Align.MIN:
        return r
    if a == Align.MAX:
        return -_size(r) if isinstance(r, Dimension) else -r
    return 0.0


class _Shape:
    def __init__(self, kind, sizes, align, loc=None):
        self.kind = kind          # box, cyl, cone, sphere, torus, prism, revolved
        self.sizes = sizes          # dict
        self.align = align
        self.loc = loc or Location()

    def json(self):
        """The shape in the recipe format, placed with loc."""
        r, t = self.loc.r, self.loc.t
        m = self.sizes
        if self.kind == "box":
            L, B, H = m["L"], m["B"], m["H"]
            lo = _align(self.align, (L, B, H))
            lo = [0.0 if x is None else x for x in lo]
            perm = all(sorted(abs(x) for x in row) == [0, 0, 1] for row in r)
            if perm:
                angle, sizes = [], []
                for i in range(3):
                    j = [abs(x) for x in r[i]].index(1)
                    s = r[i][j]
                    size = (L, B, H)[j]
                    angle.append(_plus(t[i], lo[j]) if s > 0 else _plus(t[i], -(_size(lo[j]) + size)))
                    sizes.append(size)
                return ["box", [_j(x) for x in angle], [_j(x) for x in sizes]]
            return self._rotate(["box", [_j(x) for x in lo], [_j(L), _j(B), _j(H)]])
        if self.kind in ("cyl", "cone"):
            R0, H = m["r0"], m["H"]
            R1 = m.get("r1", R0)
            Rm = R0 if float(R0) >= float(R1) else R1
            cx, cy = _middle(self.align, 0, Rm), _middle(self.align, 1, Rm)
            bz = _align(self.align, (0, 0, H))[2]
            bz = 0.0 if bz is None else bz
            u = tuple(_sum3(r[i], (0, 0, 1)) for i in range(3))
            base = tuple(_plus(_sum3(r[i], (cx, cy, bz)), t[i]) for i in range(3))
            letter, sign = _axis_letter(u)
            if letter and sign < 0:  # along -axis: same shape from the other end along +axis
                k = "xyz".index(letter)
                base = tuple(_plus(base[i], -_size(H)) if i == k else base[i] for i in range(3))
                R0, R1 = R1, R0
            as_ = letter if letter else [float(x) for x in u]
            if self.kind == "cyl":
                return ["cyl", [_j(x) for x in base], _j(R0), _j(H), as_]
            return ["cone", [_j(x) for x in base], _j(R0), _j(R1), _j(H), as_]
        if self.kind == "sphere":
            R = m["r"]
            c = [_middle(self.align, i, R) for i in range(3)]
            return ["sphere", [_j(_plus(_sum3(r[i], c), t[i])) for i in range(3)], _j(R)]
        if self.kind == "torus":
            if abs(r[2][2]) == 1:  # the axis stays z: the torus is symmetric about z
                return ["torus", [_j(x) for x in t], _j(m["R"]), _j(m["r"]), 0, 360]
            return self._rotate(["torus", [0, 0, 0], _j(m["R"]), _j(m["r"]), 0, 360])
        if self.kind == "prism":
            # profile in (u, v) of a plane perpendicular to axis k, from begin to begin + length
            k, prof, begin, length = m["axis"], m["profile"], m["begin"], m["length"]
            return ["prism_" + "xyz"[k], [[_j(a), _j(b)] for a, b in prof], _j(begin), _j(length)]
        if self.kind == "revolved":
            return ["revolved", [[_j(a), _j(b)] for a, b in m["profile"]], [_j(x) for x in t]]
        raise Error("unknown shape " + self.kind)

    def _rotate(self, shape):
        as_, g = _as_angle(self.loc.r)
        return ["rotate", shape, list(as_), g, [0, 0, 0], [_j(x) for x in self.loc.t]]

    def vars(self):
        v = _vars(*self.sizes.values(), *self.loc.t)
        if self.kind in ("prism", "revolved"):
            v.update(_vars(*[x for p in self.sizes["profile"] for x in p]))
        return v


# ------------------------------------------------------------------ the model
_current_name = ["model"]


def _new_model(name=None):
    return _concrete.read(_json.dumps({"name": name or _current_name[-1], "ops": []}))


class Part:
    """A solid as a build tree. A single shape (Box(...)) is still one operation that can be placed; once combined
    (+, -, &) or finished (fillet, chamfer, ...) it becomes a model with more operations."""

    def __init__(self, shape=None, label="", _h=None):
        self._shape = shape
        self._h = _h
        self.label = label

    # -- the model
    def _model(self):
        if self._h is None:
            if self._shape is None:
                raise Error("empty solid")
            h = _new_model()
            _add(h, ["base", self._shape.json()], self.label, [], self._shape.vars())
            self._h = h
        return self._h

    def _r(self, method, *args):
        return _json.loads(_concrete.call(self._model(), method, _json.dumps(list(args), ensure_ascii=False)))

    def _with(self, op, name="", references=(), vars=None):
        h = _concrete.copy(self._model())
        _add(h, op, name, list(references), vars or {})
        return Part(_h=h, label=self.label)

    # -- placing
    def _placed(self, loc):
        if self._shape is not None and self._h is None:
            v = _Shape(self._shape.kind, self._shape.sizes, self._shape.align, loc * self._shape.loc)
            return Part(v, self.label)
        return _translate_model(self, loc)

    def moved(self, loc):
        return loc * self

    def locate(self, loc):
        return loc * self

    # -- combining
    def _together(self, other, kind):
        if isinstance(other, (list, tuple)):
            out = self
            for a in other:
                out = out._together(a, kind)
            return out
        if self._h is None and self._shape is None:  # Part() + shape
            if kind == "subtract":
                raise Error("empty solid minus a shape")
            return other
        if other._shape is None or other._h is not None:
            if kind in ("add", "intersect") and self._shape is not None and self._h is None:
                return other._together(self, kind)
            raise Error("combining with a composite solid: not in the build tree yet (add the shapes "
                       "one by one)")
        return self._with([kind, other._shape.json()], other.label, (), other._shape.vars())

    def __add__(self, o):
        return self._together(o, "add")

    def __sub__(self, o):
        return self._together(o, "subtract")

    def __and__(self, o):
        return self._together(o, "intersect")

    def __radd__(self, o):
        if o == 0:
            return self
        return NotImplemented

    def fuse(self, *o):
        return self._together(list(o), "add")

    def cut(self, *o):
        return self._together(list(o), "subtract")

    def intersect(self, *o):
        return self._together(list(o), "intersect")

    # -- queries (build123d)
    def faces(self, select=None):
        if isinstance(select, str):
            out = ShapeList(f for f in self.faces() if _past(select, f.name))
            out._pattern = [select]
            return out
        return ShapeList(Face(self, d) for d in self._r("faces"))

    def edges(self, *names):
        if names and isinstance(names[0], str):
            out = ShapeList(e for e in self.edges() if any(_past_edge(n, e.name) for n in names))
            out._pattern = list(names)
            return out
        return ShapeList(Edge(self, d) for d in self._r("edges"))

    def vertices(self):
        points = {}
        for e in self.edges():
            for p in (e.start_point(), e.end_point()):
                points[tuple(round(float(x), 9) for x in p)] = p
        return ShapeList(points[k] for k in sorted(points))

    @property
    def volume(self):
        return self._r("mass")["volume"]

    @property
    def area(self):
        return self._r("mass")["area"]

    def center(self):
        return Vector(*self._r("mass")["centroid"])

    def bounding_box(self):
        pts = [p for e in self.edges() for p in (e.start_point(), e.end_point(), e.center())]
        lo = Vector(*[min(float(p[i]) for p in pts) for i in range(3)])
        hi = Vector(*[max(float(p[i]) for p in pts) for i in range(3)])
        return _Box(lo, hi)

    def is_valid(self):
        self._r("solid")
        return True

    # -- on top of build123d
    def json(self):
        return self._r("json")

    def recipe(self):
        return self._r("recipe")

    @property
    def face_names(self):
        return self._r("face_names")

    @property
    def edge_names(self):
        return self._r("edge_names")

    @property
    def variables(self):
        return {n: w for n, w, lo, hi in self._r("variables")}

    def set(self, **values):
        """New values for parameters (variables): the model recomputes from what changed."""
        h = _concrete.copy(self._model())
        for n, w in values.items():
            _concrete.call(h, "set_variable", _json.dumps([n, float(w)]))
        return Part(_h=h, label=self.label)

    def edit(self, method, *args):
        """Direct operation on a face name: push, displace, rotate, remove, set_radius, set_size."""
        h = _concrete.copy(self._model())
        args = [list(map(float, a)) if isinstance(a, (tuple, list, Vector)) else
                (float(a) if isinstance(a, (int, float, Dimension)) else a) for a in args]
        _concrete.call(h, method, _json.dumps(args, ensure_ascii=False))
        p = Part(_h=h, label=self.label)
        p._r("solid")
        return p

    def provenance(self, face):
        return self._r("provenance", face)

    def measurement(self):
        return self._r("measurement")

    def __repr__(self):
        return f"Part({self.label or ''})"


class _Box:
    def __init__(self, lo, hi):
        self.min, self.max = lo, hi
        self.size = hi - lo

    def center(self):
        return (self.min + self.max) * 0.5


def _add(h, op, name, references, vars):
    """An operation at the end of the model, with the parameters it uses."""
    known = {n for n, *_ in _json.loads(_concrete.call(h, "variables", "[]"))}
    for n, (w, lo, hi) in vars.items():
        if n not in known:
            _concrete.call(h, "parameter", _json.dumps([n, w, lo, hi]))
    _concrete.call(h, "add", _json.dumps([_json.dumps(op), name or "", list(references)], ensure_ascii=False))


def _translate_model(part, loc):
    """Translate a composite solid: every shape in the tree moves along (rotating: not yet)."""
    if loc.r != [[1, 0, 0], [0, 1, 0], [0, 0, 1]]:
        raise Error("rotating a composite solid: not in the build tree yet (rotate the shapes)")
    model = _json.loads(part.json())
    t = loc.t

    def shift(v):
        s = v[0]
        if s == "rotate":
            v[5] = [_j(_plus(_read_size(v[5][i]), t[i])) for i in range(3)]
        elif s in ("box", "cyl", "cone", "sphere", "torus"):
            v[1] = [_j(_plus(_read_size(v[1][i]), t[i])) for i in range(3)]
        elif s == "revolved":
            v[2] = [_j(_plus(_read_size(v[2][i]), t[i])) for i in range(3)]
        else:
            raise Error("translating " + s + ": not yet")

    for op in model["ops"]:
        if op[0] in ("base", "add", "subtract", "intersect"):
            shift(op[1])
        elif op[0] not in ("chamfer", "fillet", "shell", "offset", "thicken"):
            raise Error("translating after " + op[0] + ": not yet")
    vars = _vars(*t)
    h = _concrete.read(_json.dumps(model))
    for n, (w, lo, hi) in vars.items():
        _concrete.call(h, "parameter", _json.dumps([n, w, lo, hi]))
    return Part(_h=h, label=part.label)


def _read_size(x):
    if isinstance(x, str) and x.startswith("="):
        return Dimension(0.0, x[1:].strip(), 1)
    return x


# ------------------------------------------------------------------ build123d shapes
def _place_in_builder(p, rotation, mode):
    if rotation and any(float(a) for a in rotation):
        p = Rot(*rotation) * p
    return _builder_add(p, mode)


def Box(length, width, height, rotation=(0, 0, 0), align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    p = Part(_Shape("box", {"L": length, "B": width, "H": height}, align), label)
    return _place_in_builder(p, rotation, mode)


def Cylinder(radius, height, arc_size=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    if float(arc_size) != 360:
        raise Error("Cylinder with arc_size: not yet")
    p = Part(_Shape("cyl", {"r0": radius, "H": height}, align), label)
    return _place_in_builder(p, rotation, mode)


def Cone(bottom_radius, top_radius, height, arc_size=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3,
         mode=Mode.ADD, label=""):
    if float(arc_size) != 360:
        raise Error("Cone with arc_size: not yet")
    if float(bottom_radius) == float(top_radius):
        return Cylinder(bottom_radius, height, 360, rotation, align, mode, label)
    p = Part(_Shape("cone", {"r0": bottom_radius, "r1": top_radius, "H": height}, align), label)
    return _place_in_builder(p, rotation, mode)


def Sphere(radius, arc_size1=-90, arc_size2=90, arc_size3=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3,
           mode=Mode.ADD, label=""):
    if (float(arc_size1), float(arc_size2), float(arc_size3)) != (-90, 90, 360):
        raise Error("Sphere with arc_size: not yet")
    p = Part(_Shape("sphere", {"r": radius}, align), label)
    return _place_in_builder(p, rotation, mode)


def Torus(major_radius, minor_radius, minor_start_angle=0, minor_end_angle=360, major_angle=360, rotation=(0, 0, 0),
          align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    if (float(minor_start_angle), float(minor_end_angle), float(major_angle)) != (0, 360, 360):
        raise Error("Torus with angles: not yet")
    p = Part(_Shape("torus", {"R": major_radius, "r": minor_radius}, align), label)
    return _place_in_builder(p, rotation, mode)


# ------------------------------------------------------------------ paths in a plane
def _on_paths(method, *args):
    return _json.loads(_concrete.solid(method, _json.dumps(args)))


class Wire:
    """Curves that follow each other: Wire([Line(a, b), CenterArc(...)])."""

    def __init__(self, edges=()):
        self.curves = [c for e in edges for c in e.curves]  # [{"g": degree, "k": knots, "p": poles, "w": weights}, ...]
        self.deviation = 0.0

    @staticmethod
    def _of(curves, deviation=0.0):
        w = Wire()
        w.curves, w.deviation = curves, deviation
        return w

    def edges(self):
        return ShapeList(Wire._of([c]) for c in self.curves)

    @property
    def length(self):
        return _on_paths("length", self.curves)

    @property
    def is_closed(self):
        return _math.dist(self.curves[0]["p"][0], self.curves[-1]["p"][-1]) < 1e-9

    def start_point(self):
        return Vector(*self.curves[0]["p"][0])

    def end_point(self):
        return Vector(*self.curves[-1]["p"][-1])

    def offset_2d(self, distance, kind=Kind.ARC, side=Side.BOTH, normal=(0, 0, 1), tolerance=1e-3):
        """The wires at this distance: none, one or more. A closed wire goes outward, with a negative distance inward. An open one
        goes all round, or runs beside itself on the left or right (seen against `normal`; build123d: closed=False).
        Lines and arcs are exact. A free curve becomes arcs within `tolerance`; `deviation` of a result says how far it may be off."""
        if kind == Kind.TANGENT:
            raise Error("offset_2d with Kind.TANGENT: not yet")
        r = _on_paths("offset_2d", self.curves, float(distance), "arc" if kind == Kind.ARC else "intersection",
                      side.name.lower(), _floats(normal), float(tolerance))
        return ShapeList(Wire._of(p, r["deviation"]) for p in r["paths"])

    def __repr__(self):
        return f"Wire({len(self.curves)} edges, length {self.length:g}{', closed' if self.is_closed else ''})"


def _floats(p):
    return [float(x) for x in Vector(p)]


def _curve(poles, degree, weights=None):
    k = [0.0] * (degree + 1) + [1.0] * (degree + 1)
    return {"g": degree, "k": k, "p": [_floats(p) for p in poles], "w": weights or [1.0] * len(poles)}


def Line(start, end):
    return Wire._of([_curve([start, end], 1)])


def Polyline(*pts, close=False):
    if len(pts) == 1:
        pts = pts[0]
    pts = list(pts) + ([pts[0]] if close else [])
    return Wire._of([_curve([a, b], 1) for a, b in zip(pts, pts[1:])])


def CenterArc(center, radius, start_angle, arc_size):
    """In the plane z = constant, counterclockwise for a positive arc_size (degrees)."""
    c, a, r = _floats(center), _angle_snap(start_angle), float(radius)
    begin = [c[0] + r * a[0], c[1] + r * a[1], c[2]]
    return Wire._of(_on_paths("arc", c, [0, 0, 1 if arc_size > 0 else -1], begin, abs(float(arc_size))))


def Bezier(*cntl_pnts, weights=None):
    return Wire._of([_curve(cntl_pnts, len(cntl_pnts) - 1, weights and [float(w) for w in weights])])


# ------------------------------------------------------------------ sketches and extrude/revolve
class Sketch:
    """A planar sketch: pieces (rectangle, circle, polygon) with + and -, on a plane (Plane, Pos, Rot)."""

    def __init__(self, pieces=(), loc=None):
        self.pieces = list(pieces)  # (sign, kind, sizes, local 2D position: Location)
        self.loc = loc or Location()

    def _placed(self, loc):
        return Sketch([(t, s, m, loc * l) for t, s, m, l in self.pieces], self.loc)

    def __add__(self, o):
        return Sketch(self.pieces + o.pieces)

    def __sub__(self, o):
        return Sketch(self.pieces + [(-t, s, m, l) for t, s, m, l in o.pieces])

    def moved(self, loc):
        return loc * self


def Rectangle(width, height, rotation=0, align=(Align.CENTER, Align.CENTER), mode=Mode.ADD):
    s = Sketch([(1, "rectangle", {"b": width, "h": height, "align": align}, Rot(0, 0, rotation))])
    return _builder_add(s, mode)


def Circle(radius, align=(Align.CENTER, Align.CENTER), mode=Mode.ADD):
    s = Sketch([(1, "circle", {"r": radius, "align": align}, Location())])
    return _builder_add(s, mode)


def Polygon(*pts, rotation=0, align=None, mode=Mode.ADD):
    if len(pts) == 1 and isinstance(pts[0], (list, tuple)) and isinstance(pts[0][0], (list, tuple)):
        pts = pts[0]
    s = Sketch([(1, "polygon", {"points": [tuple(p) for p in pts], "align": align}, Rot(0, 0, rotation))])
    return _builder_add(s, mode)


def RegularPolygon(radius, side_count, major_radius=True, rotation=0, align=None, mode=Mode.ADD):
    r = radius if major_radius else radius / _math.cos(_math.pi / side_count)
    pts = [(r * _math.cos(2 * _math.pi * i / side_count), r * _math.sin(2 * _math.pi * i / side_count))
           for i in range(side_count)]
    return Polygon(*pts, rotation=rotation, align=align, mode=mode)


def _piece_shape(kind, m, loc, amount):
    """A sketch piece extruded along z from its place (before the placement of the sketch)."""
    if kind == "rectangle":
        al = m["align"]
        return _Shape("box", {"L": m["b"], "B": m["h"], "H": amount}, (al[0], al[1], Align.MIN), loc)
    if kind == "circle":
        al = m["align"]
        return _Shape("cyl", {"r0": m["r"], "H": amount}, (al[0], al[1], Align.MIN), loc)
    if kind == "polygon":
        return ("polygon", m["points"], loc, amount)
    raise Error("sketch piece " + kind)


def extrude(to_extrude=None, amount=None, dir=None, until=None, target=None, both=False, taper=0.0, clean=True,
            mode=Mode.ADD):
    """Extrusion of a sketch perpendicular to its plane (extrude(A - B) = extrude(A) - extrude(B))."""
    if to_extrude is None:
        to_extrude = _builder_sketch()
    if until is not None or target is not None or float(taper) != 0 or dir is not None:
        raise Error("extrude with until, target, taper or dir: not yet")
    if amount is None:
        raise Error("extrude: amount missing")
    length = 2 * _size(amount) if both else amount
    part = None
    for sign, kind, m, loc in to_extrude.pieces:
        if both:
            loc = loc * Pos(0, 0, -_size(amount))
        v = _piece_shape(kind, m, loc, length)
        if isinstance(v, tuple):
            v = _prism(*v)
        p = Part(v)
        if part is None:
            if sign < 0:
                raise Error("extrude: sketch begins with a cutout")
            part = p
        else:
            part = part + p if sign > 0 else part - p
    if part is None:
        raise Error("extrude: empty sketch")
    return _builder_add(part, mode)


def _prism(_s, points, loc, amount):
    # Polygon in the local xy plane of loc; the normal of loc must be an axis.
    u = [_sum3(loc.r[i], (1, 0, 0)) for i in range(3)]
    v = [_sum3(loc.r[i], (0, 1, 0)) for i in range(3)]
    n = [_sum3(loc.r[i], (0, 0, 1)) for i in range(3)]
    letter, sign = _axis_letter(n)
    if not letter:
        raise Error("extrude of a polygon oblique to the axes: not yet")
    k = "xyz".index(letter)
    if letter != "y":
        raise Error("extrude of a polygon along " + letter + ": without an edge operation the exact kernel only knows "
                   "prism_y (sketch on Plane.XZ); along x and z not yet")
    other = [i for i in range(3) if i != k]
    world = []
    for x, y in points:
        p = [_plus(_plus(_size(u[i]) * x if u[i] else 0.0, _size(v[i]) * y if v[i] else 0.0), loc.t[i])
             for i in range(3)]
        world.append(p)
    prof = [(w[other[0]], w[other[1]]) for w in world]
    begin = world[0][k]
    if sign < 0:
        begin = _plus(begin, -_size(amount))
    return _Shape("prism", {"axis": k, "profile": prof, "begin": begin, "length": amount}, None)


def revolve(profiles=None, axis=Axis.Z, revolution_arc=360.0, clean=True, mode=Mode.ADD):
    """Revolution of a polygon in the XZ plane about the z axis (full revolution)."""
    if profiles is None:
        profiles = _builder_sketch()
    if float(revolution_arc) != 360 or tuple(axis.direction) != (0, 0, 1) or tuple(axis.position) != (0, 0, 0):
        raise Error("revolve: only a full revolution about Axis.Z")
    pieces = profiles.pieces
    if len(pieces) != 1 or pieces[0][1] != "polygon" or pieces[0][0] < 0:
        raise Error("revolve: one polygon as profile")
    _t, _s, m, loc = pieces[0]
    prof = []
    for x, y in m["points"]:
        p = [_plus(_plus(_size(loc.r[i][0]) * x if loc.r[i][0] else 0.0, _size(loc.r[i][1]) * y if loc.r[i][1] else 0.0),
                   loc.t[i]) for i in range(3)]
        if float(p[1]) != 0:
            raise Error("revolve: the profile must lie in the XZ plane")
        prof.append((p[0], p[2]))
    return _builder_add(Part(_Shape("revolved", {"profile": prof}, None)), mode)


# ------------------------------------------------------------------ selection (build123d)
def _base_name(n):
    """Name without suffixes (#n per face, ~n per edge)."""
    import re
    n = re.sub(r"~\d+$", "", n)
    return "|".join(re.sub(r"#\d+$", "", d) for d in _split(n))


def _split(n):
    depth, parts, begin = 0, [], 0
    for i, c in enumerate(n):
        if c == "[":
            depth += 1
        elif c == "]":
            depth -= 1
        elif c == "|" and depth == 0:
            parts.append(n[begin:i])
            begin = i + 1
    parts.append(n[begin:])
    return parts


def _past(pattern, name):
    import fnmatch
    return fnmatch.fnmatchcase(name, pattern) or fnmatch.fnmatchcase(_base_name(name), pattern)


def _past_edge(pattern, name):
    d, e = _split(pattern), _split(_base_name(name))
    if len(d) != 2 or len(e) != 2:
        return _past(pattern, name)
    import fnmatch
    f = fnmatch.fnmatchcase
    return (f(e[0], d[0]) and f(e[1], d[1])) or (f(e[1], d[0]) and f(e[0], d[1])) or pattern == name


class Face:
    def __init__(self, part, d):
        self._part = part
        self.name = d["name"]
        self.geom_type = GeomType(d["kind"])
        self._middle = Vector(*d["middle"])
        self._normal = Vector(*d["normal"])
        self._point = Vector(*d["point"])
        self.area = d["area"]

    def center(self, *_):
        return self._middle

    def normal_at(self, *_):
        return self._normal

    def edges(self):
        """The edges of this face (one of their two faces is this one)."""
        out = ShapeList(e for e in self._part.edges() if self.name in _split(e.name.rsplit("~", 1)[0]))
        return out

    @staticmethod
    def sew_faces(faces, tolerance=1e-6):
        """Loose faces (LooseFace) or open shells (Shell) that meet within the tolerance become shells: a list of Shell, with `moved`,
        `left_out` and `apart` beside it. The tolerance only decides which edges belong together; where a shared edge lies follows
        from the two surfaces. Ambiguous partners are refused, a hole stays a hole."""
        given = list(faces)
        if all(isinstance(f, LooseFace) for f in given):
            solids, found = _concrete.solid("sew_faces", _json.dumps([[f._json() for f in given], float(tolerance)]))
        elif all(isinstance(f, Shell) for f in given):
            solids, found = _concrete.solid("sew_faces", _json.dumps([None, float(tolerance)]), *[f._solid for f in given])
        else:
            raise Error("sew_faces: only LooseFace, or only Shell")
        return Sewn(solids, _json.loads(found))

    def __repr__(self):
        return f"Face({self.name})"


class LooseFace:
    """A face on its own, as an imported file gives it: LooseFace("cylinder", [wire, ...], axis=(0, 0, 1), radius=3).
    Every wire closes and has the face on its left, seen from outside; `sense`: outside is the side of the normal of the surface (plane:
    along `axis`; B-spline: du x dv; others: away from the axis or the center).

    plane: o, axis; cylinder: o, axis, radius; cone: also half_angle; sphere: o, radius; torus: o, axis, radius (of the tube),
    major_radius (negative: the inner part of a spindle torus); bspline: degree_u, degree_v, knots_u, knots_v, poles, weights."""

    def __init__(self, kind, wires, sense=True, **surface):
        self.kind = GeomType(kind) if isinstance(kind, str) else kind
        self.wires, self.sense, self.surface = list(wires), bool(sense), surface

    def _json(self):
        placed = {"o": (0, 0, 0), "axis": (0, 0, 1), **self.surface}
        plain = {k: _floats(v) if k in ("o", "axis", "x") else v for k, v in placed.items()}
        return {"kind": self.kind.value, **plain, "sense": self.sense, "loops": [w.curves for w in self.wires]}


class Shell:
    """Faces that share edges, from Face.sew_faces: closed (a solid with its outside outside) or an open sheet."""

    def __init__(self, solid, d):
        self._solid = solid
        self.is_closed = d["closed"]
        self.face_numbers = d["face"]  # of the faces given
        self._free = d["free_edges"]
        self._mass = None

    def _r(self, method, *args):
        return _json.loads(_concrete.solid(method, _json.dumps(list(args)), self._solid))

    def free_edges(self):
        """The edges with one face, each as a wire: nothing when closed."""
        return ShapeList(Wire._of([c]) for c in self._free)

    def _measured(self):
        if self._mass is None:
            self._mass = self._r("mass")
        return self._mass

    @property
    def area(self):
        return self._measured()["area"]

    @property
    def volume(self):
        if not self.is_closed:
            raise Error("volume of an open shell")
        return self._measured()["volume"]

    def __repr__(self):
        free = "closed" if self.is_closed else f"{len(self._free)} free edges"
        return f"Shell({len(self.face_numbers)} faces, {free})"


class Sewn(list):
    """The shells of Face.sew_faces, with what there is to say about the edges."""

    def __init__(self, solids, d):
        super().__init__(Shell(s, x) for s, x in zip(solids, d["shells"]))
        self.moved = d["moved"]  # the largest distance between a shared edge and the two edges given
        self.left_out = d["left_out"]  # numbers of the faces given twice or without area
        self.apart = d["apart"]  # edges within the tolerance that stay free: {"a", "b" (faces), "distance", "reason"}


class Edge:
    def __init__(self, part, d):
        self._part = part
        self.name = d["name"]
        self.geom_type = GeomType(d["kind"])
        self._b, self._e, self._m = Vector(*d["begin"]), Vector(*d["end"]), Vector(*d["middle"])
        self.length = d["length"]
        self.radius = d["radius"]

    def center(self, *_):
        return self._m

    def start_point(self):
        return self._b

    def end_point(self):
        return self._e

    def tangent_at(self, *_):
        return (self._e - self._b).normalized()

    def __repr__(self):
        return f"Edge({self.name})"


def _place_along(obj, axis):
    return (obj.center() - axis.position).dot(axis.direction)


def _key(obj, by):
    if isinstance(by, Axis):
        return _place_along(obj, by)
    if callable(by) and not isinstance(by, SortBy):
        return by(obj)
    if by == SortBy.LENGTH:
        return obj.length
    if by == SortBy.RADIUS:
        return obj.radius
    if by == SortBy.AREA:
        return obj.area
    if by == SortBy.DISTANCE:
        return obj.center().length
    raise Error(f"sorting by {by}: not yet")


class ShapeList(list):
    _pattern = None

    @property
    def first(self):
        return self[0]

    @property
    def last(self):
        return self[-1]

    def sort_by(self, sort_by=Axis.Z, reverse=False):
        return ShapeList(sorted(self, key=lambda o: _key(o, sort_by), reverse=reverse))

    def group_by(self, group_by=Axis.Z, reverse=False, tol_digits=6):
        groups = {}
        for o in self:
            groups.setdefault(round(_key(o, group_by), tol_digits), []).append(o)
        return _GroupBy([ShapeList(groups[k]) for k in sorted(groups, reverse=reverse)])

    def filter_by(self, filter_by, reverse=False, tolerance=1e-5):
        def past(o):
            if isinstance(filter_by, GeomType):
                return o.geom_type == filter_by
            if isinstance(filter_by, Axis):
                d = filter_by.direction
                if isinstance(o, Edge):
                    return o.geom_type == GeomType.LINE and abs(abs(o.tangent_at().dot(d)) - 1) <= tolerance
                return o.geom_type == GeomType.PLANE and abs(abs(o.normal_at().dot(d)) - 1) <= tolerance
            if isinstance(filter_by, Plane):
                z = filter_by.z_dir
                if isinstance(o, Edge):
                    return o.geom_type == GeomType.LINE and abs(o.tangent_at().dot(z)) <= tolerance
                return o.geom_type == GeomType.PLANE and abs(abs(o.normal_at().dot(z)) - 1) <= tolerance
            return bool(filter_by(o))
        return ShapeList(o for o in self if past(o) != reverse)

    def __gt__(self, by):
        return self.sort_by(by)

    def __lt__(self, by):
        return self.sort_by(by, reverse=True)

    def __rshift__(self, by):
        return self.group_by(by)[-1]

    def __lshift__(self, by):
        return self.group_by(by)[0]

    def __or__(self, by):
        return self.filter_by(by)

    def __getitem__(self, i):
        r = list.__getitem__(self, i)
        return ShapeList(r) if isinstance(i, slice) else r

    def edges(self):
        out, seen = ShapeList(), set()
        for f in self:
            for e in f.edges():
                if e.name not in seen:
                    seen.add(e.name)
                    out.append(e)
        return out


class _GroupBy(list):
    def group(self, key):
        raise Error("group(key): not yet")


# ------------------------------------------------------------------ finishing
def _edges_of(objects):
    if isinstance(objects, Edge):
        objects = ShapeList([objects])
    objects = list(objects)
    if not objects:
        raise Error("no edges chosen")
    part = objects[0]._part
    if any(o._part is not part for o in objects):
        raise Error("edges from different solids")
    return part, objects


def _references(objects, every):
    """Names for the choice: the pattern when that made the choice, otherwise per edge or face the name, without
    suffix when all parts of that name are chosen."""
    if getattr(objects, "_pattern", None):
        return list(objects._pattern)
    chosen = [o.name for o in (objects if isinstance(objects, (list, tuple)) else [objects])]
    out = []
    for n in chosen:
        b = _base_name(n)
        parts = [x.name for x in every if _base_name(x.name) == b]
        if all(d in chosen for d in parts):
            if b not in out:
                out.append(b)
        elif n not in out:
            out.append(n)
    return out


def fillet(objects, radius, label=""):
    if objects is None:
        objects = _builder_part().edges()
    part, edges = _edges_of(objects)
    refs = _references(objects, part.edges())
    out = part._with(["fillet", {"kind": "edges", "list": []}, _j(radius)], label, refs, _vars(radius))
    return _builder_replace(part, out)


def chamfer(objects, length, length2=None, angle=None, reference=None, label=""):
    """chamfer(edges, length): the same distance on both faces. With length2 (the distance on the other face) or angle
    (degrees, between the chamfer and the reference face) the length lies on the face reference."""
    part, edges = _edges_of(objects)
    refs = _references(objects, part.edges())
    size = _j(length)
    if length2 is not None or angle is not None:
        if length2 is not None and angle is not None:
            raise Error("chamfer: length2 or angle, not both")
        if reference is None:
            raise Error("chamfer with length2 or angle: the face on which length lies is needed (reference)")
        size = {"distances": [size, _j(length2)]} if angle is None else {"distance": size, "angle": _j(angle)}
        size["face"] = _references(reference, part.faces())
    out = part._with(["chamfer", {"kind": "edges", "list": []}, size], label, refs, _vars(length, length2, angle))
    return _builder_replace(part, out)


def draft(faces, neutral_plane, angle, label=""):
    """draft(faces, plane, angle): the faces turn about their section with the plane, narrower along its z_dir (degrees)."""
    faces = [faces] if isinstance(faces, Face) else list(faces)
    if not faces:
        raise Error("draft: no faces chosen")
    part = faces[0]._part
    if any(f._part is not part for f in faces):
        raise Error("faces from different solids")
    refs = _references(faces, part.faces())
    out = part._with(["draft", {"kind": "faces", "points": []}, [_j(x) for x in neutral_plane.z_dir],
                      [_j(x) for x in neutral_plane.origin], _j(angle)], label, refs, _vars(angle))
    return _builder_replace(part, out)


def offset(objects=None, amount=0, openings=None, kind=Kind.ARC, side=None, closed=True, min_edge_length=None,
           mode=Mode.REPLACE):
    """offset(part, amount, openings): with openings a shell (amount < 0: wall inward), otherwise an offset. Of a Wire the wires of
    offset_2d."""
    if isinstance(objects, Wire):
        return objects.offset_2d(amount, kind, side or Side.BOTH)
    part = objects if isinstance(objects, Part) else _builder_part()
    connection = "arc" if kind == Kind.ARC else "intersection"
    if openings is not None:
        if isinstance(openings, Face):
            openings = ShapeList([openings])
        refs = _references(openings, part.faces())
        options = {"side": "inside" if float(amount) < 0 else "outside", "join": connection}
        out = part._with(["shell", {"kind": "faces", "points": []}, _j(abs(_size(amount))), options], "", refs,
                        _vars(amount))
    else:
        out = part._with(["offset", _j(amount), {"join": connection}], "", (), _vars(amount))
    return _builder_replace(part, out)


def split(objects=None, bisect_by=Plane.XZ, keep=Keep.TOP, mode=Mode.REPLACE):
    """Halve with a plane perpendicular to an axis: intersection with a large box on the side that stays."""
    part = objects if isinstance(objects, Part) else _builder_part()
    if keep == Keep.BOTH:
        raise Error("split with Keep.BOTH: not yet (two solids)")
    letter, sign = _axis_letter([round(float(x), 15) for x in bisect_by.z_dir])
    if not letter:
        raise Error("split with an oblique plane: not yet")
    k = "xyz".index(letter)
    box = part.bounding_box()
    large = 10 * max(float(box.size[i]) for i in range(3)) + 1000
    c = [float(box.center()[i]) for i in range(3)]
    upper = (keep == Keep.TOP) == (sign > 0)
    lo = [c[i] - large for i in range(3)]
    o = float(bisect_by.origin[k])
    lo[k] = o if upper else o - 2 * large
    shape = ["box", [_j(x) for x in lo], [_j(2 * large)] * 3]
    out = part._with(["intersect", shape])
    return _builder_replace(part, out)


def mirror(objects=None, about=Plane.XZ, mode=Mode.ADD):
    raise Error("mirror: not in the build tree yet")


def sweep(*a, **k):
    raise Error("sweep: not in the build tree yet (the kernel can sweep: ['base', ['sweep', ...]] with operation())")


def loft(*a, **k):
    raise Error("loft: not in the build tree yet")


def operation(part, name, recipe, references=()):
    """Any other operation of the recipe format, with references by name (extension of build123d)."""
    op = _json.loads(recipe) if isinstance(recipe, str) else recipe
    return part._with(op, name, references)


def export_step(part, path):
    """Of a Part or a Shell."""
    part._r("write_step", str(path))
    return True


def export_stl(part, path, *a, **k):
    part._r("write_stl", str(path))
    return True


# ------------------------------------------------------------------ parameters (the handles in Godot)
def parameters(**ranges):
    """@parameters(H=(500, 5000), ...): the arguments with a number as default become parameters of the model;
    computing with them gives expressions in the recipe. Call with other values: manhole(H=2000)."""
    def deco(f):
        sig = _inspect.signature(f)

        @_functools.wraps(f)
        def make(*args, **kwargs):
            bound = sig.bind_partial(*args, **kwargs)
            arguments, declared = {}, {}
            for name, p in sig.parameters.items():
                v = bound.arguments.get(name, p.default)
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    lo, hi = ranges.get(name, (None, None))
                    declared[name] = (float(v), lo, hi)
                    arguments[name] = Dimension(float(v), name, 9, {name: (float(v), lo, hi)})
                else:
                    arguments[name] = v
            _current_name.append(f.__name__)
            try:
                part = f(**arguments)
            finally:
                _current_name.pop()
            h = part._model()
            known = {n for n, *_ in _json.loads(_concrete.call(h, "variables", "[]"))}
            for name, (w, lo, hi) in declared.items():
                if name not in known or ranges.get(name):
                    _concrete.call(h, "parameter", _json.dumps([name, w, lo, hi]))
            return part

        make.ranges = dict(ranges)
        return make
    return deco


# ------------------------------------------------------------------ builders (BuildPart, BuildSketch,
#   Locations)
_builders = []


class BuildPart:
    def __init__(self, *workplanes, mode=Mode.ADD):
        self.part = Part()
        self.mode = mode

    def __enter__(self):
        _builders.append(self)
        return self

    def __exit__(self, *a):
        _builders.remove(self)
        return False

    def faces(self, select=None):
        return self.part.faces(select)

    def edges(self, *names):
        return self.part.edges(*names)

    def vertices(self):
        return self.part.vertices()


class BuildSketch:
    def __init__(self, *workplanes, mode=Mode.ADD):
        self.sketch = Sketch()
        self.plane = workplanes[0] if workplanes else Plane.XY

    @property
    def sketch_local(self):
        return self.sketch

    def __enter__(self):
        _builders.append(self)
        return self

    def __exit__(self, *a):
        _builders.remove(self)
        placed = Location(self.plane) * self.sketch if isinstance(self.plane, Plane) else self.sketch
        self.sketch = placed
        parent = next((b for b in reversed(_builders) if isinstance(b, BuildPart)), None)
        if parent is not None:
            parent._sketch = placed
        return False


class BuildLine:
    def __init__(self, *a, **k):
        raise Error("BuildLine: not yet (use Polygon)")


class Locations:
    def __init__(self, *pts):
        self.locs = [p if isinstance(p, Location) else Pos(*p) for p in pts]

    def __enter__(self):
        _builders.append(self)
        return self

    def __exit__(self, *a):
        _builders.remove(self)
        return False


def _builder_add(obj, mode):
    """Inside a builder (with BuildPart/BuildSketch) a new shape joins that builder's solid or sketch."""
    if not _builders or mode == Mode.PRIVATE:
        return obj
    places = [Location()]
    for b in _builders:
        if isinstance(b, Locations):
            places = [p * q for p in places for q in b.locs]
    builder = next((b for b in reversed(_builders) if isinstance(b, (BuildPart, BuildSketch))), None)
    if builder is None:
        return obj
    for loc in places:
        o = loc * obj
        if isinstance(builder, BuildSketch):
            if isinstance(o, Sketch):
                builder.sketch = builder.sketch + o if mode != Mode.SUBTRACT else builder.sketch - o
        elif isinstance(o, Part):
            p = builder.part
            if mode == Mode.SUBTRACT:
                builder.part = p - o
            elif mode == Mode.INTERSECT:
                builder.part = p & o
            elif mode == Mode.REPLACE:
                builder.part = o
            else:
                builder.part = p + o
    return obj


def _builder_part():
    b = next((b for b in reversed(_builders) if isinstance(b, BuildPart)), None)
    if b is None:
        raise Error("no solid (give it as an argument or use BuildPart)")
    return b.part


def _builder_sketch():
    b = next((b for b in reversed(_builders) if isinstance(b, BuildPart)), None)
    if b is None or getattr(b, "_sketch", None) is None:
        raise Error("no sketch (give it as an argument or use BuildSketch)")
    s = b._sketch
    b._sketch = None
    return s


def _builder_replace(old, created):
    b = next((b for b in reversed(_builders) if isinstance(b, BuildPart)), None)
    if b is not None and b.part is old:
        b.part = created
    return created


# ------------------------------------------------------------------ recipe -> script
def as_script(model_json):
    """A model (JSON build tree) as a build123d script for concrete; running it gives the same model."""
    m = _json.loads(model_json)
    name = m.get("name", "model")
    par = m.get("parameters", {})
    ranges = m.get("range", {})
    tree = m.get("tree", [])
    lines = ["from concrete import *", ""]
    if ranges:
        lines.append("@parameters(" + ", ".join(f"{k}=({_number(v[0])}, {_number(v[1])})" for k, v in ranges.items())
                      + ")")
    else:
        lines.append("@parameters()")
    lines.append(f"def {name}(" + ", ".join(f"{k}={_number(v)}" for k, v in par.items()) + "):")

    def w(x):
        if isinstance(x, str) and x.startswith("="):
            return x[1:]
        if isinstance(x, str):
            return repr(x)
        return _number(x)

    def p(v):
        return "(" + ", ".join(w(x) for x in v) + ")"

    MIN3 = "align=(Align.MIN, Align.MIN, Align.MIN)"
    FLOOR = "align=(Align.CENTER, Align.CENTER, Align.MIN)"
    ROT = {"x": "Rot(0, 90, 0) * ", "y": "Rot(-90, 0, 0) * ", "z": ""}
    for i, op in enumerate(m["ops"]):
        info = tree[i] if i < len(tree) else {}
        n = info.get("name", "")
        refs = info.get("references", [])
        kind = op[0]
        shape = op[1] if len(op) > 1 and isinstance(op[1], list) else None
        expr = None
        if kind in ("base", "add", "subtract", "intersect") and shape and shape[0] == "box":
            expr = f"Pos{p(shape[1])} * Box({', '.join(w(x) for x in shape[2])}, {MIN3}, label={n!r})"
        elif kind in ("base", "add", "subtract", "intersect") and shape and shape[0] in ("cyl", "cone") and \
                isinstance(shape[-1], str):
            r = ", ".join(w(x) for x in shape[2:-1])
            f = "Cylinder" if shape[0] == "cyl" else "Cone"
            expr = f"Pos{p(shape[1])} * {ROT[shape[-1]]}{f}({r}, {FLOOR}, label={n!r})"
        elif kind in ("base", "add", "subtract", "intersect") and shape and shape[0] == "sphere":
            expr = f"Pos{p(shape[1])} * Sphere({w(shape[2])}, label={n!r})"
        if expr is not None:
            if kind == "base":
                lines.append(f"    part = {expr}")
            else:
                sign = {"add": "+", "subtract": "-", "intersect": "&"}[kind]
                lines.append(f"    part {sign}= {expr}")
            continue
        if kind in ("chamfer", "fillet") and refs and not isinstance(op[2], dict):
            f = "chamfer" if kind == "chamfer" else "fillet"
            lines.append(f"    part = {f}(part.edges({', '.join(repr(r) for r in refs)}), {w(op[2])}, label={n!r})")
            continue
        if i == 0:
            lines.append(f"    part = operation(Part(), {n!r}, {_json.dumps(op)!r}, {refs!r})")
        else:
            lines.append(f"    part = operation(part, {n!r}, {_json.dumps(op)!r}, {refs!r})")
    lines.append("    return part")
    lines.append("")
    return "\n".join(lines) + "\n"
