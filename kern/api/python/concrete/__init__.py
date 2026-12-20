"""Concrete: de B-rep-kern in Python, met de namen en de betekenis van build123d.

Een eenvoudig build123d-script draait op deze kern met `from concrete import *` in plaats van
`from build123d import *` (algebra-modus en BuildPart/BuildSketch). Wat het resultaat is: een bewerkbaar model
(een bouwboom in het receptformaat van de kern), geen vast lichaam. Bovenop build123d:

- stabiele namen: `face.naam`, `edge.naam` ("put/boven", "put/boven|put/voor"); `part.edges("put/boven|put/*")`
  kiest op naam (met * als joker) en die keuze blijft na elke wijziging dezelfde ribben kiezen;
- parameters: argumenten met een standaardwaarde, met `@parameters(H=(500, 5000))` ook een bereik; in het model
  worden het variabelen en uitdrukkingen (`L - 2*wand` blijft "=L-2*wand"), de bewerkbare maten in Godot;
- `part.json()`: het model als JSON-bouwboom; `als_script(json)`: terug als script.

Zie native/kern/docs/BEWERKBAAR.md ("Scripten") voor wat werkt en wat nog niet.
"""
import functools as _functools
import inspect as _inspect
import json as _json
import math as _math
from enum import Enum as _Enum

from . import _concrete

Fout = _concrete.Fout

__all__ = [
    "Align", "Mode", "GeomType", "SortBy", "Keep", "Kind", "Select", "Vector", "Axis", "Plane", "Location", "Pos",
    "Rot", "Part", "Sketch", "Face", "Edge", "ShapeList", "Box", "Cylinder", "Cone", "Sphere", "Torus",
    "Rectangle", "Circle", "Polygon", "RegularPolygon", "extrude", "revolve", "fillet", "chamfer", "offset",
    "split", "mirror", "sweep", "loft", "BuildPart", "BuildSketch", "BuildLine", "Locations", "export_step",
    "export_stl", "parameters", "Maat", "bewerking", "als_script", "Fout", "sqrt", "sin", "cos", "tan", "MM",
]


# ------------------------------------------------------------------ opsommingen (zoals build123d)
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
    PLANE = "vlak"
    CYLINDER = "cilinder"
    CONE = "kegel"
    SPHERE = "bol"
    TORUS = "torus"
    BSPLINE = "bspline"
    LINE = "lijn"
    CIRCLE = "cirkel"
    OTHER = "kromme"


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


class Select(_Enum):
    ALL = 1
    LAST = 2


MM = 1.0


# ------------------------------------------------------------------ maten: getal of uitdrukking in de parameters
class Maat:
    """Een getal dat onthoudt hoe het uit de parameters volgt: `L - 2*wand` heeft waarde 1700 en tekst "L-2*wand".
    Rekenen en vergelijken gaan op de waarde; in het recept komt de uitdrukking."""

    __slots__ = ("w", "t", "p", "vars")

    def __init__(self, w, t=None, p=9, vars=None):
        self.w = float(w)
        self.t = t
        self.p = p
        self.vars = vars or {}

    def tekst(self):
        return self.t if self.t is not None else _getal(self.w)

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
        return f"Maat({self.w:g}, {self.t!r})" if self.t else _getal(self.w)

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
            return Maat(-self.w)
        t = self.t if self.p >= 3 else f"({self.t})"
        return Maat(-self.w, "-" + t, 3, self.vars)

    def __pos__(self):
        return self

    def __abs__(self):
        return _functie("abs", abs, self)


def _maat(x):
    if isinstance(x, Maat):
        return x
    return Maat(float(x))


def _bin(a, b, op, p, f):
    a, b = _maat(a), _maat(b)
    w = f(a.w, b.w)
    if a.t is None and b.t is None:
        return Maat(w)
    # Neutrale getallen weglaten: L + 0, 1 * L, L / 1.
    if b.t is None and ((op in "+-" and b.w == 0) or (op in "*/" and b.w == 1)):
        return a
    if a.t is None and ((op == "+" and a.w == 0) or (op == "*" and a.w == 1)):
        return b
    if a.t is None and op == "-" and a.w == 0:
        return -b
    if op == "*" and ((a.t is None and a.w == 0) or (b.t is None and b.w == 0)):
        return Maat(0.0)
    ta, tb = a.tekst(), b.tekst()
    if a._prec() < p:
        ta = f"({ta})"
    if b._prec() < p or (b._prec() == p and op in ("-", "/", "**")):
        tb = f"({tb})"
    return Maat(w, f"{ta}{op}{tb}", p, {**a.vars, **b.vars})


def _functie(naam, f, x):
    x = _maat(x)
    if x.t is None:
        return Maat(f(x.w))
    return Maat(f(x.w), f"{naam}({x.t})", 9, x.vars)


def sqrt(x):
    return _functie("sqrt", _math.sqrt, x)


def sin(x):
    return _functie("sin", _math.sin, x)


def cos(x):
    return _functie("cos", _math.cos, x)


def tan(x):
    return _functie("tan", _math.tan, x)


def _getal(x):
    x = float(x)
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return repr(x)


def _j(x):
    """Waarde voor het recept: getal of "=uitdrukking"."""
    if isinstance(x, Maat) and x.t is not None:
        return "=" + x.t
    x = float(x)
    return int(x) if x == int(x) and abs(x) < 1e15 else x


def _vars(*waarden):
    v = {}
    for x in waarden:
        if isinstance(x, Maat):
            v.update(x.vars)
        elif isinstance(x, (list, tuple)):
            v.update(_vars(*x))
    return v


# ------------------------------------------------------------------ meetkunde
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


def _hoeksnap(graden):
    a = _math.radians(float(graden))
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
    """Plaatsing: draaiing (matrix) en verschuiving (maten, mogen uitdrukkingen zijn). Location * vorm plaatst."""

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
        for as_, g in ((0, rx), (1, ry), (2, rz)):  # intrinsiek XYZ, zoals build123d: R = Rx Ry Rz
            c, s = _hoeksnap(g)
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

    def draai(self, v):
        return tuple(_som3(self.r[i], v) for i in range(3))

    def __mul__(self, o):
        if isinstance(o, Location):
            n = Location()
            n.r = _mat_mul(self.r, o.r)
            d = self.draai(o.t)
            n.t = tuple(_plus(d[i], self.t[i]) for i in range(3))
            return n
        if isinstance(o, (Part, Sketch)):
            return o._geplaatst(self)
        if isinstance(o, (list, tuple)):
            return [self * x for x in o]
        raise TypeError("Location * " + type(o).__name__)

    @property
    def position(self):
        return Vector(*[float(x) for x in self.t])

    def __repr__(self):
        return f"Location({tuple(float(x) for x in self.t)})"


def _plus(a, b):
    if isinstance(a, Maat) or isinstance(b, Maat):
        return _maat(a) + b
    return a + b


def _som3(rij, v):
    uit = 0.0
    for k, x in zip(rij, v):
        if k == 0:
            continue
        term = x if k == 1 else (-x if k == -1 else k * x)
        uit = _plus(uit, term) if not (isinstance(uit, float) and uit == 0.0) else term
    return uit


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


def _asletter(u):
    for k, l in enumerate("xyz"):
        e = [0, 0, 0]
        e[k] = 1
        if [float(x) for x in u] == e:
            return l, 1
        e[k] = -1
        if [float(x) for x in u] == e:
            return l, -1
    return None, 0


def _as_hoek(r):
    """As en hoek (graden) van een draaimatrix (voor ["draai", ...])."""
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


# ------------------------------------------------------------------ vormen (één bewerking van de bouwboom)
def _uitlijn(align, maten, rond=False):
    """Plaats van de lokale doos [min, min + maten] per as, zoals align in build123d."""
    if isinstance(align, Align) or align is None:
        align = (align, align, align)
    uit = []
    for a, m in zip(align, maten):
        if a == Align.MIN:
            uit.append(0.0)
        elif a == Align.MAX:
            uit.append(-_maat(m) if isinstance(m, Maat) else -m)
        elif a == Align.NONE or a is None:
            uit.append(None)
        else:
            uit.append(-_maat(m) / 2 if isinstance(m, Maat) else -m / 2)
    return uit


def _midden(align, i, r):
    """Middelpunt langs as i van een ronde vorm met straal r, zoals align in build123d."""
    a = align[i] if isinstance(align, (tuple, list)) else align
    if a == Align.MIN:
        return r
    if a == Align.MAX:
        return -_maat(r) if isinstance(r, Maat) else -r
    return 0.0


class _Vorm:
    def __init__(self, soort, maten, align, loc=None):
        self.soort = soort          # box, cyl, kegel, bol, torus, prisma, omw
        self.maten = maten          # dict
        self.align = align
        self.loc = loc or Location()

    def json(self):
        """De vorm in het receptformaat, geplaatst met loc."""
        r, t = self.loc.r, self.loc.t
        m = self.maten
        if self.soort == "box":
            L, B, H = m["L"], m["B"], m["H"]
            lo = _uitlijn(self.align, (L, B, H))
            lo = [0.0 if x is None else x for x in lo]
            perm = all(sorted(abs(x) for x in rij) == [0, 0, 1] for rij in r)
            if perm:
                hoek, maten = [], []
                for i in range(3):
                    j = [abs(x) for x in r[i]].index(1)
                    s = r[i][j]
                    size = (L, B, H)[j]
                    hoek.append(_plus(t[i], lo[j]) if s > 0 else _plus(t[i], -(_maat(lo[j]) + size)))
                    maten.append(size)
                return ["box", [_j(x) for x in hoek], [_j(x) for x in maten]]
            return self._draai(["box", [_j(x) for x in lo], [_j(L), _j(B), _j(H)]])
        if self.soort in ("cyl", "kegel"):
            R0, H = m["r0"], m["H"]
            R1 = m.get("r1", R0)
            Rm = R0 if float(R0) >= float(R1) else R1
            cx, cy = _midden(self.align, 0, Rm), _midden(self.align, 1, Rm)
            bz = _uitlijn(self.align, (0, 0, H))[2]
            bz = 0.0 if bz is None else bz
            u = tuple(_som3(r[i], (0, 0, 1)) for i in range(3))
            basis = tuple(_plus(_som3(r[i], (cx, cy, bz)), t[i]) for i in range(3))
            letter, teken = _asletter(u)
            if letter and teken < 0:  # langs -as: zelfde vorm vanaf het andere uiteinde langs +as
                k = "xyz".index(letter)
                basis = tuple(_plus(basis[i], -_maat(H)) if i == k else basis[i] for i in range(3))
                R0, R1 = R1, R0
            as_ = letter if letter else [float(x) for x in u]
            if self.soort == "cyl":
                return ["cyl", [_j(x) for x in basis], _j(R0), _j(H), as_]
            return ["kegel", [_j(x) for x in basis], _j(R0), _j(R1), _j(H), as_]
        if self.soort == "bol":
            R = m["r"]
            c = [_midden(self.align, i, R) for i in range(3)]
            return ["bol", [_j(_plus(_som3(r[i], c), t[i])) for i in range(3)], _j(R)]
        if self.soort == "torus":
            if abs(r[2][2]) == 1:  # as blijft z: de torus is rond z symmetrisch
                return ["torus", [_j(x) for x in t], _j(m["R"]), _j(m["r"]), 0, 360]
            return self._draai(["torus", [0, 0, 0], _j(m["R"]), _j(m["r"]), 0, 360])
        if self.soort == "prisma":
            # profiel in (u, v) van een vlak loodrecht op as k, van begin tot begin + lengte
            k, prof, begin, lengte = m["as"], m["profiel"], m["begin"], m["lengte"]
            return ["prism_" + "xyz"[k], [[_j(a), _j(b)] for a, b in prof], _j(begin), _j(lengte)]
        if self.soort == "omw":
            return ["omw", [[_j(a), _j(b)] for a, b in m["profiel"]], [_j(x) for x in t]]
        raise Fout("onbekende vorm " + self.soort)

    def _draai(self, vorm):
        as_, g = _as_hoek(self.loc.r)
        return ["draai", vorm, list(as_), g, [0, 0, 0], [_j(x) for x in self.loc.t]]

    def vars(self):
        v = _vars(*self.maten.values(), *self.loc.t)
        if self.soort in ("prisma", "omw"):
            v.update(_vars(*[x for p in self.maten["profiel"] for x in p]))
        return v


# ------------------------------------------------------------------ het model
_huidige_naam = ["model"]


def _nieuw_model(naam=None):
    return _concrete.lees(_json.dumps({"naam": naam or _huidige_naam[-1], "ops": []}))


class Part:
    """Een lichaam als bouwboom. Een losse vorm (Box(...)) is nog één bewerking die geplaatst kan worden; samengevoegd
    (+, -, &) of afgewerkt (fillet, chamfer, ...) wordt het een model met meer bewerkingen."""

    def __init__(self, vorm=None, label="", _h=None):
        self._vorm = vorm
        self._h = _h
        self.label = label

    # -- het model
    def _model(self):
        if self._h is None:
            if self._vorm is None:
                raise Fout("leeg lichaam")
            h = _nieuw_model()
            _voeg(h, ["basis", self._vorm.json()], self.label, [], self._vorm.vars())
            self._h = h
        return self._h

    def _r(self, methode, *args):
        return _json.loads(_concrete.roep(self._model(), methode, _json.dumps(list(args), ensure_ascii=False)))

    def _met(self, op, naam="", verwijzingen=(), vars=None):
        h = _concrete.kopie(self._model())
        _voeg(h, op, naam, list(verwijzingen), vars or {})
        return Part(_h=h, label=self.label)

    # -- plaatsen
    def _geplaatst(self, loc):
        if self._vorm is not None and self._h is None:
            v = _Vorm(self._vorm.soort, self._vorm.maten, self._vorm.align, loc * self._vorm.loc)
            return Part(v, self.label)
        return _verschuif_model(self, loc)

    def moved(self, loc):
        return loc * self

    def locate(self, loc):
        return loc * self

    # -- samenvoegen
    def _samen(self, ander, soort):
        if isinstance(ander, (list, tuple)):
            uit = self
            for a in ander:
                uit = uit._samen(a, soort)
            return uit
        if self._h is None and self._vorm is None:  # Part() + vorm
            if soort == "min":
                raise Fout("leeg lichaam min een vorm")
            return ander
        if ander._vorm is None or ander._h is not None:
            if soort in ("plus", "snij") and self._vorm is not None and self._h is None:
                return ander._samen(self, soort)
            raise Fout("samenvoegen met een samengesteld lichaam: nog niet in de bouwboom (voeg de vormen "
                       "één voor één toe)")
        return self._met([soort, ander._vorm.json()], ander.label, (), ander._vorm.vars())

    def __add__(self, o):
        return self._samen(o, "plus")

    def __sub__(self, o):
        return self._samen(o, "min")

    def __and__(self, o):
        return self._samen(o, "snij")

    def __radd__(self, o):
        if o == 0:
            return self
        return NotImplemented

    def fuse(self, *o):
        return self._samen(list(o), "plus")

    def cut(self, *o):
        return self._samen(list(o), "min")

    def intersect(self, *o):
        return self._samen(list(o), "snij")

    # -- vragen (build123d)
    def faces(self, select=None):
        if isinstance(select, str):
            uit = ShapeList(f for f in self.faces() if _past(select, f.naam))
            uit._patroon = [select]
            return uit
        return ShapeList(Face(self, d) for d in self._r("vlakken"))

    def edges(self, *namen):
        if namen and isinstance(namen[0], str):
            uit = ShapeList(e for e in self.edges() if any(_past_ribbe(n, e.naam) for n in namen))
            uit._patroon = list(namen)
            return uit
        return ShapeList(Edge(self, d) for d in self._r("ribben"))

    def vertices(self):
        punten = {}
        for e in self.edges():
            for p in (e.start_point(), e.end_point()):
                punten[tuple(round(float(x), 9) for x in p)] = p
        return ShapeList(punten[k] for k in sorted(punten))

    @property
    def volume(self):
        return self._r("massa")["volume"]

    @property
    def area(self):
        return self._r("massa")["oppervlakte"]

    def center(self):
        return Vector(*self._r("massa")["zwaartepunt"])

    def bounding_box(self):
        pts = [p for e in self.edges() for p in (e.start_point(), e.end_point(), e.center())]
        lo = Vector(*[min(float(p[i]) for p in pts) for i in range(3)])
        hi = Vector(*[max(float(p[i]) for p in pts) for i in range(3)])
        return _Doos(lo, hi)

    def is_valid(self):
        self._r("lichaam")
        return True

    # -- bovenop build123d
    def json(self):
        return self._r("json")

    def recept(self):
        return self._r("recept")

    @property
    def vlaknamen(self):
        return self._r("vlaknamen")

    @property
    def ribbenamen(self):
        return self._r("ribbenamen")

    @property
    def variabelen(self):
        return {n: w for n, w, lo, hi in self._r("variabelen")}

    def zet(self, **waarden):
        """Nieuwe waarden voor parameters (variabelen): het model rekent opnieuw vanaf wat veranderde."""
        h = _concrete.kopie(self._model())
        for n, w in waarden.items():
            _concrete.roep(h, "zet_variabele", _json.dumps([n, float(w)]))
        return Part(_h=h, label=self.label)

    def bewerk(self, methode, *args):
        """Rechtstreekse bewerking op een vlaknaam: duw, verplaats, draai, verwijder, zet_straal, zet_maat."""
        h = _concrete.kopie(self._model())
        args = [list(map(float, a)) if isinstance(a, (tuple, list, Vector)) else
                (float(a) if isinstance(a, (int, float, Maat)) else a) for a in args]
        _concrete.roep(h, methode, _json.dumps(args, ensure_ascii=False))
        p = Part(_h=h, label=self.label)
        p._r("lichaam")
        return p

    def herkomst(self, vlak):
        return self._r("herkomst", vlak)

    def meting(self):
        return self._r("meting")

    def __repr__(self):
        return f"Part({self.label or ''})"


class _Doos:
    def __init__(self, lo, hi):
        self.min, self.max = lo, hi
        self.size = hi - lo

    def center(self):
        return (self.min + self.max) * 0.5


def _voeg(h, op, naam, verwijzingen, vars):
    """Een bewerking achteraan het model, met de parameters die ze gebruikt."""
    bekend = {n for n, *_ in _json.loads(_concrete.roep(h, "variabelen", "[]"))}
    for n, (w, lo, hi) in vars.items():
        if n not in bekend:
            _concrete.roep(h, "parameter", _json.dumps([n, w, lo, hi]))
    _concrete.roep(h, "voeg_toe", _json.dumps([_json.dumps(op), naam or "", list(verwijzingen)], ensure_ascii=False))


def _verschuif_model(part, loc):
    """Een samengesteld lichaam verschuiven: elke vorm in de boom schuift mee (draaien: nog niet)."""
    if loc.r != [[1, 0, 0], [0, 1, 0], [0, 0, 1]]:
        raise Fout("een samengesteld lichaam draaien: nog niet in de bouwboom (draai de vormen)")
    model = _json.loads(part.json())
    t = loc.t

    def schuif(v):
        s = v[0]
        if s == "draai":
            v[5] = [_j(_plus(_lees_maat(v[5][i]), t[i])) for i in range(3)]
        elif s in ("box", "cyl", "kegel", "bol", "torus"):
            v[1] = [_j(_plus(_lees_maat(v[1][i]), t[i])) for i in range(3)]
        elif s == "omw":
            v[2] = [_j(_plus(_lees_maat(v[2][i]), t[i])) for i in range(3)]
        else:
            raise Fout("verschuiven van " + s + ": nog niet")

    for op in model["ops"]:
        if op[0] in ("basis", "plus", "min", "snij"):
            schuif(op[1])
        elif op[0] not in ("afschuin", "afrond", "schil", "offset", "verdik"):
            raise Fout("verschuiven na " + op[0] + ": nog niet")
    vars = _vars(*t)
    h = _concrete.lees(_json.dumps(model))
    for n, (w, lo, hi) in vars.items():
        _concrete.roep(h, "parameter", _json.dumps([n, w, lo, hi]))
    return Part(_h=h, label=part.label)


def _lees_maat(x):
    if isinstance(x, str) and x.startswith("="):
        return Maat(0.0, x[1:].strip(), 1)
    return x


# ------------------------------------------------------------------ build123d-vormen
def _plaats_in_bouwer(p, rotation, mode):
    if rotation and any(float(a) for a in rotation):
        p = Rot(*rotation) * p
    return _bouwer_voeg(p, mode)


def Box(length, width, height, rotation=(0, 0, 0), align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    p = Part(_Vorm("box", {"L": length, "B": width, "H": height}, align), label)
    return _plaats_in_bouwer(p, rotation, mode)


def Cylinder(radius, height, arc_size=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    if float(arc_size) != 360:
        raise Fout("Cylinder met arc_size: nog niet")
    p = Part(_Vorm("cyl", {"r0": radius, "H": height}, align), label)
    return _plaats_in_bouwer(p, rotation, mode)


def Cone(bottom_radius, top_radius, height, arc_size=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3,
         mode=Mode.ADD, label=""):
    if float(arc_size) != 360:
        raise Fout("Cone met arc_size: nog niet")
    if float(bottom_radius) == float(top_radius):
        return Cylinder(bottom_radius, height, 360, rotation, align, mode, label)
    p = Part(_Vorm("kegel", {"r0": bottom_radius, "r1": top_radius, "H": height}, align), label)
    return _plaats_in_bouwer(p, rotation, mode)


def Sphere(radius, arc_size1=-90, arc_size2=90, arc_size3=360, rotation=(0, 0, 0), align=(Align.CENTER,) * 3,
           mode=Mode.ADD, label=""):
    if (float(arc_size1), float(arc_size2), float(arc_size3)) != (-90, 90, 360):
        raise Fout("Sphere met arc_size: nog niet")
    p = Part(_Vorm("bol", {"r": radius}, align), label)
    return _plaats_in_bouwer(p, rotation, mode)


def Torus(major_radius, minor_radius, minor_start_angle=0, minor_end_angle=360, major_angle=360, rotation=(0, 0, 0),
          align=(Align.CENTER,) * 3, mode=Mode.ADD, label=""):
    if (float(minor_start_angle), float(minor_end_angle), float(major_angle)) != (0, 360, 360):
        raise Fout("Torus met hoeken: nog niet")
    p = Part(_Vorm("torus", {"R": major_radius, "r": minor_radius}, align), label)
    return _plaats_in_bouwer(p, rotation, mode)


# ------------------------------------------------------------------ schetsen en extrude/revolve
class Sketch:
    """Een vlakke schets: stukken (rechthoek, cirkel, veelhoek) met + en -, op een vlak (Plane, Pos, Rot)."""

    def __init__(self, stukken=(), loc=None):
        self.stukken = list(stukken)  # (teken, soort, maten, lokale plaats 2D: Location)
        self.loc = loc or Location()

    def _geplaatst(self, loc):
        return Sketch([(t, s, m, loc * l) for t, s, m, l in self.stukken], self.loc)

    def __add__(self, o):
        return Sketch(self.stukken + o.stukken)

    def __sub__(self, o):
        return Sketch(self.stukken + [(-t, s, m, l) for t, s, m, l in o.stukken])

    def moved(self, loc):
        return loc * self


def Rectangle(width, height, rotation=0, align=(Align.CENTER, Align.CENTER), mode=Mode.ADD):
    s = Sketch([(1, "rechthoek", {"b": width, "h": height, "align": align}, Rot(0, 0, rotation))])
    return _bouwer_voeg(s, mode)


def Circle(radius, align=(Align.CENTER, Align.CENTER), mode=Mode.ADD):
    s = Sketch([(1, "cirkel", {"r": radius, "align": align}, Location())])
    return _bouwer_voeg(s, mode)


def Polygon(*pts, rotation=0, align=None, mode=Mode.ADD):
    if len(pts) == 1 and isinstance(pts[0], (list, tuple)) and isinstance(pts[0][0], (list, tuple)):
        pts = pts[0]
    s = Sketch([(1, "veelhoek", {"punten": [tuple(p) for p in pts], "align": align}, Rot(0, 0, rotation))])
    return _bouwer_voeg(s, mode)


def RegularPolygon(radius, side_count, major_radius=True, rotation=0, align=None, mode=Mode.ADD):
    r = radius if major_radius else radius / _math.cos(_math.pi / side_count)
    pts = [(r * _math.cos(2 * _math.pi * i / side_count), r * _math.sin(2 * _math.pi * i / side_count))
           for i in range(side_count)]
    return Polygon(*pts, rotation=rotation, align=align, mode=mode)


def _stuk_vorm(soort, m, loc, amount):
    """Een schetsstuk geëxtrudeerd langs z van zijn plaats (vóór de plaatsing van de schets)."""
    if soort == "rechthoek":
        al = m["align"]
        return _Vorm("box", {"L": m["b"], "B": m["h"], "H": amount}, (al[0], al[1], Align.MIN), loc)
    if soort == "cirkel":
        al = m["align"]
        return _Vorm("cyl", {"r0": m["r"], "H": amount}, (al[0], al[1], Align.MIN), loc)
    if soort == "veelhoek":
        return ("veelhoek", m["punten"], loc, amount)
    raise Fout("schetsstuk " + soort)


def extrude(to_extrude=None, amount=None, dir=None, until=None, target=None, both=False, taper=0.0, clean=True,
            mode=Mode.ADD):
    """Extrusie van een schets loodrecht op haar vlak (extrude(A - B) = extrude(A) - extrude(B))."""
    if to_extrude is None:
        to_extrude = _bouwer_schets()
    if until is not None or target is not None or float(taper) != 0 or dir is not None:
        raise Fout("extrude met until, target, taper of dir: nog niet")
    if amount is None:
        raise Fout("extrude: amount ontbreekt")
    lengte = 2 * _maat(amount) if both else amount
    deel = None
    for teken, soort, m, loc in to_extrude.stukken:
        if both:
            loc = loc * Pos(0, 0, -_maat(amount))
        v = _stuk_vorm(soort, m, loc, lengte)
        if isinstance(v, tuple):
            v = _prisma(*v)
        p = Part(v)
        if deel is None:
            if teken < 0:
                raise Fout("extrude: schets begint met een uitsparing")
            deel = p
        else:
            deel = deel + p if teken > 0 else deel - p
    if deel is None:
        raise Fout("extrude: lege schets")
    return _bouwer_voeg(deel, mode)


def _prisma(_s, punten, loc, amount):
    # Veelhoek in het lokale xy-vlak van loc; de normaal van loc moet een as zijn.
    u = [_som3(loc.r[i], (1, 0, 0)) for i in range(3)]
    v = [_som3(loc.r[i], (0, 1, 0)) for i in range(3)]
    n = [_som3(loc.r[i], (0, 0, 1)) for i in range(3)]
    letter, teken = _asletter(n)
    if not letter:
        raise Fout("extrude van een veelhoek schuin op de assen: nog niet")
    k = "xyz".index(letter)
    if letter != "y":
        raise Fout("extrude van een veelhoek langs " + letter + ": de exacte kern kent zonder randbewerking alleen "
                   "prism_y (schets op Plane.XZ); langs x en z nog niet")
    andere = [i for i in range(3) if i != k]
    wereld = []
    for x, y in punten:
        p = [_plus(_plus(_maat(u[i]) * x if u[i] else 0.0, _maat(v[i]) * y if v[i] else 0.0), loc.t[i])
             for i in range(3)]
        wereld.append(p)
    prof = [(w[andere[0]], w[andere[1]]) for w in wereld]
    begin = wereld[0][k]
    if teken < 0:
        begin = _plus(begin, -_maat(amount))
    return _Vorm("prisma", {"as": k, "profiel": prof, "begin": begin, "lengte": amount}, None)


def revolve(profiles=None, axis=Axis.Z, revolution_arc=360.0, clean=True, mode=Mode.ADD):
    """Omwenteling van een veelhoek in het XZ-vlak om de z-as (volle omwenteling)."""
    if profiles is None:
        profiles = _bouwer_schets()
    if float(revolution_arc) != 360 or tuple(axis.direction) != (0, 0, 1) or tuple(axis.position) != (0, 0, 0):
        raise Fout("revolve: alleen een volle omwenteling om Axis.Z")
    stukken = profiles.stukken
    if len(stukken) != 1 or stukken[0][1] != "veelhoek" or stukken[0][0] < 0:
        raise Fout("revolve: één veelhoek als profiel")
    _t, _s, m, loc = stukken[0]
    prof = []
    for x, y in m["punten"]:
        p = [_plus(_plus(_maat(loc.r[i][0]) * x if loc.r[i][0] else 0.0, _maat(loc.r[i][1]) * y if loc.r[i][1] else 0.0),
                   loc.t[i]) for i in range(3)]
        if float(p[1]) != 0:
            raise Fout("revolve: het profiel moet in het XZ-vlak liggen")
        prof.append((p[0], p[2]))
    return _bouwer_voeg(Part(_Vorm("omw", {"profiel": prof}, None)), mode)


# ------------------------------------------------------------------ selectie (build123d)
def _basisnaam(n):
    """Naam zonder achtervoegsels (#n per vlak, ~n per ribbe)."""
    import re
    n = re.sub(r"~\d+$", "", n)
    return "|".join(re.sub(r"#\d+$", "", d) for d in _splits(n))


def _splits(n):
    diepte, delen, begin = 0, [], 0
    for i, c in enumerate(n):
        if c == "[":
            diepte += 1
        elif c == "]":
            diepte -= 1
        elif c == "|" and diepte == 0:
            delen.append(n[begin:i])
            begin = i + 1
    delen.append(n[begin:])
    return delen


def _past(patroon, naam):
    import fnmatch
    return fnmatch.fnmatchcase(naam, patroon) or fnmatch.fnmatchcase(_basisnaam(naam), patroon)


def _past_ribbe(patroon, naam):
    d, e = _splits(patroon), _splits(_basisnaam(naam))
    if len(d) != 2 or len(e) != 2:
        return _past(patroon, naam)
    import fnmatch
    f = fnmatch.fnmatchcase
    return (f(e[0], d[0]) and f(e[1], d[1])) or (f(e[1], d[0]) and f(e[0], d[1])) or patroon == naam


class Face:
    def __init__(self, part, d):
        self._part = part
        self.naam = d["naam"]
        self.geom_type = GeomType(d["soort"])
        self._midden = Vector(*d["midden"])
        self._normaal = Vector(*d["normaal"])
        self._punt = Vector(*d["punt"])
        self.area = d["oppervlakte"]

    def center(self, *_):
        return self._midden

    def normal_at(self, *_):
        return self._normaal

    def edges(self):
        """De ribben van dit vlak (een van hun twee vlakken is dit vlak)."""
        uit = ShapeList(e for e in self._part.edges() if self.naam in _splits(e.naam.rsplit("~", 1)[0]))
        return uit

    def __repr__(self):
        return f"Face({self.naam})"


class Edge:
    def __init__(self, part, d):
        self._part = part
        self.naam = d["naam"]
        self.geom_type = GeomType(d["soort"])
        self._b, self._e, self._m = Vector(*d["begin"]), Vector(*d["eind"]), Vector(*d["midden"])
        self.length = d["lengte"]
        self.radius = d["straal"]

    def center(self, *_):
        return self._m

    def start_point(self):
        return self._b

    def end_point(self):
        return self._e

    def tangent_at(self, *_):
        return (self._e - self._b).normalized()

    def __repr__(self):
        return f"Edge({self.naam})"


def _plaats_langs(obj, axis):
    return (obj.center() - axis.position).dot(axis.direction)


def _sleutel(obj, by):
    if isinstance(by, Axis):
        return _plaats_langs(obj, by)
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
    raise Fout(f"sorteren op {by}: nog niet")


class ShapeList(list):
    _patroon = None

    @property
    def first(self):
        return self[0]

    @property
    def last(self):
        return self[-1]

    def sort_by(self, sort_by=Axis.Z, reverse=False):
        return ShapeList(sorted(self, key=lambda o: _sleutel(o, sort_by), reverse=reverse))

    def group_by(self, group_by=Axis.Z, reverse=False, tol_digits=6):
        groepen = {}
        for o in self:
            groepen.setdefault(round(_sleutel(o, group_by), tol_digits), []).append(o)
        return _GroupBy([ShapeList(groepen[k]) for k in sorted(groepen, reverse=reverse)])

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
        uit, gezien = ShapeList(), set()
        for f in self:
            for e in f.edges():
                if e.naam not in gezien:
                    gezien.add(e.naam)
                    uit.append(e)
        return uit


class _GroupBy(list):
    def group(self, key):
        raise Fout("group(key): nog niet")


# ------------------------------------------------------------------ afwerken
def _ribben_van(objects):
    if isinstance(objects, Edge):
        objects = ShapeList([objects])
    objects = list(objects)
    if not objects:
        raise Fout("geen ribben gekozen")
    part = objects[0]._part
    if any(o._part is not part for o in objects):
        raise Fout("ribben uit verschillende lichamen")
    return part, objects


def _verwijzingen(objects, alle):
    """Namen voor de keuze: het patroon als dat de keuze maakte, anders per ribbe of vlak de naam, zonder
    achtervoegsel als alle delen van die naam gekozen zijn."""
    if getattr(objects, "_patroon", None):
        return list(objects._patroon)
    gekozen = [o.naam for o in objects]
    uit = []
    for n in gekozen:
        b = _basisnaam(n)
        delen = [x.naam for x in alle if _basisnaam(x.naam) == b]
        if all(d in gekozen for d in delen):
            if b not in uit:
                uit.append(b)
        elif n not in uit:
            uit.append(n)
    return uit


def fillet(objects, radius, label=""):
    if objects is None:
        objects = _bouwer_part().edges()
    part, ribben = _ribben_van(objects)
    refs = _verwijzingen(objects, part.edges())
    uit = part._met(["afrond", {"soort": "randen", "lijst": []}, _j(radius)], label, refs, _vars(radius))
    return _bouwer_vervang(part, uit)


def chamfer(objects, length, length2=None, angle=None, reference=None, label=""):
    if length2 is not None or angle is not None or reference is not None:
        raise Fout("chamfer met length2, angle of reference: nog niet")
    part, ribben = _ribben_van(objects)
    refs = _verwijzingen(objects, part.edges())
    uit = part._met(["afschuin", {"soort": "randen", "lijst": []}, _j(length)], label, refs, _vars(length))
    return _bouwer_vervang(part, uit)


def offset(objects=None, amount=0, openings=None, kind=Kind.ARC, side=None, closed=True, min_edge_length=None,
           mode=Mode.REPLACE):
    """offset(part, amount, openings): met openingen een schil (amount < 0: wand naar binnen), anders een offset."""
    part = objects if isinstance(objects, Part) else _bouwer_part()
    verbinding = "boog" if kind == Kind.ARC else "snij"
    if openings is not None:
        if isinstance(openings, Face):
            openings = ShapeList([openings])
        refs = _verwijzingen(openings, part.faces())
        opties = {"zijde": "binnen" if float(amount) < 0 else "buiten", "verbinding": verbinding}
        uit = part._met(["schil", {"soort": "vlakken", "punten": []}, _j(abs(_maat(amount))), opties], "", refs,
                        _vars(amount))
    else:
        uit = part._met(["offset", _j(amount), {"verbinding": verbinding}], "", (), _vars(amount))
    return _bouwer_vervang(part, uit)


def split(objects=None, bisect_by=Plane.XZ, keep=Keep.TOP, mode=Mode.REPLACE):
    """Halveren met een vlak loodrecht op een as: doorsnede met een grote doos aan de kant die blijft."""
    part = objects if isinstance(objects, Part) else _bouwer_part()
    if keep == Keep.BOTH:
        raise Fout("split met Keep.BOTH: nog niet (twee lichamen)")
    letter, teken = _asletter([round(float(x), 15) for x in bisect_by.z_dir])
    if not letter:
        raise Fout("split met een schuin vlak: nog niet")
    k = "xyz".index(letter)
    doos = part.bounding_box()
    groot = 10 * max(float(doos.size[i]) for i in range(3)) + 1000
    c = [float(doos.center()[i]) for i in range(3)]
    boven = (keep == Keep.TOP) == (teken > 0)
    lo = [c[i] - groot for i in range(3)]
    o = float(bisect_by.origin[k])
    lo[k] = o if boven else o - 2 * groot
    vorm = ["box", [_j(x) for x in lo], [_j(2 * groot)] * 3]
    uit = part._met(["snij", vorm])
    return _bouwer_vervang(part, uit)


def mirror(objects=None, about=Plane.XZ, mode=Mode.ADD):
    raise Fout("mirror: nog niet in de bouwboom")


def sweep(*a, **k):
    raise Fout("sweep: nog niet in de bouwboom (de kern kan vegen: ['basis', ['veeg', ...]] met bewerking())")


def loft(*a, **k):
    raise Fout("loft: nog niet in de bouwboom")


def bewerking(part, naam, recept, verwijzingen=()):
    """Elke andere bewerking van het receptformaat, met verwijzingen op naam (uitbreiding op build123d)."""
    op = _json.loads(recept) if isinstance(recept, str) else recept
    return part._met(op, naam, verwijzingen)


def export_step(part, path):
    part._r("schrijf_step", str(path))
    return True


def export_stl(part, path, *a, **k):
    part._r("schrijf_stl", str(path))
    return True


# ------------------------------------------------------------------ parameters (de grepen in Godot)
def parameters(**bereik):
    """@parameters(H=(500, 5000), ...): de argumenten met een getal als standaardwaarde worden parameters van het
    model; rekenen ermee geeft uitdrukkingen in het recept. Aanroepen met andere waarden: put(H=2000)."""
    def deco(f):
        sig = _inspect.signature(f)

        @_functools.wraps(f)
        def maak(*args, **kwargs):
            gebonden = sig.bind_partial(*args, **kwargs)
            argumenten, gedeclareerd = {}, {}
            for naam, p in sig.parameters.items():
                v = gebonden.arguments.get(naam, p.default)
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    lo, hi = bereik.get(naam, (None, None))
                    gedeclareerd[naam] = (float(v), lo, hi)
                    argumenten[naam] = Maat(float(v), naam, 9, {naam: (float(v), lo, hi)})
                else:
                    argumenten[naam] = v
            _huidige_naam.append(f.__name__)
            try:
                deel = f(**argumenten)
            finally:
                _huidige_naam.pop()
            h = deel._model()
            bekend = {n for n, *_ in _json.loads(_concrete.roep(h, "variabelen", "[]"))}
            for naam, (w, lo, hi) in gedeclareerd.items():
                if naam not in bekend or bereik.get(naam):
                    _concrete.roep(h, "parameter", _json.dumps([naam, w, lo, hi]))
            return deel

        maak.bereik = dict(bereik)
        return maak
    return deco


# ------------------------------------------------------------------ bouwers (BuildPart, BuildSketch, Locations)
_bouwers = []


class BuildPart:
    def __init__(self, *workplanes, mode=Mode.ADD):
        self.part = Part()
        self.mode = mode

    def __enter__(self):
        _bouwers.append(self)
        return self

    def __exit__(self, *a):
        _bouwers.remove(self)
        return False

    def faces(self, select=None):
        return self.part.faces(select)

    def edges(self, *namen):
        return self.part.edges(*namen)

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
        _bouwers.append(self)
        return self

    def __exit__(self, *a):
        _bouwers.remove(self)
        geplaatst = Location(self.plane) * self.sketch if isinstance(self.plane, Plane) else self.sketch
        self.sketch = geplaatst
        ouder = next((b for b in reversed(_bouwers) if isinstance(b, BuildPart)), None)
        if ouder is not None:
            ouder._schets = geplaatst
        return False


class BuildLine:
    def __init__(self, *a, **k):
        raise Fout("BuildLine: nog niet (gebruik Polygon)")


class Locations:
    def __init__(self, *pts):
        self.locs = [p if isinstance(p, Location) else Pos(*p) for p in pts]

    def __enter__(self):
        _bouwers.append(self)
        return self

    def __exit__(self, *a):
        _bouwers.remove(self)
        return False


def _bouwer_voeg(obj, mode):
    """In een bouwer (with BuildPart/BuildSketch) komt een nieuwe vorm in het lichaam of de schets van die bouwer."""
    if not _bouwers or mode == Mode.PRIVATE:
        return obj
    plaatsen = [Location()]
    for b in _bouwers:
        if isinstance(b, Locations):
            plaatsen = [p * q for p in plaatsen for q in b.locs]
    bouwer = next((b for b in reversed(_bouwers) if isinstance(b, (BuildPart, BuildSketch))), None)
    if bouwer is None:
        return obj
    for loc in plaatsen:
        o = loc * obj
        if isinstance(bouwer, BuildSketch):
            if isinstance(o, Sketch):
                bouwer.sketch = bouwer.sketch + o if mode != Mode.SUBTRACT else bouwer.sketch - o
        elif isinstance(o, Part):
            p = bouwer.part
            if mode == Mode.SUBTRACT:
                bouwer.part = p - o
            elif mode == Mode.INTERSECT:
                bouwer.part = p & o
            elif mode == Mode.REPLACE:
                bouwer.part = o
            else:
                bouwer.part = p + o
    return obj


def _bouwer_part():
    b = next((b for b in reversed(_bouwers) if isinstance(b, BuildPart)), None)
    if b is None:
        raise Fout("geen lichaam (geef het als argument of gebruik BuildPart)")
    return b.part


def _bouwer_schets():
    b = next((b for b in reversed(_bouwers) if isinstance(b, BuildPart)), None)
    if b is None or getattr(b, "_schets", None) is None:
        raise Fout("geen schets (geef ze als argument of gebruik BuildSketch)")
    s = b._schets
    b._schets = None
    return s


def _bouwer_vervang(oud, nieuw):
    b = next((b for b in reversed(_bouwers) if isinstance(b, BuildPart)), None)
    if b is not None and b.part is oud:
        b.part = nieuw
    return nieuw


# ------------------------------------------------------------------ recept -> script
def als_script(model_json):
    """Een model (JSON-bouwboom) als build123d-script voor concrete; uitvoeren geeft hetzelfde model."""
    m = _json.loads(model_json)
    naam = m.get("naam", "model")
    par = m.get("parameters", {})
    bereik = m.get("bereik", {})
    boom = m.get("boom", [])
    regels = ["from concrete import *", ""]
    if bereik:
        regels.append("@parameters(" + ", ".join(f"{k}=({_getal(v[0])}, {_getal(v[1])})" for k, v in bereik.items())
                      + ")")
    else:
        regels.append("@parameters()")
    regels.append(f"def {naam}(" + ", ".join(f"{k}={_getal(v)}" for k, v in par.items()) + "):")

    def w(x):
        if isinstance(x, str) and x.startswith("="):
            return x[1:]
        if isinstance(x, str):
            return repr(x)
        return _getal(x)

    def p(v):
        return "(" + ", ".join(w(x) for x in v) + ")"

    MIN3 = "align=(Align.MIN, Align.MIN, Align.MIN)"
    BODEM = "align=(Align.CENTER, Align.CENTER, Align.MIN)"
    ROT = {"x": "Rot(0, 90, 0) * ", "y": "Rot(-90, 0, 0) * ", "z": ""}
    for i, op in enumerate(m["ops"]):
        info = boom[i] if i < len(boom) else {}
        n = info.get("naam", "")
        refs = info.get("verwijzingen", [])
        soort = op[0]
        vorm = op[1] if len(op) > 1 and isinstance(op[1], list) else None
        expr = None
        if soort in ("basis", "plus", "min", "snij") and vorm and vorm[0] == "box":
            expr = f"Pos{p(vorm[1])} * Box({', '.join(w(x) for x in vorm[2])}, {MIN3}, label={n!r})"
        elif soort in ("basis", "plus", "min", "snij") and vorm and vorm[0] in ("cyl", "kegel") and \
                isinstance(vorm[-1], str):
            r = ", ".join(w(x) for x in vorm[2:-1])
            f = "Cylinder" if vorm[0] == "cyl" else "Cone"
            expr = f"Pos{p(vorm[1])} * {ROT[vorm[-1]]}{f}({r}, {BODEM}, label={n!r})"
        elif soort in ("basis", "plus", "min", "snij") and vorm and vorm[0] == "bol":
            expr = f"Pos{p(vorm[1])} * Sphere({w(vorm[2])}, label={n!r})"
        if expr is not None:
            if soort == "basis":
                regels.append(f"    deel = {expr}")
            else:
                teken = {"plus": "+", "min": "-", "snij": "&"}[soort]
                regels.append(f"    deel {teken}= {expr}")
            continue
        if soort in ("afschuin", "afrond") and refs and not isinstance(op[2], dict):
            f = "chamfer" if soort == "afschuin" else "fillet"
            regels.append(f"    deel = {f}(deel.edges({', '.join(repr(r) for r in refs)}), {w(op[2])}, label={n!r})")
            continue
        if i == 0:
            regels.append(f"    deel = bewerking(Part(), {n!r}, {_json.dumps(op)!r}, {refs!r})")
        else:
            regels.append(f"    deel = bewerking(deel, {n!r}, {_json.dumps(op)!r}, {refs!r})")
    regels.append("    return deel")
    regels.append("")
    return "\n".join(regels) + "\n"
