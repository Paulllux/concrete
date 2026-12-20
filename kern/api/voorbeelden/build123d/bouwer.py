from build123d import *

with BuildPart() as ex:
    Box(80, 60, 10)
    with Locations((20, 10, 0), (-20, -10, 0)):
        Cylinder(5, 10, mode=Mode.SUBTRACT)
    fillet(ex.edges().group_by(Axis.Z)[-1].filter_by(GeomType.LINE), radius=2)
resultaat = ex.part
