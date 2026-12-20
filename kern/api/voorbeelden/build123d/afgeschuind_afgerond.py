from build123d import *

length, width, thickness = 80.0, 60.0, 10.0
resultaat = Part() + Box(length, width, thickness)
resultaat = chamfer(resultaat.edges().group_by(Axis.Z)[-1], length=4)
resultaat = fillet(resultaat.edges().filter_by(Axis.Z), radius=5)
