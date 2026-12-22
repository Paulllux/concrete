from build123d import *

length, width, thickness = 80.0, 60.0, 10.0
result = Part() + Box(length, width, thickness)
result = chamfer(result.edges().group_by(Axis.Z)[-1], length=4)
result = fillet(result.edges().filter_by(Axis.Z), radius=5)
