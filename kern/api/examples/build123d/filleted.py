from build123d import *

length, width, thickness = 80.0, 60.0, 10.0
result = Box(length, width, thickness)
result = fillet(result.edges().filter_by(Axis.Z), radius=5)
