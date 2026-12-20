from build123d import *

length, width, thickness = 80.0, 60.0, 10.0
resultaat = Box(length, width, thickness)
resultaat = fillet(resultaat.edges().filter_by(Axis.Z), radius=5)
