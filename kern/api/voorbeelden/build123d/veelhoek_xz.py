from build123d import *

pts = [(0, 0), (40, 0), (40, 10), (10, 30), (0, 30)]
resultaat = extrude(Plane.XZ * Polygon(*pts), amount=15)
