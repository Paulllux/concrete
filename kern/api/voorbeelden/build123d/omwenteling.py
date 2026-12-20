from build123d import *

profiel = Plane.XZ * Polygon((0, 0), (30, 0), (30, 10), (10, 30), (0, 30))
resultaat = revolve(profiel, Axis.Z)
