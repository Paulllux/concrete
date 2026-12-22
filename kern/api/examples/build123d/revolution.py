from build123d import *

profile = Plane.XZ * Polygon((0, 0), (30, 0), (30, 10), (10, 30), (0, 30))
result = revolve(profile, Axis.Z)
