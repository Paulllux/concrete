from build123d import *

resultaat = split(Box(50, 50, 50) - Cylinder(10, 60), bisect_by=Plane.XY, keep=Keep.TOP)
