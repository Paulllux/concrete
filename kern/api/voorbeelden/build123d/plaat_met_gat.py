from build123d import *

length, width, thickness = 80.0, 60.0, 10.0
center_hole_dia = 22.0
resultaat = Box(length, width, thickness)
resultaat -= Cylinder(center_hole_dia / 2, height=thickness)
