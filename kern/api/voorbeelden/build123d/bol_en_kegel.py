from build123d import *

resultaat = Cylinder(20, 30) + Pos(0, 0, 15) * Sphere(20) - Pos(0, 0, -15) * Cone(10, 0, 20)
