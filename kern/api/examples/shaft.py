"""A shaft with floor and a cover with manhole; the top edge of the cover filleted."""
from concrete import *

LOWER = (Align.CENTER, Align.CENTER, Align.MIN)


@parameters(diameter=(600, 3000), wall=(100, 300), height=(500, 5000), lid=(100, 400), manhole=(400, 1000))
def shaft(diameter=1000, wall=120, height=1500, floor=150, lid=200, overhang=50, manhole=625, rounding=20):
    part = Cylinder(diameter/2 + wall, height, align=LOWER, label="schacht")
    part -= Pos(0, 0, floor) * Cylinder(diameter/2, height, align=LOWER, label="binnen")
    part += Pos(0, 0, height) * Cylinder(diameter/2 + wall + overhang, lid, align=LOWER, label="deksel")
    part -= Pos(diameter/2 - manhole/2 - 50, 0, height - 10) * Cylinder(manhole/2, lid + 20, align=LOWER, label="mangat")
    return fillet(part.edges("deksel/boven|deksel/wand"), rounding, label="rand")
