"""A manhole: box with walls and floor, two round openings, chamfered top edge and haunches inside.
Build123d style on our own kernel; every size stays a parameter of the model."""
from concrete import *


@parameters(L=(800, 6000), B=(800, 6000), H=(500, 5000), wall=(80, 400), floor=(80, 400))
def manhole(L=2000, B=1500, H=1800, wall=150, floor=150, r1=250, z1=900, r2=200, z2=900, slanted=30, vout=100):
    part = Pos(0, 0, 0) * Box(L, B, H, align=(Align.MIN,) * 3, label="manhole")
    part -= Pos(wall, wall, floor) * Box(L - 2*wall, B - 2*wall, H, align=(Align.MIN,) * 3, label="inside")
    part -= Pos(-10, B/2, z1) * Rot(0, 90, 0) * Cylinder(r1, wall + 20, align=(Align.CENTER, Align.CENTER, Align.MIN), label="hole1")
    part -= Pos(L/2, -10, z2) * Rot(-90, 0, 0) * Cylinder(r2, wall + 20, align=(Align.CENTER, Align.CENTER, Align.MIN), label="hole2")
    part = chamfer(part.edges("manhole/top|manhole/*"), slanted)
    part = chamfer(part.edges("inside/bottom|inside/*"), vout)
    return part


if __name__ == "__main__":
    p = manhole()
    print(p.volume, len(p.face_names))
