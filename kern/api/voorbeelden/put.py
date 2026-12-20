"""Een put: bak met wanden en bodem, twee ronde openingen, afgeschuinde bovenrand en vouten binnen.
Build123d-stijl op de eigen kern; elke maat blijft een parameter van het model."""
from concrete import *


@parameters(L=(800, 6000), B=(800, 6000), H=(500, 5000), wand=(80, 400), bodem=(80, 400))
def put(L=2000, B=1500, H=1800, wand=150, bodem=150, r1=250, z1=900, r2=200, z2=900, schuin=30, vout=100):
    deel = Pos(0, 0, 0) * Box(L, B, H, align=(Align.MIN,) * 3, label="put")
    deel -= Pos(wand, wand, bodem) * Box(L - 2*wand, B - 2*wand, H, align=(Align.MIN,) * 3, label="binnen")
    deel -= Pos(-10, B/2, z1) * Rot(0, 90, 0) * Cylinder(r1, wand + 20, align=(Align.CENTER, Align.CENTER, Align.MIN), label="gat1")
    deel -= Pos(L/2, -10, z2) * Rot(-90, 0, 0) * Cylinder(r2, wand + 20, align=(Align.CENTER, Align.CENTER, Align.MIN), label="gat2")
    deel = chamfer(deel.edges("put/boven|put/*"), schuin)
    deel = chamfer(deel.edges("binnen/onder|binnen/*"), vout)
    return deel


if __name__ == "__main__":
    p = put()
    print(p.volume, len(p.vlaknamen))
