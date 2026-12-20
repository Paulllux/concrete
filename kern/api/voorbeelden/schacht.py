"""Een schacht met bodem en een deksel met mangat; de bovenrand van het deksel afgerond."""
from concrete import *

ONDER = (Align.CENTER, Align.CENTER, Align.MIN)


@parameters(diameter=(600, 3000), wand=(100, 300), hoogte=(500, 5000), deksel=(100, 400), mangat=(400, 1000))
def schacht(diameter=1000, wand=120, hoogte=1500, bodem=150, deksel=200, overstek=50, mangat=625, rond=20):
    deel = Cylinder(diameter/2 + wand, hoogte, align=ONDER, label="schacht")
    deel -= Pos(0, 0, bodem) * Cylinder(diameter/2, hoogte, align=ONDER, label="binnen")
    deel += Pos(0, 0, hoogte) * Cylinder(diameter/2 + wand + overstek, deksel, align=ONDER, label="deksel")
    deel -= Pos(diameter/2 - mangat/2 - 50, 0, hoogte - 10) * Cylinder(mangat/2, deksel + 20, align=ONDER, label="mangat")
    return fillet(deel.edges("deksel/boven|deksel/wand"), rond, label="rand")
