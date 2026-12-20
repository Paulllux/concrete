"""Een koker (doorlaat): rechthoekige buis met vouten in de vier binnenhoeken."""
from concrete import *


@parameters(breedte=(500, 5000), hoogte=(500, 4000), wand=(150, 400), lengte=(500, 3000), vout=(0, 400))
def koker(breedte=2000, hoogte=1500, wand=200, lengte=1000, vout=200):
    deel = Box(breedte + 2*wand, lengte, hoogte + 2*wand, label="koker")
    deel -= Box(breedte, lengte + 20, hoogte, label="opening")
    return chamfer(deel.edges("opening/*|opening/*"), vout, label="vouten")
