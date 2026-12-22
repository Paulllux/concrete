"""A culvert: rectangular tube with haunches in the four inner corners."""
from concrete import *


@parameters(width=(500, 5000), height=(500, 4000), wall=(150, 400), length=(500, 3000), vout=(0, 400))
def culvert(width=2000, height=1500, wall=200, length=1000, vout=200):
    part = Box(width + 2*wall, length, height + 2*wall, label="culvert")
    part -= Box(width, length + 20, height, label="opening")
    return chamfer(part.edges("opening/*|opening/*"), vout, label="haunches")
