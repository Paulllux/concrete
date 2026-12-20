from build123d import *

doos = Box(50, 40, 30)
resultaat = offset(doos, amount=-3, openings=doos.faces().sort_by(Axis.Z)[-1])
