from build123d import *

box = Box(50, 40, 30)
result = offset(box, amount=-3, openings=box.faces().sort_by(Axis.Z)[-1])
