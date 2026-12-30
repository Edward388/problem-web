import sys; sys.path.insert(0, sys.argv[1])
from ringA import Ring, margin
from grid import points
for P in points():
    R = Ring(P); xs = R.equilibrium(); print(P['idx'], P['m'], P['d'], round(margin(R, xs), 4))
