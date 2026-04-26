"""Compare SD vs CG optimizer on H2."""

import time

from simpledft import Atoms, SCF

CELL = 16.0
ECUT = 16.0
GRID = [60, 60, 60]
pos = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]
atoms = Atoms(['H', 'H'], pos, CELL, ECUT, [1, 1], GRID, [2])

for method in ('sd', 'cg'):
    t0 = time.time()
    E = SCF(atoms).run(method=method)
    print(f"{method.upper()}  E = {E:.6f} Eh  time = {time.time() - t0:.1f}s")
