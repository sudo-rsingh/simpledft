"""Demonstrate the benefit of next_fast_len grid snapping on FFT performance."""

import time

from simpledft import Atoms, SCF

CELL = 16.0
ECUT = 16.0
pos = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]

grids = [
    [59, 59, 59],   # prime -> snapped to [60, 60, 60]
    [60, 60, 60],   # already fast
    [61, 61, 61],   # prime -> snapped to [63, 63, 63]
    [63, 63, 63],   # already fast
]

for grid in grids:
    atoms = Atoms(['H', 'H'], pos, CELL, ECUT, [1, 1], grid, [2])
    t0 = time.time()
    E = SCF(atoms).run(method='cg', precondition=True)
    print(f"grid {grid} -> snapped to {atoms.s}  E = {E:.6f} Eh  time = {time.time() - t0:.1f}s")
