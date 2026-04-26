"""Compare SD vs CG optimizer on H2."""

import time

from simpledft import Atoms, SCF

CELL = 16.0
ECUT = 16.0
GRID = [60, 60, 60]
pos = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]
atoms = Atoms(['H', 'H'], pos, CELL, ECUT, [1, 1], GRID, [2])

runs = [
    ('sd', dict()),
    ('cg', dict(precondition=False, line_search='two_point')),
    ('cg', dict(precondition=True,  line_search='two_point')),
    ('cg', dict(precondition=False, line_search='grad')),
    ('cg', dict(precondition=True,  line_search='grad')),
]

for method, kwargs in runs:
    t0 = time.time()
    E = SCF(atoms).run(method=method, **kwargs)
    if method == 'sd':
        label = 'SD'
    else:
        label = 'CG (precond={}, ls={})'.format(kwargs['precondition'], kwargs['line_search'])
    print(f"{label}  E = {E:.6f} Eh  time = {time.time() - t0:.1f}s")
