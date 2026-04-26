"""Compare SD vs CG optimizer on H2 and H2O."""

import time

from simpledft import Atoms, SCF

CELL = 16.0
ECUT = 16.0
GRID = [60, 60, 60]

systems = {
    'H2': Atoms(
        ['H', 'H'],
        [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]],
        CELL, ECUT, [1, 1], GRID, [2],
    ),
    'H2O': Atoms(
        ['O', 'H', 'H'],
        [[0.0, 0.0, 0.0], [1.431, 0.0, 1.108], [-1.431, 0.0, 1.108]],
        CELL, ECUT, [8, 1, 1], GRID, [2, 2, 2, 2, 2],
    ),
}

runs = [
    ('sd', dict()),
    ('cg', dict(precondition=False, line_search='two_point', beta_formula='fr')),
    ('cg', dict(precondition=True,  line_search='two_point', beta_formula='fr')),
    ('cg', dict(precondition=False, line_search='grad',      beta_formula='fr')),
    ('cg', dict(precondition=True,  line_search='grad',      beta_formula='fr')),
    ('cg', dict(precondition=False, line_search='grad',      beta_formula='pr')),
    ('cg', dict(precondition=True,  line_search='grad',      beta_formula='pr')),
]

for name, atoms in systems.items():
    print(f"\n--- {name} ---")
    for method, kwargs in runs:
        t0 = time.time()
        E = SCF(atoms).run(method=method, **kwargs)
        if method == 'sd':
            label = 'SD'
        else:
            label = 'CG (precond={}, ls={}, beta={})'.format(
                kwargs['precondition'], kwargs['line_search'], kwargs['beta_formula'])
        print(f"{label}  E = {E:.6f} Eh  time = {time.time() - t0:.1f}s")
