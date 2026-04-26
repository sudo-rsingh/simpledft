"""
Speed comparison: simpledft (fastest config) vs GPAW for H2O.

simpledft : CG, kinetic energy preconditioning, grad line search, FR beta,
            all-electron Coulomb potential, Slater + Chachiyo LDA
GPAW      : LDA (PW92), PAW method
"""

import time

import numpy as np
from ase import Atoms as AseAtoms
from ase.units import Bohr, Hartree
from gpaw import GPAW, PW

from simpledft import Atoms, SCF

CELL = 16.0   # Bohr
ECUT = 16.0   # Hartree
GRID = [60, 60, 60]

# H2O geometry: O-H bond 1.81 Bohr, angle 104.5 deg
POS = [[0.0, 0.0, 0.0], [1.431, 0.0, 1.108], [-1.431, 0.0, 1.108]]

# --- SimpleDFT ---
t0 = time.time()
atoms = Atoms(['O', 'H', 'H'], POS, CELL, ECUT, [8, 1, 1], GRID, [2, 2, 2, 2, 2])
E_sdft = SCF(atoms).run(method='cg', precondition=True, line_search='grad', beta_formula='fr')
t_sdft = time.time() - t0

# --- GPAW ---
t0 = time.time()
a_ang = CELL * Bohr
mol = AseAtoms('OH2', positions=np.array(POS) * Bohr,
               cell=[a_ang, a_ang, a_ang], pbc=True)
mol.calc = GPAW(mode=PW(ECUT * Hartree), xc='LDA', spinpol=False,
                symmetry='off', txt=None, convergence={'energy': 1e-7})
E_gpaw = mol.get_potential_energy() / Hartree
t_gpaw = time.time() - t0

print(f"{'Code':<10} {'Energy (Ha)':>14}  {'Time':>8}")
print("-" * 36)
print(f"{'SimpleDFT':<10} {E_sdft:>14.6f}  {t_sdft:>7.1f}s")
print(f"{'GPAW':<10} {E_gpaw:>14.6f}  {t_gpaw:>7.1f}s")
print(f"\nGPAW is {t_sdft / t_gpaw:.1f}x faster than SimpleDFT")
