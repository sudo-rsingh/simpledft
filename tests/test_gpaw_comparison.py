"""
Atomization energy comparison: simpledft vs GPAW for small atoms.

Both use LDA and a plane-wave basis in a cubic periodic cell.
  simpledft : Slater exchange + Chachiyo correlation, all-electron Coulomb potential
  GPAW      : LDA (PW92 correlation), PAW method
"""

import numpy as np
from ase import Atoms as AseAtoms
from ase.units import Bohr, Hartree
from gpaw import GPAW, PW

from simpledft import Atoms, SCF

CELL = 16.0        # Bohr
ECUT = 16.0        # Hartree
GRID = [60, 60, 60]


def sdft_energy(atom, pos, Z, f):
    """Total energy in Hartree from simpledft."""
    return SCF(Atoms(atom, pos, CELL, ECUT, Z, GRID, f)).run()


def gpaw_energy(symbols, pos_bohr):
    """Total energy in Hartree from GPAW (LDA, plane-wave, same cell/cutoff)."""
    a_ang = CELL * Bohr
    mol = AseAtoms(symbols, positions=np.atleast_2d(pos_bohr) * Bohr,
                   cell=[a_ang, a_ang, a_ang], pbc=True)
    mol.calc = GPAW(mode=PW(ECUT * Hartree), xc='LDA', spinpol=False,
                    symmetry='off', txt=None, convergence={'energy': 1e-7})

    ene = mol.get_potential_energy() / Hartree
    #ene = mol.get_potential_energy()
    return ene


def atomization(e_mol, e_atom, n=2):
    return e_mol - n * e_atom

pos = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]
e1 = sdft_energy(['H', 'H'], pos, [1, 1], [2])
e2 = gpaw_energy('H2', pos)

print(f"SDFT: {e1}")
print(f"GPAW: {e2}")
