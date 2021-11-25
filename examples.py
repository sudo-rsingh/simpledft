'''
Example calculations for the simple DFT code, including H, He, and H2.
References for the DFT++ formulation: https://doi.org/10.1016/s0010-4655(00)00072-2
Source code annotations are references to my master thesis: dx.doi.org/10.13140/RG.2.2.27958.42568/1
'''
import numpy as np

from simpledft import Atoms, Hamiltonian


def main(atoms, Nit=1001):
    etot = Hamiltonian(atoms).scf(Nit)
    print('Etot({}) = {:.6f} Eh'.format(atoms.atom, etot))
    return


if __name__ == '__main__':
    H = Atoms(['H'], np.array([[0, 0, 0]]), 16, 16, np.array([1]), np.array([60, 60, 60]), np.array([1]), 1)
    main(H)
    # Outout:   Etot(['H']) = -0.439496 Eh

    He = Atoms(['He'], np.array([[0, 0, 0]]), 16, 16, np.array([2]), np.array([60, 60, 60]), np.array([2]), 1)
    main(He)
    # Outout:   Etot(['He']) = -2.635366 Eh

    # Experimental geometry from CCCBDB: https://cccbdb.nist.gov/exp2x.asp?casno=1333740&charge=0
    H2 = Atoms(['H', 'H'], np.array([[0, 0, 0], [1.4, 0, 0]]), 16, 16, np.array([1, 1]), np.array([60, 60, 60]), np.array([2]), 1)
    main(H2)
    # Outout:   Etot(['H', 'H']) = -1.116800 Eh
