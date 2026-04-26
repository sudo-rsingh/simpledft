from .dft import orth
from .energies import get_Eewald
from .minimizer import cg, sd
from .operators import PWBasis
from .potentials import coulomb
from .utils import pseudo_uniform


class SCF:
    """SCF class to handle direct minimizations."""

    def __init__(self, atoms):
        self.atoms = atoms
        self.op = PWBasis(atoms)
        self.pot = coulomb(self.atoms, self.op)
        self._init_W()

    def run(self, Nit=1001, etol=1e-6, method='sd', precondition=True, line_search='grad', beta_formula='fr'):
        """Run the self-consistent field (SCF) calculation.

        method       : 'sd' for steepest descent, 'cg' for conjugate gradient
        precondition : apply kinetic energy preconditioning (CG only)
        line_search  : 'grad' (1 energy eval) or 'two_point' (2 energy evals) (CG only)
        beta_formula : 'fr' for Fletcher-Reeves, 'pr' for Polak-Ribiere (CG only)
        """
        self.Eewald = get_Eewald(self.atoms)
        if method == 'cg':
            return cg(self, Nit, etol, precondition=precondition, line_search=line_search, beta_formula=beta_formula)
        return sd(self, Nit, etol)

    def _init_W(self, seed=1234):
        """Generate random initial-guess coefficients as starting values.
        Thesis: List. 3.18
        """
        W = pseudo_uniform((len(self.atoms.G2c), self.atoms.Nstate), seed)
        self.W = orth(self.op, W)
