import numpy as np

from .dft import get_grad, get_n_total, get_phi, orth
from .energies import get_E
from .xc import lda_c_chachiyo, lda_x


def scf_step(scf):
    """Perform one SCF step for a DFT calculation."""
    scf.Y = orth(scf.op, scf.W)
    scf.n = get_n_total(scf.atoms, scf.op, scf.Y)
    scf.phi = get_phi(scf.op, scf.n)
    x, c = lda_x(scf.n), lda_c_chachiyo(scf.n)
    scf.exc = x[0] + c[0]
    scf.vxc = x[1] + c[1]
    return get_E(scf)


def _energy_at(scf, W):
    scf.W = W
    return scf_step(scf)


def _precondition(atoms, g):
    """Kinetic energy preconditioning: scale gradient by 1/(1 + G²/(2*Ecut))."""
    K = 1.0 / (1.0 + atoms.G2c[:, None] / (2.0 * atoms.ecut))
    return K * g


def _line_search_grad(E, g, d, alpha0, W0, scf):
    """Quadratic line search using the directional derivative (1 energy evaluation)."""
    slope = 2.0 * float(np.real(np.sum(np.conj(g) * d)))
    E1 = _energy_at(scf, W0 + alpha0 * d)
    c_fit = (E1 - E - slope * alpha0) / (alpha0 ** 2)
    if c_fit > 0:
        return float(np.clip(-slope / (2 * c_fit), 0.1 * alpha0, 10 * alpha0))
    return alpha0


def _line_search_two_point(E, d, alpha0, W0, scf):
    """Quadratic line search using two energy evaluations."""
    E1 = _energy_at(scf, W0 + alpha0 * d)
    E2 = _energy_at(scf, W0 + 2 * alpha0 * d)
    c_fit = (E2 - 2 * E1 + E) / (2 * alpha0 ** 2)
    b_fit = (E1 - E - c_fit * alpha0 ** 2) / alpha0
    if c_fit > 0:
        return float(np.clip(-b_fit / (2 * c_fit), 0.1 * alpha0, 10 * alpha0))
    return alpha0 if E1 <= E2 else 2 * alpha0


def cg(scf, Nit, etol=1e-6, alpha0=1e-4, precondition=True, line_search='grad'):
    """Fletcher-Reeves conjugate gradient with quadratic line search.

    line_search : 'grad' uses the directional derivative (1 energy eval per step),
                  'two_point' uses two energy evaluations.
    """
    Elist = []
    g_eff_prev = None
    d = None

    for i in range(Nit):
        E = scf_step(scf)
        Elist.append(E)
        print("Nit: {}  \tEtot: {:.6f} Eh".format(i + 1, E), end="\r")
        if i > 1 and abs(Elist[i - 1] - Elist[i]) < etol:
            print("\nSCF converged.")
            return E

        g = get_grad(scf.atoms, scf.op, scf.W, scf.phi, scf.vxc, scf.pot)
        g_eff = _precondition(scf.atoms, g) if precondition else g

        if g_eff_prev is None or d is None:
            d = -g_eff
        else:
            beta_fr = np.linalg.norm(g_eff) ** 2 / np.linalg.norm(g_eff_prev) ** 2
            d = -g_eff + beta_fr * d

        W0 = scf.W.copy()
        if line_search == 'two_point':
            alpha = _line_search_two_point(E, d, alpha0, W0, scf)
        else:
            alpha = _line_search_grad(E, g, d, alpha0, W0, scf)

        scf.W = W0 + alpha * d
        g_eff_prev = g_eff

    print("\nSCF not converged!")
    return scf_step(scf)


def sd(scf, Nit, etol=1e-6, beta=1e-5):
    """Steepest descent minimization algorithm.
    Thesis: List. 3.21
            Fig. 3.2
    """
    Elist = []

    for i in range(Nit):
        E = scf_step(scf)
        Elist.append(E)
        print("Nit: {}  \tEtot: {:.6f} Eh".format(i + 1, E), end="\r")
        if i > 1 and abs(Elist[i - 1] - Elist[i]) < etol:
            print("\nSCF converged.")
            return E
        g = get_grad(scf.atoms, scf.op, scf.W, scf.phi, scf.vxc, scf.pot)
        scf.W = scf.W - beta * g
    print("\nSCF not converged!")
    return E
