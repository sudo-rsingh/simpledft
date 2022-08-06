import numpy as np


def lda_slater_x(n, alpha=2 / 3):
    '''Slater exchange functional (spin-paired).
    Thesis: Eq. 2.11
    '''
    rs = (3 / (4 * np.pi * n))**(1 / 3)

    f = -9 / 8 * (3 / (2 * np.pi))**(2 / 3)

    ex = f * alpha / rs
    vx = 4 / 3 * ex
    return ex, vx


def lda_chachiyo_c(n):
    '''Chachiyo parametrization of the correlation functional (spin-paired).'''
    rs = (3 / (4 * np.pi * n))**(1 / 3)

    a = (np.log(2) - 1) / (2 * np.pi**2)
    b = 20.4562557

    ec = a * np.log(1 + b / rs + b / rs**2)
    vc = ec + a * b * (2 + rs) / (3 * (b + b * rs + rs**2))
    return ec, vc
