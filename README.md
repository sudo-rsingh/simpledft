![simpledft logo](https://gitlab.com/wangenau/simpledft/-/raw/main/logo/simpledft_logo.png)

# SimpleDFT
[![Version](https://img.shields.io/pypi/v/simpledft?color=b5123e&logo=python&logoColor=ed5168&label=Version)](https://pypi.org/project/simpledft)
[![Python](https://img.shields.io/pypi/pyversions/simpledft?color=b5123e&logo=python&logoColor=ed5168&label=Python)](https://www.python.org)
[![License](https://img.shields.io/badge/license-Apache2.0-b5123e?logo=python&logoColor=ed5168&label=License)](https://gitlab.com/wangenau/simpledft/-/blob/main/LICENSE)

SimpleDFT is a simple plane wave density functional theory (DFT) code.
It is a Python implementation of the [DFT++](https://arxiv.org/abs/cond-mat/9909130) pragmas proposed by Thomas Arias et al.
Also, it serves as the minimalistic prototype for the [eminus](https://gitlab.com/wangenau/eminus) code,
which was introduced in the [master thesis](https://www.researchgate.net/publication/356537762_Domain-averaged_Fermi_holes_A_self-interaction_correction_perspective) of Wanja Timm Schulze to explain theory and software development compactly.
There is also a version written in Julia, called [SimpleDFT.jl](https://gitlab.com/wangenau/simpledft.jl).

**Note: From version 2.0 on, the implementation will slightly deviate from the master thesis to be in line with eminus.**

| SimpleDFT | Description |
| --------- | ----------- |
| Language | Python 3 |
| License | Apache 2.0 |
| Dependencies | Only NumPy |
| Basis set| Plane waves (PW) |
| DFT | Restricted Kohn-Sham (RKS) |

## Installation
The package and all necessary dependencies can be installed using pip

```terminal
pip install simpledft
```

## Examples
Example calculations, i.e., the H atom, He atom, and H2 molecule can be executed with

```terminal
python examples.py
```

## Optimizer performance

Benchmark on H2 (CELL=16 Bohr, ECUT=16 Ha, GRID=60³), convergence threshold 1e-6 Ha.

| Method                                          | Iterations | Wall time | Energy (Ha) |
| ----------------------------------------------- | ---------: | --------: | ----------: |
| SD                                              | 169        | 12.3 s    | −1.113968   |
| CG (precond=False, ls=two_point, beta=fr)       | 46         | 7.7 s     | −1.113984   |
| CG (precond=True,  ls=two_point, beta=fr)       | 36         | 6.0 s     | −1.113985   |
| CG (precond=False, ls=grad,      beta=fr)       | 31         | 3.8 s     | −1.113985   |
| CG (precond=True,  ls=grad,      beta=fr)       | 24         | 2.9 s     | −1.113985   |
| CG (precond=False, ls=grad,      beta=pr)       | 29         | 3.5 s     | −1.113985   |
| CG (precond=True,  ls=grad,      beta=pr)       | 22         | 2.7 s     | −1.113986   |

Use `SCF(atoms).run(method='cg')` to select the conjugate gradient optimizer.

## Simplifications
This code is about implementing plane wave DFT as simple as possible, while still being general.
To classify the shortcomings from a fully-fletched DFT code, the most important simplifications are listed below
* Restricted Kohn-Sham DFT only, no open-shell systems
* LDA only, no functionals using gradients
* All-electron Coulomb potential, no pseudopotentials to only treat valence electrons
* Gamma-point only, no band paths
* Steepest descent and conjugate gradient minimizations

## Citation

A supplementary paper for [eminus](https://gitlab.com/wangenau/eminus) is available on on [SoftwareX](https://www.sciencedirect.com/science/article/pii/S2352711025000020). The following BibTeX key can be used

```terminal
@Article{Schulze2025,
  author  = {Schulze, Wanja Timm and Schwalbe, Sebastian and Trepte, Kai and Gr\"afe, Stefanie},
  title   = {{eminus} --- Pythonic electronic structure theory},
  year    = {2025},
  doi     = {10.1016/j.softx.2025.102035},
  issn    = {2352-7110},
  journal = {SoftwareX},
  pages   = {102035},
  volume  = {29},
}
```
