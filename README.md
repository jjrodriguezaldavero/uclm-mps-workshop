# Quantum-Inspired Numerical Methods for Computational Mechanics

**Online Workshop — UCLM Solid Mechanics Group**  
*Juan José Rodríguez-Aldavero* (QuARC · IFF-CSIC)  
Joint work with *Ángel de la Rosa Velasco* (URJC) and *Juan José García-Ripoll* (QuARC · IFF-CSIC)

[![Preprint](https://img.shields.io/badge/arXiv-2611.06552-b31b1b.svg)](https://arxiv.org/abs/2611.06552)
[![SeeMPS](https://img.shields.io/badge/SeeMPS-arXiv:2601.16734-2B5B84.svg)](https://arxiv.org/abs/2601.16734)

---

## Live Notebooks (Run in Google Colab)

| Block | Notebook | Topic | Open in Colab |
|---|---|---|---|
| **1.2 · Practice** | [`notebooks/1_seemps_basics.ipynb`](notebooks/1_seemps_basics.ipynb) | Exact product state ($2^{40}$ points), SVD finite-precision trade-off, MPO derivative, and 2D/3D Tensor Cross-Interpolation (up to $1024^3$ = 8.6 GB) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jjrodriguezaldavero/uclm-mps-workshop/blob/main/notebooks/1_seemps_basics.ipynb) |
| **2.2 · Practice** | [`notebooks/2_parametric_mechanics.ipynb`](notebooks/2_parametric_mechanics.ipynb) | Cantilevered square elastic plate ($[0,1]^2$, clamped at $x=0$): **1.07 billion** 2+3D (5D) load configurations $(x_0, y_0, F)$ solved all at once (**2.20 TB** $\to$ **107 KB**) + interactive 3D sliders | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jjrodriguezaldavero/uclm-mps-workshop/blob/main/notebooks/2_parametric_mechanics.ipynb) |

## Slides

- Compiled presentation PDF: [`slides/workshop.pdf`](slides/workshop.pdf) (built with [Quarkfoil](https://github.com/juanjosegarciaripoll/quarkfoil) from [`slides/workshop.md`](slides/workshop.md)).

## Running Locally

Requires Python $\ge 3.12$ and [`uv`](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/jjrodriguezaldavero/uclm-mps-workshop.git
cd uclm-mps-workshop
uv sync
uv run jupyter lab
```

## References

- **Chebyshev–Galerkin MPS method:** J. J. Rodríguez-Aldavero, Á. de la Rosa Velasco, and J. J. García-Ripoll, *A Tensor-Network Chebyshev–Galerkin Method for Boundary-Value Problems in Computational Mechanics*, [arXiv:2611.06552](https://arxiv.org/abs/2611.06552) (2026).
- **SeeMPS library:** P. García-Molina, J. J. Rodríguez-Aldavero, J. Gidi, and J. J. García-Ripoll, *SeeMPS: A Python-based Matrix Product State and Tensor Train Library*, [arXiv:2601.16734](https://arxiv.org/abs/2601.16734) (2026) · [github.com/juanjosegarciaripoll/seemps2](https://github.com/juanjosegarciaripoll/seemps2).
- **Paper code & data:** [github.com/jjrodriguezaldavero/SeeMPS_Galerkin](https://github.com/jjrodriguezaldavero/SeeMPS_Galerkin) (a lightweight `seemps_galerkin` package is bundled in [`src/seemps_galerkin`](src/seemps_galerkin) for 1-click Colab execution).

## Acknowledgements

Thanks to **Prof. Rena C. Yu** and the **UCLM Solid Mechanics Group** for the invitation.  
This work received funding from the **EuroHPC Joint Undertaking** under the **QEC4QEA** project (Grant No. `101194322`), CSIC Interdisciplinary Thematic Platform on Quantum Technologies (PTI-QTEP+), and the State Research Agency through Project No. `PDC2022-133486-I00`.
