---
title: "Quantum-Inspired Numerical Methods for Computational Mechanics"
subtitle: "From Quantum States to Linear Elasticity using Tensor Networks"
author: Juan José Rodríguez-Aldavero
event: UCLM Solid Mechanics Seminar · Online Workshop
aspect-ratio: "16:9"
theme: scientific-light
bibliography: references.bib
assets:
  figures: figures
defaults:
  footer: "Quantum-Inspired Numerical Methods · UCLM Workshop"
---

# Title {.layout-free}

::: overlay {#bg type="image" x="0" y="0" w="100" h="100" z="-1" locked="true"}
![](figures/title_bg.png){fit=cover}
:::

::: overlay {#logo-quarc type="image" x="7" y="3.5" w="33" h="10.5" z="10"}
![](figures/logo_quarc.svg){fit=contain}
:::

::: overlay {#logo-urjc type="image" x="43" y="4" w="16" h="9" z="10"}
![](figures/logo_urjc.png){fit=contain}
:::

::: overlay {#logo-uclm type="image" x="64" y="4" w="16" h="9" z="10"}
![](figures/logo_uclm.png){fit=contain}
:::

::: overlay {#title-box type="markdown" x="5" y="20" w="85" h="20" z="10" font-size="0.80em"}
# Quantum-Inspired Numerical Methods
# for Computational Mechanics
:::

::: overlay {#subtitle-box type="markdown" x="5" y="36" w="85" h="12" z="10" font-size="1.05em"}
*From Quantum Computing to Linear Elasticity using Tensor Networks*  
*A hands-on introduction to SeeMPS*
:::

::: overlay {#meta-box type="markdown" x="5" y="64" w="44" h="30" z="10" font-size="0.92em"}
**Juan José Rodríguez-Aldavero**  
Quantum Advanced Research Center (QuARC)
Institute of Fundamental Physics (IFF-CSIC)

Joint work with **Ángel de la Rosa Velasco** (URJC)  
and **Juan José García-Ripoll** (QuARC · IFF-CSIC)

UCLM Solid Mechanics Group · Online Workshop  
December 18, 2026
:::

---

## Outline {.layout-free}

::: overlay {#roadmap-title type="markdown" x="5" y="5" w="90" h="10" z="10"}
## Outline
:::

::: overlay {#bar1-bg type="shape" shape="rectangle" x="5" y="18" w="90" h="16" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1"}
:::
::: overlay {#bar1-acc type="shape" shape="rectangle" x="5" y="18" w="1.0" h="16" z="2" fill="#2B5B84" stroke="none"}
:::
::: overlay {#bar1-txt type="markdown" x="8.5" y="20.5" w="84" h="11.5" z="10" font-size="0.93em"}
**1.1 · Theory — Quantum Computing & Quantum-Inspired Compression**  
Why high dimensions hit a memory wall, how quantum states encode exponentially large vectors, and how tensor networks (MPS/MPO) compress them classically and efficiently.
:::

::: overlay {#bar2-bg type="shape" shape="rectangle" x="5" y="36.5" w="90" h="16" z="1" fill="#ECF8F6" stroke="#B2DDD7" stroke-width="1"}
:::
::: overlay {#bar2-acc type="shape" shape="rectangle" x="5" y="36.5" w="1.0" h="16" z="2" fill="#1A8A7D" stroke="none"}
:::
::: overlay {#bar2-txt type="markdown" x="8.5" y="39" w="84" h="11.5" z="10" font-size="0.93em"}
**1.2 · Practice — Hands-on with SeeMPS** *(`1_seemps_basics.ipynb`)*  
Introduction to our Python library: SVD compression, finite-precision compressed MPS/MPO algebra, and loading arbitrary multivariate functions using TCI.
:::

::: overlay {#bar3-bg type="shape" shape="rectangle" x="5" y="55" w="90" h="16" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1"}
:::
::: overlay {#bar3-acc type="shape" shape="rectangle" x="5" y="55" w="1.0" h="16" z="2" fill="#2B5B84" stroke="none"}
:::
::: overlay {#bar3-txt type="markdown" x="8.5" y="57.5" w="84" h="11.5" z="10" font-size="0.93em"}
**2.1 · Theory — Spectral PDEs & Parametric (all-at-once) Solutions** *(`arXiv:2611.06552`)*  
Formulating the linear elasticity coupled PDE via Chebyshev–Galerkin as an MPS/MPO system, solving millions of designs at once with tensor network solvers (DMRG / AMEn), and benchmarks.
:::

::: overlay {#bar4-bg type="shape" shape="rectangle" x="5" y="73.5" w="90" h="16" z="1" fill="#ECF8F6" stroke="#B2DDD7" stroke-width="1"}
:::
::: overlay {#bar4-acc type="shape" shape="rectangle" x="5" y="73.5" w="1.0" h="16" z="2" fill="#1A8A7D" stroke="none"}
:::
::: overlay {#bar4-txt type="markdown" x="8.5" y="76" w="84" h="11.5" z="10" font-size="0.93em"}
**2.2 · Practice — Parametric Linear Elasticity Live Demo** *(`2_parametric_mechanics.ipynb`)*  
Solving an elastic plate for thousands of load positions all-at-once with our method, interactive exploration, and benchmarks.
:::

---

# 1.1 · Theory {.layout-free}

::: overlay {#div1-acc type="shape" shape="rectangle" x="5" y="23" w="0.9" h="50" z="2" fill="#2B5B84" stroke="none"}
:::

::: overlay {#div1-tag type="markdown" x="8.5" y="22" w="40" h="8" z="10" font-size="0.95em" color="#2B5B84"}
**BLOCK 1.1 · THEORY**
:::

::: overlay {#div1-title type="markdown" x="8.5" y="31" w="42" h="28" z="10" font-size="0.68em"}
# Quantum Computing & Quantum-Inspired Compression
:::

::: overlay {#div1-sub type="markdown" x="8.5" y="61" w="41" h="14" z="10" font-size="0.95em" color="#475569"}
*From $2^n$ quantum amplitudes to $n$ qubits and their classical tensor-network representation*
:::

::: overlay {#div1-img type="image" x="53" y="0" w="47" h="100" z="1"}
![](figures/quantum_computer.jpg){fit=cover focus="50 45"}
:::

::: overlay {#div1-credit type="markdown" x="5" y="91" w="46" h="7" z="10" font-size="0.52em" color="#64748B"}
Image: Quantum Spain (`quantumspain-project.es/wp-content/uploads/2025/04/Ordenador-Cuantico_Quantum-Spain_4-scaled.jpg`)
:::

---

## The curse of dimensionality {.layout-1-1 columns="42 58"}

::: left {font-size="0.78em"}
### Discretization = linear algebra

FEM, FD, and spectral methods turn fields into **vectors** and PDEs into **matrices**: $A\,\mathbf{u} = \mathbf{b}$.

### Engineering goes beyond 3D

Design parameters and material properties ($E, \nu$), load positions, and uncertainty add extra coordinates: $\text{Memory} \sim N^d$.

- **3D linear elasticity** ($100^3$ modes): dense operator $\approx \mathbf{70\text{ TB}}$
- **Parametric / UQ** ($d \ge 6$): even one vector exceeds HPC memory
:::

::: right
![](figures/curse_dimensionality.svg){fit=contain}
:::

---

## The quantum promise: $n$ qubits, $2^n$ amplitudes {.layout-1-1 columns="45 55"}

::: left {font-size="0.74em"}
An $n$-qubit register holds $2^n$ complex amplitudes:

\[
|\psi\rangle = \sum_{s_1,\dots,s_n \in \{0,1\}} \psi_{s_1 s_2 \dots s_n}\, |s_1 s_2 \dots s_n\rangle
\]

- Up to normalization $\left(\sum |\psi|^2 = 1\right)$, $|\psi\rangle$ encodes an **arbitrary vector** of length $2^n$
- Every added qubit **doubles** the size: 50 qubits $\approx \mathbf{18\text{ PB}}$

### Polylogarithmic complexity

Quantum linear algebra operates on $N = 2^n$ unknowns with $\mathcal{O}(\mathrm{poly}\log N)$ qubits and gates—an **exponential compression**.
:::

::: right
![](figures/quantum_promise.svg){fit=contain}
:::

::: footer
Caveat: fault-tolerant quantum hardware is still emerging, and loading/reading classical data is not free.
:::

---

## Quantum entanglement & SVD {.layout-1-1 columns="47 53"}

::: left {font-size="0.64em"}
### Tensor notation & bipartition

Draw the $2^n$ amplitudes $\psi_{s_1\dots s_n}$ as an **$n$-leg tensor** (one leg per qubit $s_k \in \{0,1\}$). Grouping legs into $L=(s_1\dots s_k)$ and $R=(s_{k+1}\dots s_n)$ forms a matrix whose **singular-value decomposition (SVD)** is:

\[
\psi_{L,R} = \sum_{\alpha=1}^{\chi_k} \lambda_\alpha\, U_{L,\alpha}\, V_{\alpha,R}
\]

### Entanglement = singular-value decay

The singular values $\lambda_\alpha$ quantify the **entanglement** across the cut:

- **Unentangled (product state):** a single nonzero $\lambda_1$\
($\chi_k = 1$)
- **Weakly entangled:** $\lambda_\alpha$ decays rapidly\
(small effective rank $\chi_k$)
- **Strongly entangled:** flat spectrum, $\chi_k \sim 2^{n/2}$
:::

::: right
![](figures/svd_entanglement.svg){fit=contain}
:::

---

## Matrix-Product States {.layout-1-1 columns="46 54"}

::: left {font-size="0.65em"}
Repeating the SVD at every cut yields a chain of $n$ small tensors—a **Matrix-Product State (MPS)** [@verstraete2008; @oseledets2011]:

\[
\psi_{s_1\dots s_n} = \sum_{\alpha} A^{(1)}_{s_1,\alpha_1} A^{(2)}_{\alpha_1,s_2,\alpha_2} \cdots A^{(n)}_{\alpha_{n-1},s_n}
\]

- **Memory:** $2^n \to \mathcal{O}(n\,\chi^2)$\
($n=50, \chi=100$: **18 PB** $\to$ **8 MB**)
- **Born in quantum physics:** **DMRG (1992)** [@white1992] has simulated weakly entangled quantum systems (e.g. 1D spin chains) for decades
- **Natural bridge to quantum computing:** every MPS can be prepared on a quantum register efficiently
- **Classical heuristic:** captures polylogarithmic scaling for "weakly quantum" problems
:::

::: right
![](figures/mps_qtt_diagram.svg){fit=contain}
:::

::: footer
[1] Verstraete et al., *Adv. Phys.* 57 (2008) · [2] Oseledets, *SIAM J. Sci. Comput.* 33 (2011) · [3] White, *Phys. Rev. Lett.* 69 (1992)
:::

---

## Entanglement as a compass: classical vs. quantum {.layout-1-1 columns="44 56"}

::: left {font-size="0.67em"}
### Bounded $\chi$ → Classical MPS wins

- Tensor networks already scale **logarithmically** with $N = 2^n$
- Exponential memory savings on ordinary computers (laptops/workstations/HPC)
- **Baseline:** any robust quantum-advantage claim must beat classical tensor networks

### Exponential $\chi$ → Quantum regime?

- When $\chi \sim 2^n$, tensor-network compression breaks down
- This is where a **quantum computer might help**
- High entanglement is **necessary**, not sufficient (loading & readout still cost)
:::

::: right
![](figures/entanglement_compass.svg){fit=contain}
:::

---

## Functions as quantum states {.layout-1-1 columns="45 55"}

::: left {font-size="0.68em"}
Sample $f(x)$ on $N = 2^n$ grid points and write the index $j$ in **binary** [@khoromskij2011b]:

\[
j = \sum_{k=1}^{n} s_k\, 2^{\,n-k}, \qquad f(x_j) = \psi_{s_1 s_2 \dots s_n}
\]

- Each bit $s_k \in \{0,1\}$ "acts as a qubit" resolving one length scale:
  - $s_1$: coarsest split (left vs. right half)
  - $s_n$: finest grid spacing
- Multiple variables $f(x, y, \dots)$ simply concatenate qubit registers
- Physical fields (displacement, stress...) admit analogous MPS representations [@garcia2021]
:::

::: right
![](figures/quantics_dyadic.svg){fit=contain}
:::

::: footer
[4] Khoromskij, *Constr. Approx.* 34 (2011) · [5] García-Ripoll, *Quantum* 5, 431 (2021)
:::

---

## Smoothness $\approx$ low entanglement {.layout-1-1 columns="45 55"}

::: left {font-size="0.66em"}
Smooth functions have low entanglement and admit efficient MPS representations:

- **Exponential:** $e^{ax}$ is a product state ($\chi = 1$)
- **Polynomials:** degree $p \to \chi \le p + 1$
- **Noise:** $\chi \sim 2^n$ (no compression)

### Rigorous in 1D, empirical in high D

- **1D:** bounded MPS rank for smooth functions is **rigorously proven**
- **High D:** smooth fields **empirically** keep small $\chi$
- **Exponential compression:** $2^{40} \approx 10^{12}$ grid points of a smooth field fit in **a few KB**
:::

::: right
![](figures/smooth_vs_noise.svg){fit=contain}
:::

---

## Approximate MPS linear algebra {.layout-1-1 columns="44 56"}

::: left {font-size="0.65em"}
Matrices become **Matrix-Product Operators (MPOs)**.\
MPO and MPS admit algebraic operations:

| Operation | Exact bond dim. |
|---|---|
| Sum $A + B$ | $\chi_A + \chi_B$ |
| Hadamard $A \odot B$ | $\chi_A\,\chi_B$ |
| Matrix–vector $M A$ | $\chi_M\,\chi_A$ |
| Kronecker $A \otimes B$ | **free** ($\chi = 1$) |

### Finite-precision arithmetic

MPS + MPO form an **approximate linear-algebra framework** [@garcia2026]: SVD truncation drops singular values below tolerance $\varepsilon$.

- **Looser $\varepsilon$:** smaller $\chi$, less accurate and faster
- **Tighter $\varepsilon \to 0$:** larger $\chi$, exact but slower
:::

::: right
![](figures/qtt_operations.svg){fit=contain}
:::

::: footer
[6] García-Molina et al., *SeeMPS*, arXiv:2601.16734 (2026) · Diagrams: Rodríguez-Aldavero et al., arXiv:2611.06552 (2026)
:::

---

## MPS algorithms and the SeeMPS library {.layout-1-2 columns="47 53" rows="50 50"}

::: left {font-size="0.69em"}
#### Loading functions: Tensor Cross-Interpolation

Naive SVD needs all $2^n$ entries in memory.\
**TCI** [@oseledets2010cross] learns an MPS from a black-box function by querying $\mathcal{O}(n\,\chi^2)$ samples.

#### Solving linear systems: DMRG / AMEn

Solve $A\mathbf{x} = \mathbf{b}$ directly in compressed MPS/MPO form by optimizing **one core at a time** [@white1992; @dolgov2014]:

\[
\min_{\mathbf{x}\in\mathrm{MPS}} \|A\mathbf{x} - \mathbf{b}\|^2
\;\text{ or }\;
\min_{\mathbf{x}\in\mathrm{MPS}} \bigl(\tfrac{1}{2}\mathbf{x}^{\top} A\mathbf{x} - \mathbf{b}^{\top}\mathbf{x}\bigr)
\]

### SeeMPS (`pip install seemps`)

Our open-source Python/Cython library [@garcia2026] implementing **MPS-BLAS** (arithmetic) and **MPS-LAPACK** (TCI, DMRG, PDEs).
:::

::: top-right {font-size="0.54em"}
```python
import numpy as np
from seemps.state import MPS, Strategy, simplify

x = np.linspace(-1, 1, 2**20)
psi = MPS.from_vector(np.exp(-(x**2)), [2] * 20)
psi_c = simplify(psi, Strategy(tolerance=1e-8))
print(psi.max_bond_dimension(), "->",
      psi_c.max_bond_dimension())
```
:::

::: bottom-right
![](figures/dmrg_sweep.svg){fit=contain}
:::

::: footer
[3] White, *PRL* 69 (1992) · [6] García-Molina et al., arXiv:2601.16734 (2026) · [7] Oseledets & Tyrtyshnikov, *LAA* 432 (2010) · [8] Dolgov & Savostyanov, *SISC* 36 (2014)
:::

---

# 1.2 · Practice {.layout-free}

::: overlay {#div12-acc type="shape" shape="rectangle" x="5" y="13" w="0.9" h="74" z="2" fill="#0F766E" stroke="none"}
:::

::: overlay {#div12-tag type="markdown" x="8.5" y="12" w="48" h="7" z="10" font-size="0.92em" color="#0F766E"}
**BLOCK 1.2 · PRACTICE**
:::

::: overlay {#div12-title type="markdown" x="8.5" y="19.5" w="48" h="20" z="10" font-size="0.64em"}
# Hands-on Live Demo with SeeMPS
:::

::: overlay {#div12-sub type="markdown" x="8.5" y="38.5" w="48" h="7" z="10" font-size="0.82em" color="#475569"}
*Notebook:* `notebooks/1_seemps_basics.ipynb`
:::

::: overlay {#div12-list type="markdown" x="8.5" y="47.5" w="48" h="40" z="10" font-size="0.72em"}
1. **Exact product state ($\chi = 1$):** encode $e^{ax}$ on $2^{40} \approx 10^{12}$ points with 80 numbers.
2. **Finite-precision MPS / MPO algebra:** load via SVD, vary tolerance $\varepsilon$ ($\chi$ vs. error), and apply an MPO directly.
3. **Scaling up with TCI:** load 1D ($2^{40}$) and 2D ($2^{20}\times 2^{20}$) fields from adaptive samples.
:::

::: overlay {#div12-qrbox type="shape" shape="rectangle" x="63" y="18" w="30" h="53.3" z="1" fill="#F8FAFC" stroke="#94A3B8" stroke-width="2" rx="14"}
:::

::: overlay {#div12-qrtxt type="markdown" x="65" y="39" w="26" h="14" z="10" font-size="0.82em" color="#64748B" align="center"}
**QR PLACEHOLDER**  
*Workshop Repo & Colab*
:::

::: overlay {#div12-qrcap type="markdown" x="61" y="74" w="34" h="10" z="10" font-size="0.68em" color="#475569" align="center"}
Scan to follow along live in `notebooks/1_seemps_basics.ipynb`
:::

---

# 2.1 · Theory {.layout-free}

::: overlay {#div21-acc type="shape" shape="rectangle" x="5" y="23" w="0.9" h="50" z="2" fill="#2B5B84" stroke="none"}
:::

::: overlay {#div21-tag type="markdown" x="8.5" y="22" w="40" h="8" z="10" font-size="0.95em" color="#2B5B84"}
**BLOCK 2.1 · THEORY**
:::

::: overlay {#div21-title type="markdown" x="8.5" y="31" w="43" h="28" z="10" font-size="0.62em"}
# MPS Chebyshev–Galerkin Method for Linear Elasticity
:::

::: overlay {#div21-sub type="markdown" x="8.5" y="61" w="42" h="16" z="10" font-size="0.90em" color="#475569"}
*Spectral MPS method to evaluate millions of differential equations in a single solve & the bridge to quantum algorithms*
:::

::: overlay {#div21-img type="image" x="53" y="22" w="43" h="54" z="2"}
![](figures/cantilever_diagram.svg){fit=contain}
:::

::: overlay {#div21-ref type="markdown" x="5" y="91" w="85" h="6" z="10" font-size="0.54em" color="#64748B"}
Based on Rodríguez-Aldavero, de la Rosa Velasco & García-Ripoll, *arXiv:2611.06552* (2026)
:::

---

## Small-strain linear elasticity & weak form {.layout-1-1 columns="48 52"}

::: left {font-size="0.65em"}
### Boundary-value problem

For displacement $\mathbf{u}(\mathbf{x})$ with heterogeneous stiffness $\mathbb{C}(\mathbf{x})$ and strain $\boldsymbol{\varepsilon}(\mathbf{u}) = \tfrac{1}{2}(\nabla\mathbf{u} + \nabla\mathbf{u}^{\top})$:

\[
-\nabla\cdot\big(\mathbb{C}(\mathbf{x}):\boldsymbol{\varepsilon}(\mathbf{u})\big) = \mathbf{f}(\mathbf{x}) \quad \text{in }\Omega
\]

subject to **mixed boundary conditions**: clamped $\left(\Gamma_{\mathrm{D}}\right)$, prescribed tractions $\left(\Gamma_{\mathrm{N}}\right)$, and elastic supports $\left(\Gamma_{\mathrm{R}}\right)$.

### Weak formulation = energy minimization

Find $\mathbf{u}\in\mathcal{V}$ such that $a(\mathbf{u},\mathbf{v}) = \ell(\mathbf{v})$ for all $\mathbf{v}\in\mathcal{V}_0$:

\[
a(\mathbf{u},\mathbf{v}) = \int_\Omega \boldsymbol{\varepsilon}(\mathbf{v}):\mathbb{C}:\boldsymbol{\varepsilon}(\mathbf{u})\,\mathrm{d}\mathbf{x} + \int_{\Gamma_{\mathrm{R}}} \mathbf{v}\cdot S\mathbf{u}\,\mathrm{d}S
\]

- **Symmetric positive-definite (SPD):** solving $a(\mathbf{u},\mathbf{v})=\ell(\mathbf{v})$ minimizes the total elastic potential energy $\tfrac{1}{2}a(\mathbf{u},\mathbf{u}) - \ell(\mathbf{u})$
:::

::: right
![](figures/elasticity_weak_form.svg){fit=contain}
:::

---

## Why Chebyshev–Galerkin? {.layout-1-1 columns="47 53"}

::: left {font-size="0.62em"}
### 1. Why Galerkin (not finite differences)?

- Variational MPS solvers (DMRG / AMEn) are built for **symmetric operators**
- Galerkin preserves the **SPD** variational structure of elasticity naturally [@rodriguezaldavero2026galerkin]

### 2. Why a global spectral basis?

- MPS targets **smooth fields** (small bond dimension $\chi$)
- A spectral basis exploits that smoothness a second time for **exponential convergence**

### 3. Why Chebyshev (not Fourier)?

- Engineering structures are **non-periodic** (clamped walls, tractions, elastic supports)
- Chebyshev basis recombination enforces mixed BCs cleanly without Gibbs oscillations
:::

::: right
![](figures/chebyshev_vs_fd.svg){fit=contain}
:::

::: footer
[9] Rodríguez-Aldavero, de la Rosa Velasco & García-Ripoll, arXiv:2611.06552 (2026)
:::

---

## From the weak form to MPS {.layout-free}

::: overlay {#pipe-title type="markdown" x="5" y="5" w="90" h="10" z="10"}
## From the weak form to MPS
:::

::: overlay {#pipe-img type="image" x="4" y="15.5" w="92" h="38" z="2"}
![](figures/pipeline.svg){fit=contain}
:::

::: overlay {#pipe-eqbg type="shape" shape="rectangle" x="5" y="57.5" w="44" h="22.5" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1.2" rx="10"}
:::

::: overlay {#pipe-eqacc type="shape" shape="rectangle" x="5" y="57.5" w="0.8" h="22.5" z="2" fill="#2B5B84" stroke="none"}
:::

::: overlay {#pipe-eqH type="markdown" x="7.5" y="59" w="40" h="6" z="10" font-size="0.72em" color="#2B5B84"}
### Discretized Galerkin system [@rodriguezaldavero2026galerkin]
:::

::: overlay {#pipe-eqL type="markdown" x="7.5" y="65.8" w="40" h="13.5" z="10" font-size="0.90em"}
$$
\begin{aligned}
A_{\mu\nu} &= D_\alpha^{\top}\, G[\mathbb{C}_{\mu\alpha\nu\beta}]\, D_\beta + G[R_{\mu\nu}] \\[5pt]
b_\mu &= G\,\hat{f}_\mu, \qquad G[a] = G\,Q(\hat{a})
\end{aligned}
$$
:::

::: overlay {#pipe-eqR type="markdown" x="52.5" y="57.5" w="42.5" h="26" z="10" font-size="0.74em"}
### Building blocks (compact 1D MPOs)

- $D_\alpha$: Chebyshev differentiation along coordinate $\alpha$
- $Q(\hat{a})$: multiplication by spectral coefficient $\hat{a}$
- $G$: exact Chebyshev integration (Gram matrix)
- Combined across dimensions via Kronecker products ($\otimes$)—no dense matrix is ever assembled
:::

::: overlay {#pipe-ref type="markdown" x="5" y="92" w="90" h="6" z="10" font-size="0.54em" color="#64748B"}
[9] Rodríguez-Aldavero, de la Rosa Velasco & García-Ripoll, arXiv:2611.06552 (2026)
:::

---

## The big payoff: solving millions of problems at once {.layout-1-1 columns="45 55"}

::: left {font-size="0.67em"}
### Parameters as extra coordinates

Promote design variables, material properties $(E, \nu_{\mathrm{P}})$, load positions, or random inputs $\boldsymbol{\xi} = (\xi_1, \dots, \xi_p)$ to extra tensor coordinates:

\[
\mathbf{u}(\mathbf{x}) \;\longrightarrow\; \mathbf{u}(\mathbf{x},\, \xi_1, \dots, \xi_p)
\]

- Parameters enter $\mathbb{C}(\mathbf{x},\boldsymbol{\xi})$ and $\mathbf{f}(\mathbf{x},\boldsymbol{\xi})$ with **no derivatives along $\boldsymbol{\xi}$**
- Whenever the solution varies smoothly across designs, the entire family compresses into a **single MPS**
- **One solve** replaces $N_\xi^{\,p}$ separate runs—cost scales with bond dimension $\chi$, not total configurations
- Extract any design $\mathbf{u}(\mathbf{x}, \boldsymbol{\xi}^*)$ or statistical moments ($\mathbb{E}[\mathbf{u}], \mathrm{Var}[\mathbf{u}]$) instantaneously
:::

::: right
![](figures/all_at_once_mps.svg){fit=contain}
:::

---

## Results: spectral accuracy in 3D linear elasticity {.layout-1}

::: core
![](figures/paper_3d_benchmark.png){fit=contain}
:::

::: footer
[9] Rodríguez-Aldavero et al., arXiv:2611.06552 (2026) · 3D variable-modulus elasticity: errors $< 10^{-8}$ beating FEniCSx $Q_2/Q_4$ at high accuracy. Caveat: FEM/FD remain cheaper at moderate accuracy ($10^{-2}$–$10^{-3}$).
:::

---

## Results: 17 million 3D cantilever designs {.layout-free}

::: overlay {#c20-title type="markdown" x="5" y="4" w="90" h="8.5" z="10"}
## Results: 17 million 3D cantilever designs
:::

::: overlay {#c20-diag type="image" x="5" y="13.5" w="45" h="27" z="2"}
![](figures/cantilever_diagram.svg){fit=contain}
:::

::: overlay {#c20-bg type="shape" shape="rectangle" x="52" y="19" w="43" h="14.5" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1.2" rx="10"}
:::

::: overlay {#c20-acc type="shape" shape="rectangle" x="52" y="19" w="0.8" h="14.5" z="2" fill="#2B5B84" stroke="none"}
:::

::: overlay {#c20-txt type="markdown" x="54.5" y="20.4" w="39" h="12.5" z="10" font-size="0.71em"}
- **6 parameters** ($L, H, W, E, \nu_{\mathrm{P}}, K$): $16^6 \approx \mathbf{1.7\times 10^7}$ designs [@rodriguezaldavero2026galerkin]
- **92 s** all-at-once (vs. ~290 days one by one)
- **384 GiB $\to$ 6 MiB** compressed MPS
:::

::: overlay {#c20-fig type="image" x="3" y="41.5" w="94" h="50" z="2"}
![](figures/paper_cantilever_design.png){fit=contain}
:::

::: overlay {#c20-ref type="markdown" x="5" y="92.5" w="90" h="6" z="10" font-size="0.54em" color="#64748B"}
[9] Rodríguez-Aldavero, de la Rosa Velasco & García-Ripoll, arXiv:2611.06552 (2026)
:::

---

## Results: 10D stochastic elasticity (UQ) {.layout-free}

::: overlay {#c21-title type="markdown" x="5" y="4" w="90" h="8.5" z="10"}
## Results: 10D stochastic elasticity (UQ)
:::

::: overlay {#c21-diag type="image" x="5" y="13.5" w="45" h="27" z="2"}
![](figures/stochastic_cube_diagram.svg){fit=contain}
:::

::: overlay {#c21-bg type="shape" shape="rectangle" x="52" y="19" w="43" h="14.5" z="1" fill="#ECF8F6" stroke="#B2DDD7" stroke-width="1.2" rx="10"}
:::

::: overlay {#c21-acc type="shape" shape="rectangle" x="52" y="19" w="0.8" h="14.5" z="2" fill="#0F766E" stroke="none"}
:::

::: overlay {#c21-txt type="markdown" x="54.5" y="20.4" w="39" h="12.5" z="10" font-size="0.71em"}
- **10 random fields:** $8^{10} \approx \mathbf{10^9}$ configs at once [@rodriguezaldavero2026galerkin]
- **12 TiB $\to$ 5 MiB** ($2.4\times 10^6\times$ compression)
- Exact $\mathbb{E}[\mathbf{u}]$ and $\mathrm{Std}[\mathbf{u}]$ — **no Monte Carlo noise**
:::

::: overlay {#c21-fig type="image" x="3" y="41.5" w="94" h="50" z="2"}
![](figures/paper_stochastic.png){fit=contain}
:::

::: overlay {#c21-ref type="markdown" x="5" y="92.5" w="90" h="6" z="10" font-size="0.54em" color="#64748B"}
[9] Rodríguez-Aldavero, de la Rosa Velasco & García-Ripoll, arXiv:2611.06552 (2026)
:::

---

## Scope, limitations & the bridge to quantum algorithms {.layout-1-1 columns="44 56"}

::: left {font-size="0.66em"}
### Honest scope & limitations

- **Best suited for:** smooth fields, smooth/mapped geometries, low-rank compressibility, and coercive SPD operators
- **Where classical FEM / meshfree still win:** sharp cracks, stress singularities, contact, and complex unstructured CAD meshes
- MPS complements—does not replace—standard computational mechanics toolchains
:::

::: right {font-size="0.65em"}
### Direct bridge to quantum algorithms *(work in progress)*

The same Chebyshev–Galerkin factorization maps cleanly to **quantum linear-system algorithms (QLSAs)** [@harrow2009; @gilyen2019]:

- **Block encoding** preserves the 1D spectral factors + pointwise $\mathbb{C}(\mathbf{x},\boldsymbol{\xi})$ on $\mathcal{O}(\log N_{\mathrm{dof}})$ qubits
- **Folded preconditioning:** effective condition number bounded by **material contrast alone** (independent of $N, d, p$)
- Direct readout of **structural compliance** $J = \mathbf{b}^{\top}A^{-1}\mathbf{b}$; classical MPS rank $\chi$ diagnoses when quantum hardware helps

![](figures/quantum_bridge.svg)
:::

::: footer
[10] Harrow, Hassidim & Lloyd, *PRL* 103 (2009) · [11] Gilyén et al., *STOC* (2019)
:::

---

# 2.2 · Practice {.layout-free}

::: overlay {#div22-acc type="shape" shape="rectangle" x="5" y="13" w="0.9" h="74" z="2" fill="#0F766E" stroke="none"}
:::

::: overlay {#div22-tag type="markdown" x="8.5" y="12" w="48" h="7" z="10" font-size="0.92em" color="#0F766E"}
**BLOCK 2.2 · PRACTICE**
:::

::: overlay {#div22-title type="markdown" x="8.5" y="19.5" w="48" h="20" z="10" font-size="0.62em"}
# Parametric Linear Elasticity Live Demo
:::

::: overlay {#div22-sub type="markdown" x="8.5" y="38.5" w="48" h="7" z="10" font-size="0.82em" color="#475569"}
*Notebook:* `notebooks/2_parametric_mechanics.ipynb`
:::

::: overlay {#div22-list type="markdown" x="8.5" y="47.5" w="48" h="40" z="10" font-size="0.72em"}
1. **Circular elastic plate:** solve a localized load across **thousands of load positions $(x_0, y_0)$ all at once** in MPS form.
2. **Interactive exploration:** sweep load position smoothly with a live slider from a single compressed solution.
3. **Speedup benchmark:** compare our all-at-once MPS solve against solving configurations one by one.
:::

::: overlay {#div22-qrbox type="shape" shape="rectangle" x="63" y="18" w="30" h="53.3" z="1" fill="#F8FAFC" stroke="#94A3B8" stroke-width="2" rx="14"}
:::

::: overlay {#div22-qrtxt type="markdown" x="65" y="39" w="26" h="14" z="10" font-size="0.82em" color="#64748B" align="center"}
**QR PLACEHOLDER**  
*Workshop Repo & Colab*
:::

::: overlay {#div22-qrcap type="markdown" x="61" y="74" w="34" h="10" z="10" font-size="0.68em" color="#475569" align="center"}
Scan to follow along live in `notebooks/2_parametric_mechanics.ipynb`
:::

---

# Questions? {.layout-free}

::: overlay {#q-bg type="image" x="0" y="0" w="100" h="100" z="-1" locked="true"}
![](figures/title_bg.png){fit=cover}
:::

::: overlay {#q-quarc type="image" x="7" y="4" w="31" h="10" z="10"}
![](figures/logo_quarc.svg){fit=contain}
:::

::: overlay {#q-urjc type="image" x="42" y="4.5" w="15" h="8.5" z="10"}
![](figures/logo_urjc.png){fit=contain}
:::

::: overlay {#q-uclm type="image" x="62" y="4.5" w="15" h="8.5" z="10"}
![](figures/logo_uclm.png){fit=contain}
:::

::: overlay {#q-title type="markdown" x="6" y="25" w="50" h="16" z="10" font-size="1.15em"}
# Questions?
:::

::: overlay {#q-sub type="markdown" x="6" y="41" w="48" h="16" z="10" font-size="0.92em" color="#334155"}
Thank you for attending!  
**Juan José Rodríguez-Aldavero** · `jj.aldavero@csic.es`
:::

::: overlay {#q-card type="shape" shape="rectangle" x="6" y="60" w="52" h="21.5" z="1" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.2" rx="12"}
:::

::: overlay {#q-acc type="shape" shape="rectangle" x="6" y="60" w="0.8" h="21.5" z="2" fill="#2B5B84" stroke="none"}
:::

::: overlay {#q-links type="markdown" x="8.5" y="61.5" w="48" h="19" z="10" font-size="0.68em"}
### Resources & code

- **Preprint:** `arxiv.org/abs/2611.06552` *(Chebyshev–Galerkin MPS)*
- **SeeMPS library:** `github.com/juanjosegarciaripoll/seemps2` (`arXiv:2601.16734`)
- **Galerkin solver:** `github.com/jjrodriguezaldavero/seemps-galerkin`
- **Workshop slides & notebooks:** *link / QR on the right*
:::

::: overlay {#q-qrbox type="shape" shape="rectangle" x="65" y="24" w="28" h="49.8" z="1" fill="#FFFFFF" stroke="#94A3B8" stroke-width="2" rx="14"}
:::

::: overlay {#q-qrtxt type="markdown" x="67" y="43" w="24" h="14" z="10" font-size="0.80em" color="#64748B" align="center"}
**QR PLACEHOLDER**  
*Slides & Notebooks*
:::
