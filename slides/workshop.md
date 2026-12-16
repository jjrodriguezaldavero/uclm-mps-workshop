---
title: "Quantum-Inspired Numerical Methods for Computational Mechanics"
subtitle: "From Quantum States to Linear Elasticity PDEs with Tensor Networks"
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
*From Quantum Computing to Linear Elasticity PDEs with Tensor Networks*  
*An introduction to SeeMPS for quantum-inspired numerical problems*
:::

::: overlay {#meta-box type="markdown" x="5" y="64" w="44" h="30" z="10" font-size="0.92em"}
**Juan José Rodríguez-Aldavero**  
QuARC · Institute of Fundamental Physics (IFF-CSIC)

Joint work with **Ángel de la Rosa Velasco** (URJC)  
and **Juan José García-Ripoll** (IFF-CSIC)

UCLM Solid Mechanics Group · Online Workshop  
December 18, 2026
:::

::: notes
[0:30] Welcome everyone, and thank you to Prof. Rena C. Yu and the UCLM group for the invitation. I'm Juan José Rodríguez-Aldavero from QuARC / IFF-CSIC. Today I'll give a practical introduction to quantum-inspired numerical methods with tensor networks—starting from quantum computing concepts, connecting them to our recent Chebyshev–Galerkin PDE solver developed with Ángel de la Rosa Velasco and Juan José García-Ripoll, and running live Python demos with SeeMPS that you'll be able to reproduce afterwards.
:::

---

## Roadmap {.layout-free}

::: overlay {#roadmap-title type="markdown" x="5" y="5" w="90" h="10" z="10"}
## Roadmap
:::

::: overlay {#bar1-bg type="shape" shape="rectangle" x="5" y="18" w="90" h="16" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1"}
:::
::: overlay {#bar1-acc type="shape" shape="rectangle" x="5" y="18" w="1.0" h="16" z="2" fill="#2B5B84" stroke="none"}
:::
::: overlay {#bar1-txt type="markdown" x="8.5" y="20.5" w="84" h="11.5" z="10" font-size="0.93em"}
**1.1 · Theory — Quantum Computing & Quantum-Inspired Compression**  
Why high dimensions hit a memory wall, how quantum states encode exponentially large vectors, and how tensor networks (QTT/MPO) compress them classically and efficiently.
:::

::: overlay {#bar2-bg type="shape" shape="rectangle" x="5" y="36.5" w="90" h="16" z="1" fill="#ECF8F6" stroke="#B2DDD7" stroke-width="1"}
:::
::: overlay {#bar2-acc type="shape" shape="rectangle" x="5" y="36.5" w="1.0" h="16" z="2" fill="#1A8A7D" stroke="none"}
:::
::: overlay {#bar2-txt type="markdown" x="8.5" y="39" w="84" h="11.5" z="10" font-size="0.93em"}
**1.2 · Practice — Hands-on with SeeMPS** *(`1_seemps_basics.ipynb`)*  
Introduction to our Python library: SVD compression, finite-precision compressed QTT/MPO algebra, and loading arbitrary multivariate functions using TCI.
:::

::: overlay {#bar3-bg type="shape" shape="rectangle" x="5" y="55" w="90" h="16" z="1" fill="#F0F4FA" stroke="#C5D5E8" stroke-width="1"}
:::
::: overlay {#bar3-acc type="shape" shape="rectangle" x="5" y="55" w="1.0" h="16" z="2" fill="#2B5B84" stroke="none"}
:::
::: overlay {#bar3-txt type="markdown" x="8.5" y="57.5" w="84" h="11.5" z="10" font-size="0.93em"}
**2.1 · Theory — Spectral Linear Elasticity & All-at-Once Solves** *(`arXiv:2611.06552`)*  
Formulating the linear elasticity coupled PDE via Chebyshev–Galerkin in QTT, solving millions of designs at once with tensor network solvers (DMRG / AMEn), and benchmarks.
:::

::: overlay {#bar4-bg type="shape" shape="rectangle" x="5" y="73.5" w="90" h="16" z="1" fill="#ECF8F6" stroke="#B2DDD7" stroke-width="1"}
:::
::: overlay {#bar4-acc type="shape" shape="rectangle" x="5" y="73.5" w="1.0" h="16" z="2" fill="#1A8A7D" stroke="none"}
:::
::: overlay {#bar4-txt type="markdown" x="8.5" y="76" w="84" h="11.5" z="10" font-size="0.93em"}
**2.2 · Practice — Parametric Linear Elasticity Live Demo** *(`2_parametric_mechanics.ipynb`)*  
Solving an elastic plate for all load positions at once with our method, interactive exploration, and dense speedup benchmark.
:::

::: footer
Four alternating blocks: Theory → Practice → Theory → Practice
:::

::: notes
[1:00] Today's session is structured into four alternating blocks—two theory blocks and two live coding demos—so concepts are immediately grounded in code. Block 1 introduces quantum states, entanglement, and QTT; Block 2 demonstrates compressed linear algebra and TCI in SeeMPS; Block 3 maps linear elasticity and boundary-value problems onto this framework; and Block 4 solves a parametric mechanics problem all at once.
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
*From $2^n$ quantum amplitudes to compressed classical numerics*
:::

::: overlay {#div1-img type="image" x="53" y="0" w="47" h="100" z="1"}
![](figures/quantum_computer.jpg){fit=cover focus="50 45"}
:::

::: overlay {#div1-credit type="markdown" x="5" y="91" w="46" h="7" z="10" font-size="0.52em" color="#64748B"}
Image: Quantum Spain (`quantumspain-project.es/wp-content/uploads/2025/04/Ordenador-Cuantico_Quantum-Spain_4-scaled.jpg`)
:::

::: notes
[0:15] Let's start with Block 1.1: how quantum computing motivates a completely different way to store and manipulate high-dimensional functions and operators on classical hardware.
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

::: footer
To go beyond 3D, we need a representation whose cost does not scale as Nᵈ.
:::

::: notes
[1:30] Every numerical method in mechanics turns functions into vectors and PDEs into linear systems Au = b. In 1D, 2D, or 3D, standard discretizations work well—although even 3D spectral elasticity already produces a 70 TB dense stiffness matrix. The real wall hits the moment we move beyond a single 3D solve: sweeping over design parameters, varying material properties, or quantifying uncertainty adds extra coordinates, and memory explodes exponentially as N^d. To break this wall, we need a representation whose cost does not scale exponentially with dimension—which brings us directly to quantum computing.
:::

---

## The quantum promise: $n$ qubits, $2^n$ amplitudes {.layout-1-1 columns="45 55"}

::: left {font-size="0.74em"}
An $n$-qubit register holds $2^n$ complex amplitudes:

\[
|\psi\rangle = \sum_{s_1,\dots,s_n \in \{0,1\}} \psi_{s_1 s_2 \dots s_n}\, |s_1 s_2 \dots s_n\rangle
\]

- Up to normalization ($\sum |\psi|^2 = 1$), $|\psi\rangle$ encodes an **arbitrary vector** of length $2^n$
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

::: notes
[2:00] Why does quantum computing attract so much attention for high-dimensional problems? A classical bit stores 0 or 1, whereas a qubit lives in a superposition alpha|0> + beta|1>. Put n qubits together and the state vector has 2^n complex amplitudes: up to normalization, n qubits can encode an arbitrary vector of length 2^n. Adding just one qubit doubles the capacity—50 qubits already correspond to 18 petabytes. This exponential state space is the foundation of polylogarithmic quantum algorithms. Of course, real quantum hardware is still noisy and I/O is expensive—which raises a natural question: can we capture part of this compression classically today?
:::

---

## Quantum entanglement & SVD {.layout-1-1 columns="47 53"}

::: left {font-size="0.63em"}
### Tensor notation & bipartition

Draw the $2^n$ amplitudes $\psi_{s_1\dots s_n}$ as an **$n$-leg tensor** (one leg per qubit $s_k \in \{0,1\}$). Grouping legs into $L=(s_1\dots s_k)$ and $R=(s_{k+1}\dots s_n)$ forms a matrix whose **singular-value decomposition (SVD)** is:

\[
\psi_{L,R} = \sum_{\alpha=1}^{\chi_k} \lambda_\alpha\, U_{L,\alpha}\, V_{\alpha,R}
\]

### Entanglement = singular-value decay

The singular values $\lambda_\alpha$ quantify the **entanglement** across the cut:

- **Unentangled:** single nonzero $\lambda_1$ ($\chi_k = 1$)
- **Weakly entangled:** fast decay $\implies$ small rank $\chi_k$ (**compressible**)
- **Strongly entangled:** flat spectrum, $\chi_k \sim 2^{n/2}$ (**incompressible**)
:::

::: right
![](figures/svd_entanglement.svg){fit=contain}
:::

::: footer
Physicists call it weak entanglement; numerical analysts call it low rank—it is the same structure.
:::

::: notes
[2:00] Not all 2^n-amplitude quantum states are equally hard. First, a quick piece of visual notation we will use throughout the talk: we represent the 2^n amplitudes psi_{s_1...s_n} as a tensor—drawn as a single box with n dangling legs, one per qubit. If we group the legs into a left half and a right half, we get a matrix, and we can take its singular-value decomposition, or SVD. Crucially, the singular values lambda_alpha directly quantify the quantum entanglement across that cut: a single nonzero singular value means zero entanglement; a fast decay means weak entanglement and high compressibility; a flat spectrum like white noise means strong entanglement and no compression.
:::

---

## Matrix-Product States & DMRG {.layout-1-1 columns="46 54"}

::: left {font-size="0.65em"}
Repeating the SVD at every cut yields a chain of $n$ small tensors—a **Matrix-Product State (MPS)** [@verstraete2008; @oseledets2011]:

\[
\psi_{s_1\dots s_n} = \sum_{\alpha} A^{(1)}_{s_1,\alpha_1} A^{(2)}_{\alpha_1,s_2,\alpha_2} \cdots A^{(n)}_{\alpha_{n-1},s_n}
\]

- **Memory:** $2^n \to \mathcal{O}(n\,\chi^2)$ ($n=50, \chi=100$: **8 MB** vs. **18 PB**)
- **Born in quantum physics:** **DMRG** [@white1992] has simulated weakly entangled quantum systems for decades
- **Real physical bridge:** every MPS can be prepared on a quantum register with sequential local gates
- **Honest framing:** a classical **heuristic** capturing polylogarithmic scaling for "weakly quantum" problems
:::

::: right
![](figures/mps_qtt_diagram.svg){fit=contain}
:::

::: footer
Matrix-Product State (quantum physics) = Tensor Train (applied mathematics).
:::

::: notes
[2:30] Repeating the SVD across every bond factorizes the exponential tensor into n small cores A_1 through A_n linked by virtual bonds alpha_k of dimension chi—the bond dimension. Memory collapses from 2^n to O(n chi^2). This is not a new trick: DMRG was discovered over 30 years ago to simulate weakly entangled quantum systems, and was later rediscovered in numerical mathematics as Tensor Trains. Crucially, the connection to quantum computing is physical, not just formal: any MPS can be encoded directly as a quantum state via sequential local gates. Classically, it acts as a powerful heuristic whenever entanglement stays low.
:::

---

## Entanglement as a compass: classical vs. quantum {.layout-1-1 columns="44 56"}

::: left {font-size="0.67em"}
### Bounded $\chi$ → Classical QTT wins

- Tensor networks already scale **logarithmically** with $N = 2^n$
- Exponential memory savings on ordinary laptops/CPUs
- **Baseline:** any quantum-advantage claim must beat classical QTT

### Exponential $\chi$ → Quantum regime?

- When $\chi \sim 2^{n/2}$, classical compression breaks down
- This is where a **quantum computer might help**
- High entanglement is **necessary**, not sufficient (loading & readout still cost)
:::

::: right
![](figures/entanglement_compass.svg){fit=contain}
:::

::: footer
Bond dimension χ acts as a practical diagnostic separating classical simulability from potential quantum advantage.
:::

::: notes
[1:30] Bond dimension chi acts like a compass. If chi stays bounded as we refine the problem, classical tensor networks already give us polylogarithmic scaling—there is no need for a quantum computer, and any claim of quantum advantage must beat this baseline. Only when entanglement grows exponentially does classical compression break down, marking the regime where real quantum hardware might help—provided state preparation and readout do not erase the speedup.
:::

---

## Functions as quantum states: Quantics (QTT) {.layout-1-1 columns="45 55"}

::: left {font-size="0.68em"}
Sample $f(x)$ on $N = 2^n$ grid points and write the index $j$ in **binary** [@khoromskij2011b]:

\[
j = \sum_{k=1}^{n} s_k\, 2^{\,n-k}, \qquad f(x_j) = \psi_{s_1 s_2 \dots s_n}
\]

- Each bit $s_k \in \{0,1\}$ acts as a **qubit** resolving one length scale:
  - $s_1$: coarsest split (left vs. right half)
  - $s_n$: finest grid spacing
- Multiple variables $f(x, y, \dots)$ simply concatenate qubit registers
- Every quantum-state compression tool now compresses **engineering fields** [@garcia2021]
:::

::: right
![](figures/quantics_dyadic.svg){fit=contain}
:::

::: footer
Quantics Tensor Train (QTT): dyadic decomposition maps discretized functions directly to n-qubit quantum amplitudes.
:::

::: notes
[2:00] Now we connect back to numerical analysis and engineering. Sample a function f(x) on 2^n grid points and write the index j in binary. Each bit s_k plays the role of a qubit: s_1 resolves the coarsest scale—left versus right half of the domain—while s_n resolves the finest detail. The function values f(x_j) literally become the amplitudes of an n-qubit quantum state. In multiple dimensions we simply stack registers for x, y, z, or extra parameters. This is the Quantics Tensor Train, or QTT, representation.
:::

---

## Smoothness = low entanglement {.layout-1-1 columns="45 55"}

::: left {font-size="0.66em"}
Smooth fields have weak correlations between distant length scales:

- **Exponential:** $e^{ax} = \prod_{k=1}^n e^{a s_k / 2^k}$ is an exact **product state** ($\chi = 1$)
- **Polynomials** of degree $p$: exact rank $\chi \le p + 1$
- **White noise:** $\chi \sim 2^{n/2}$ (maximally entangled, no compression)

### Rigorous in 1D, empirical in high $d$

- **1D:** bounded QTT rank for smooth functions is **rigorously proven**
- **High $d$:** smooth fields **empirically** keep low von Neumann entropy $S_{\mathrm{vN}}$ and small $\chi$
- $2^{40} \approx 10^{12}$ grid points of a smooth field fit in **a few KB**
:::

::: right
![](figures/smooth_vs_noise.svg){fit=contain}
:::

::: footer
Low entanglement entropy in smooth multivariate functions is what unlocks exponential compression in high dimensions.
:::

::: notes
[2:00] Why does this work so well in physics and engineering? Because smooth functions barely entangle coarse and fine scales. The exponential e^{ax} factorizes into a rank-1 product state; any degree-p polynomial has bond dimension at most p+1; smooth Gaussians or sines stay at tiny chi and tiny von Neumann entropy, whereas random noise hits the maximum rank. In 1D, compression of smooth functions is rigorous; in higher dimensions, we observe empirically that smooth multivariate fields keep low von Neumann entropy, allowing grids of 2^40 points to fit in kilobytes.
:::

---

## Approximate linear algebra in compressed form {.layout-1-1 columns="44 56"}

::: left {font-size="0.65em"}
Operators become **Matrix-Product Operators (MPOs)**: 4-leg cores $M_1, \dots, M_n$ (input $s_k$, output $t_k$).

| Operation | Exact bond dim. |
|---|---|
| Sum $A + B$ | $\chi_A + \chi_B$ |
| Hadamard $A \odot B$ | $\chi_A\,\chi_B$ |
| Matrix–vector $M A$ | $\chi_M\,\chi_A$ |
| Kronecker $A \otimes B$ | **free** ($\chi = 1$) |

### Finite-precision arithmetic

MPS + MPO form a **compressed linear-algebra framework** [@garcia2026]: SVD truncation drops singular values below tolerance $\varepsilon$.

- **Looser $\varepsilon$** $\to$ smaller $\chi$, faster runtime
- **Tighter $\varepsilon \to 0$** $\to$ approaches dense-vector cost
:::

::: right
![](figures/qtt_operations.svg){fit=contain}
:::

::: footer
Preprint diagrams (arXiv:2611.06552): (a) QTT/MPS, (b) MPO, (c) Kronecker product, (d) MPO–MPS product, (e) inner product.
:::

::: notes
[2:00] Storing a function as an MPS is only useful if we can compute with it without ever decompressing. Linear operators become Matrix-Product Operators—MPOs—shown in panel (b) with input legs s_k and output legs t_k. Sums, elementwise products, matrix-vector contractions, and Kronecker products all act directly on the cores. Because bond dimensions grow after each operation, we apply SVD truncation with a chosen tolerance epsilon. Think of it as finite-precision linear algebra: lower accuracy needs a smaller bond dimension and runs much faster, while pushing precision all the way down eventually approaches dense-vector cost.
:::

---

## Loading, solving & the SeeMPS library {.layout-1-2 columns="47 53" rows="50 50"}

::: left {font-size="0.73em"}
### Loading: Tensor Cross Interpolation (TCI)

Naive SVD (`from_vector`) needs all $2^n$ entries in memory. **TCI** [@oseledets2010cross] learns an MPS from a black-box function using $\mathcal{O}(n\,\chi^2)$ adaptive samples.

### Solving SPD systems: DMRG / AMEn

Minimizing elastic energy is finding a **quantum ground state** [@white1992; @dolgov2014]:

\[
\min_{\mathbf{x}} \tfrac{1}{2}\,\mathbf{x}^{\top} A\,\mathbf{x} - \mathbf{b}^{\top}\mathbf{x}
\;\longleftrightarrow\;
\min_{|\psi\rangle} \langle\psi|H|\psi\rangle
\]

### SeeMPS (`pip install seemps`)

Our open-source Python/Cython library [@garcia2026] implementing **MPS-BLAS** (arithmetic, MPOs, truncation) and **MPS-LAPACK** (TCI, DMRG, PDEs).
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
SeeMPS: github.com/juanjosegarciaripoll/seemps2 · arXiv:2601.16734
:::

::: notes
[2:00] Two algorithms complete our compressed toolbox. First, to load general functions on huge grids without ever building a 2^n array, we use Tensor Cross Interpolation, which samples the function adaptively at O(n chi^2) points. Second, to solve symmetric positive-definite linear systems A x = b, minimizing the quadratic energy is mathematically identical to finding the ground state of a quantum Hamiltonian—solved by DMRG or AMEn sweeps, one core at a time. Everything we just discussed—from compressed MPS/MPO arithmetic to TCI and solvers—is implemented in our open-source Python library SeeMPS, which we are about to use live in Demo 1.
:::
