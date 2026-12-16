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
Introduction to our Python library: Schmidt decomposition, finite-precision compressed QTT/MPO algebra, and loading arbitrary multivariate functions using TCI.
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
