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
Solving a circular elastic plate for all load positions at once with our method, interactive exploration, and dense speedup benchmark.
:::

::: footer
Four alternating blocks: Theory → Practice → Theory → Practice
:::

::: notes
[1:00] Today's session is structured into four alternating blocks—two theory blocks and two live coding demos—so concepts are immediately grounded in code. Block 1 introduces quantum states, entanglement, and QTT; Block 2 demonstrates compressed linear algebra and TCI in SeeMPS; Block 3 maps linear elasticity and boundary-value problems onto this framework; and Block 4 solves a parametric mechanics problem all at once.
:::

---

# 1.1 · Theory {.layout-0}

## Quantum Computing & Quantum-Inspired Compression

::: notes
[0:15] Let's start with Block 1.1: how quantum computing motivates a new way to compress high-dimensional functions and operators on classical hardware.
:::

---

## The curse of dimensionality {.layout-1-1 columns="48 52"}

::: left {font-size="0.98em"}
With $N = 1000$ points per dimension:

| $d$ | Unknowns $N^d$ | Memory (one vector) |
|---|---|---|
| 1 | $10^3$ | 8 KB |
| 2 | $10^6$ | 8 MB |
| 3 | $10^9$ | 8 GB |
| 6 | $10^{18}$ | 8 EB |
:::

::: right {font-size="0.98em"}
### Dimensions are not only space

Design parameters, material variability, and uncertain inputs add coordinates too. {fragment=0}

### In computational mechanics

3D linear elasticity with 100 spectral modes: $3 \cdot 10^6$ unknowns and a dense operator with $\sim 10^{13}$ entries ($\approx 70\text{ TB}$). {fragment=1}
:::

::: footer
Memory—not the linear solver—is the wall in high dimensions.
:::

::: notes
[1:30] Almost every numerical method turns functions into vectors and differential operators into matrices. The number of unknowns grows exponentially with dimension: 3D already reaches gigabytes, and adding just three design or uncertainty parameters pushes a single vector to exabytes. This is the curse of dimensionality, and it is the reason people look toward quantum computing.
:::
