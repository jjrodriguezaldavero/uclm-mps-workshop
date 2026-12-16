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

::: overlay {#bar1-bg type="shape" shape="rounded-rectangle" x="5" y="18" w="90" h="15.5" z="1" fill="#EEF3F8" stroke="#B4C8DF" stroke-width="1.5"}
:::
::: overlay {#bar1-txt type="markdown" x="8" y="19.5" w="84" h="13" z="10" font-size="0.82em"}
**1.1 · Theory — Quantum-Inspired Numerics** *(~18 min)*  
Curse of dimensionality, quantum states & entanglement, MPS/DMRG, Quantics (QTT) & compressed linear algebra
:::

::: overlay {#bar2-bg type="shape" shape="rounded-rectangle" x="5" y="36.5" w="90" h="15.5" z="1" fill="#E9F6F5" stroke="#99D1CC" stroke-width="1.5"}
:::
::: overlay {#bar2-txt type="markdown" x="8" y="38" w="84" h="13" z="10" font-size="0.82em"}
**1.2 · Practice — Live Demo with SeeMPS** *(~8 min · `1_seemps_basics.ipynb`)*  
Exact product states, Schmidt truncation precision vs. cost, MPO operators & scaling to $2^{40}$ points with TCI
:::

::: overlay {#bar3-bg type="shape" shape="rounded-rectangle" x="5" y="55" w="90" h="15.5" z="1" fill="#EEF3F8" stroke="#B4C8DF" stroke-width="1.5"}
:::
::: overlay {#bar3-txt type="markdown" x="8" y="56.5" w="84" h="13" z="10" font-size="0.82em"}
**2.1 · Theory — Chebyshev–Galerkin QTT for Mechanics** *(~15 min · `arXiv:2611.06552`)*  
Linear elasticity weak form, why Chebyshev–Galerkin, solving millions of problems at once & quantum bridge
:::

::: overlay {#bar4-bg type="shape" shape="rounded-rectangle" x="5" y="73.5" w="90" h="15.5" z="1" fill="#E9F6F5" stroke="#99D1CC" stroke-width="1.5"}
:::
::: overlay {#bar4-txt type="markdown" x="8" y="75" w="84" h="13" z="10" font-size="0.82em"}
**2.2 · Practice — Parametric Elasticity All at Once** *(~9 min · `2_parametric_mechanics.ipynb`)*  
Single-solve parametric elasticity, interactive parameter slider & speedup benchmark vs. dense solvers
:::

::: footer
Four alternating blocks (~55 min + 5 min Q&A)
:::

::: notes
[1:00] Today's session is structured into four alternating blocks—two theory blocks and two live coding demos—so concepts are immediately grounded in code. Block 1 introduces quantum states, entanglement, and QTT; Block 2 demonstrates compressed linear algebra and TCI in SeeMPS; Block 3 maps linear elasticity and boundary-value problems onto this framework; and Block 4 solves a parametric mechanics problem all at once.
:::
