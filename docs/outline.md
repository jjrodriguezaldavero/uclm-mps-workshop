# Workshop Outline — Quantum-Inspired Numerical Methods for Computational Mechanics

- **Speaker:** Juan José Rodríguez-Aldavero (QuARC / IFF-CSIC)
- **Collaborators:** Ángel de la Rosa Velasco (URJC), Juan José García-Ripoll (IFF-CSIC)
- **Audience:** Prof. Rena C. Yu's Solid Mechanics / Materials Structure Group (ETSICCP, UCLM, Ciudad Real) + public YouTube introductory recording
- **Date & Format:** Friday 18 December 2026, 12:00 · 100% online · English · Live screen-shared demos (Colab/GitHub repos shared afterwards)
- **Duration:** 60 minutes total (**55 min talk + live demos**, **5 min Q&A**)
- **Tools:** Quarkfoil (slides), Jupyter Notebooks with `SeeMPS` and `seemps-galerkin`

---

## Core Narrative Strategy

1. **Quantum-computing entry point (not applied-math low-rank approximation):**
   - Motivate via the curse of dimensionality → quantum states encode $2^n$ amplitudes in $n$ qubits (polylogarithmic promise).
   - Introduce **entanglement** (Schmidt decomposition, von Neumann entropy intuitively) as what separates easy from hard quantum states.
   - Present **Matrix Product States (MPS) / Tensor Trains (TT)** and **DMRG** as the classical framework for *weakly entangled ("weakly quantum")* problems — honestly framed as a **heuristic** that captures much of the polylogarithmic advantage on classical hardware, while noting the **real physical correspondence** (any MPS can be encoded/prepared as a quantum state).
   - Connect to engineering via the **Quantics (QTT)** dyadic encoding of discretized functions: smoothness implies weak entanglement (rigorous in 1D, empirically observed via low von Neumann entropy in higher dimensions).
   - Emphasize **approximate compressed linear algebra** (MPS + MPO + truncation tolerance ↔ precision/cost trade-off) and our open-source library **SeeMPS**.
2. **Killer application in computational mechanics (`arXiv:2611.06552`):**
   - Start from small-strain linear elasticity and its **weak formulation** (familiar FEM ground).
   - Explain the conceptual unity of **Chebyshev–Galerkin**: quantum TN solvers (DMRG/AMEn) expect symmetric operators (Hamiltonians) → Galerkin preserves SPD; QTT targets smooth fields → spectral basis exploits smoothness *twice*; non-periodic BCs → Chebyshev instead of Fourier.
   - Keep the operator mapping high-level (refer to `arXiv:2611.06552` for technical details) and give major weight to **numerical results** and the **all-at-once parametric/stochastic solve** (millions of problems solved simultaneously when they vary smoothly across parameter space).
   - Close theory with honest limitations and the **direct bridge to a fault-tolerant quantum algorithm** (referencing the work-in-progress quantum Chebyshev–Galerkin construction).
3. **Interleaved structure (Theory 1 → Demo 1 → Theory 2 → Demo 2):**
   - Breaks up an online/YouTube 1-hour session into 4 clean chapters.
   - Makes MPS, truncation precision, MPOs, and TCI tangible before applying them to PDEs.
   - Finishes with an intuitive, visual mechanics demo (interactive parameter slider + clear speedup benchmark vs dense one-by-one solves).

---

## Time Budget Summary

| Block | Slides | Duration |
|---|---|---:|
| Opening (Title & Roadmap) | 1–2 | 1:30 |
| Block 1 · Theory (Quantum → Entanglement → QTT → Compressed Algebra → SeeMPS) | 3–12 | 18:00 |
| Block 1 · Live Demo 1 (`1_seemps_basics.ipynb`) | 13 + Notebook 1 | 8:30 |
| Block 2 · Theory (Weak form → Chebyshev–Galerkin QTT → Results → Quantum bridge) | 14–21 | 15:00 |
| Block 2 · Live Demo 2 (`2_parametric_mechanics.ipynb`) | 22 + Notebook 2 | 9:30 |
| Closing (Takeaways & Links) | 23 | 2:00 |
| **Subtotal** | **23 slides** | **54:30** |
| Q&A | 24 | 5:30 |
| **Total** | **24 slides** | **60:00** |

---

## Slide-by-Slide Plan

### Opening (1:30)

#### Slide 1 — Title *(0:30)*
- **Title:** *Quantum-Inspired Numerical Methods for Computational Mechanics*
- **Subtitle:** *From Quantum States to Linear Elasticity PDEs with Tensor Networks*
- **Metadata:** Juan José Rodríguez-Aldavero (QuARC · IFF-CSIC), with Ángel de la Rosa Velasco (URJC) and Juan José García-Ripoll (IFF-CSIC). UCLM Computational Mechanics Workshop.
- **Talking points:** Brief intro of who we are, collaboration with Ángel and Prof. Rena C. Yu's group, and note that everything shown runs in open notebooks shared afterwards.

#### Slide 2 — Roadmap *(1:00)*
- **Hook:** What does quantum computing have to do with structural mechanics and PDEs?
- **Visual:** 4-chapter roadmap:
  1. Part 1 · Theory: Quantum states, entanglement & QTT
  2. Part 1 · Live Demo: Compressed linear algebra & TCI with `SeeMPS`
  3. Part 2 · Theory: Chebyshev–Galerkin QTT for computational mechanics (`arXiv:2611.06552`)
  4. Part 2 · Live Demo: Solving a parametric mechanics problem all at once

---

### Block 1 · Theory: Quantum-Inspired Numerical Methods (18:00)

#### Slide 3 — [Divider] Part 1 · Quantum-Inspired Numerical Methods *(0:15)*
- Clean section break marking the start of Block 1.

#### Slide 4 — The curse of dimensionality *(1:30)*
- **Core message:** Discretized PDEs reduce to huge vectors and matrices. In engineering, dimensions are not just 3D space—design parameters, material variability, and uncertain inputs multiply unknowns exponentially ($N^d$).
- **Content:** Concrete table ($N=1000$: 1D → 8 KB, 3D → 8 GB, 6D → 8 EB) + 3D elasticity spectral example.
- **Bridge:** Memory blows up exponentially → why people look toward quantum computing.

#### Slide 5 — The quantum promise: $n$ qubits, $2^n$ amplitudes *(2:00)*
- **Core message:** Accessible intro to quantum computing for engineers: $n$ qubits encode $2^n$ complex amplitudes $|\psi\rangle = \sum_{s_1\dots s_n} \psi_{s_1\dots s_n}|s_1\dots s_n\rangle$. Up to normalization, an $n$-qubit state represents an arbitrary vector of length $2^n$.
- **Content:** Adding one qubit doubles capacity (50 qubits ≈ 18 PB); this is the basis of **polylogarithmic** quantum complexity ($O(\text{poly}\log N)$, exponential compression).
- **Bridge:** Can we access any of this on classical computers today?

#### Slide 6 — Quantum entanglement & Schmidt decomposition *(2:00)*
- **Core message:** Not all $2^n$-amplitude states are equally hard. Cutting the qubits into two halves and taking an SVD gives the **Schmidt decomposition**.
- **Content:** Two-qubit contrast: product state (rank 1, zero entanglement) vs Bell state (rank 2, entangled); singular-value decay plot.
- **Talking points:** Mention intuitively that **von Neumann entanglement entropy** and the **Schmidt rank / bond dimension $\chi$** are directly linked ($S \le \log_2 \chi$).

#### Slide 7 — Matrix-Product States, DMRG & physical correspondence *(2:30)*
- **Core message:** Repeating the Schmidt decomposition across every cut produces a chain of small tensors: a **Matrix-Product State (MPS)** / Tensor Train.
- **Content:**
  - Memory drops from $2^n$ to $O(n\chi^2)$ ($n=50, \chi=100$: 8 MB vs 18 PB).
  - **Historical roots:** Discovered decades ago in quantum physics (**DMRG**, White 1992) to simulate weakly entangled quantum systems.
  - **Real physical correspondence:** Any MPS can be explicitly encoded/prepared as an $n$-qubit quantum state (not merely a mathematical analogy).
  - **Honest framing:** Quantum-inspired methods solve "weakly quantum" problems classically, capturing much of the polylogarithmic advantage — **as a heuristic** when entanglement stays low.

#### Slide 8 — Entanglement as a compass: classical vs. quantum *(1:30)*
- **Core message:** Bond dimension $\chi(n)$ separates classical from quantum regimes.
- **Content:**
  - $\chi$ bounded → classically efficient with tensor networks (polylogarithmic scaling already achieved classically; benchmark for quantum advantage).
  - $\chi$ grows exponentially → classical compression fails → regime where a quantum computer *might* help (necessary, not sufficient due to state preparation & readout).

#### Slide 9 — Functions as quantum states: the Quantics (QTT) encoding *(2:00)*
- **Core message:** Dyadic (binary) decomposition of a $2^n$-point grid maps a discretized function directly onto the amplitudes of an $n$-qubit quantum state.
- **Content:** $j = \sum_{k=1}^n s_k 2^{n-k}$, $f(x_j) = \psi_{s_1\dots s_n}$; $s_1$ resolves coarsest scale, $s_n$ resolves finest scale (Quantics Tensor Train, QTT).

#### Slide 10 — Which functions compress? Smoothness = low entanglement *(2:00)*
- **Core message:** Smooth functions have weak correlations across distant scales, so their entanglement is small.
- **Content:**
  - Concrete ranks: $e^{ax}$ ($\chi=1$, exact product state), degree-$p$ polynomials ($\chi \le p+1$), smooth localized fields (small $\chi$), random noise ($\chi \sim 2^{n/2}$, incompressible).
  - **Rigorous vs empirical:** Compression of smooth functions is **rigorous in 1D**, and **empirically observed** in higher dimensions (small von Neumann entropy / small $\chi$), giving huge gains in high-dimensional smooth problems ($2^{40} \approx 10^{12}$ points in a few KB).

#### Slide 11 — Approximate linear algebra in compressed form *(2:00)*
- **Core message:** MPS (vectors) + **Matrix-Product Operators (MPOs)** (matrices) form a complete **approximate linear-algebra framework** operating directly in compressed form.
- **Content:**
  - Operations without decompressing: addition ($\chi_A + \chi_B$), Hadamard product ($\chi_A \chi_B$), matrix-vector product ($\chi_M \chi_A$), Kronecker product (free).
  - **Truncation tolerance = tunable precision:** SVD truncation discards singular values below $\varepsilon$. Lower tolerance → smaller $\chi$ → faster; pushing precision to the limit recovers dense-vector cost.

#### Slide 12 — Loading, solving & SeeMPS *(2:00)*
- **Core message:** Two key algorithms complete the computational toolbox, all implemented in our Python library **SeeMPS**.
- **Content:**
  - **Loading black-box functions (TCI):** Naive SVD (`from_vector`) requires building the full $2^n$ array; **Tensor Cross Interpolation (TCI)** learns the MPS from $O(n\chi^2)$ smart evaluations.
  - **Solving linear systems (DMRG / AMEn):** An SPD system $Ax=b$ is energy minimization $\min_x \frac{1}{2}x^\top A x - b^\top x$ ↔ finding the **ground state** of a quantum Hamiltonian $\min_\psi \langle\psi|H|\psi\rangle$.
  - **SeeMPS:** Open-source Python library implementing MPS/MPO algebra, TCI, solvers, and quantum-inspired numerical analysis (`pip install seemps`).

---

### Block 1 · Live Demo 1 (8:30)

#### Slide 13 — [Divider + Preview] Demo 1 · Hands-on with SeeMPS *(0:30 + 8:00 demo)*
- **Notebook:** `notebooks/1_seemps_basics.ipynb`
- **Live flow:**
  1. **Exact product state:** $e^{ax}$ by hand with $\chi=1$ on $2^{40} \approx 10^{12}$ points (80 numbers!).
  2. **Approximate linear algebra & MPOs:** Load functions via Schmidt decomposition (`MPS.from_vector`); demonstrate explicitly **truncation tolerance ↔ accuracy ↔ bond dimension $\chi$** (low precision = cheap, high precision → approaches dense); compressed sums/products & applying an **MPO operator** directly to an MPS without decompressing.
  3. **Scaling beyond naive Schmidt with TCI:** Show why `from_vector` hits a memory wall, then use **TCI** to load general 1D ($2^{40}$) and 2D ($2^{20}\times 2^{20}$) functions from a tiny number of samples.

---

### Block 2 · Theory: Chebyshev–Galerkin QTT for Computational Mechanics (15:00)

#### Slide 14 — [Divider] Part 2 · Boundary-Value Problems in Computational Mechanics *(0:15)*
- Clean section break marking the start of Block 2 (`arXiv:2611.06552`).

#### Slide 15 — Small-strain linear elasticity & the weak formulation *(1:30)*
- **Core message:** Start straight from continuum solid mechanics: small-strain linear elasticity (and general second-order elliptic BVPs with variable coefficients and mixed Dirichlet/Neumann/Robin BCs).
- **Content:** Strong form $-\nabla\cdot(\mathbb{C}:\varepsilon(u)) = f$ → **weak formulation** $a(u,v) = \ell(v)$ → symmetric positive-definite (SPD) bilinear form = minimizing elastic potential energy $\frac{1}{2}a(u,u) - \ell(u)$.

#### Slide 16 — Why Chebyshev–Galerkin? *(2:00)*
- **Core message:** Every design choice connects directly back to Block 1:
  1. **Why Galerkin (weak form) instead of finite differences or collocation?** Quantum TN solvers (DMRG/AMEn) were built for **symmetric Hamiltonians** — Galerkin preserves the **SPD** structure naturally.
  2. **Why a global spectral basis?** Since QTT targets **smooth functions** (the ones that compress!), we exploit smoothness *twice* to get **exponential convergence**.
  3. **Why Chebyshev instead of Fourier?** Handles **non-periodic** engineering boundary conditions (clamped ends, tractions, Robin BCs) without losing spectral accuracy.

#### Slide 17 — High-level mapping to QTT / MPO *(2:00)*
- **Core message:** Conceptual overview (without heavy derivations — full details in `arXiv:2611.06552`).
- **Content:** High-level pipeline diagram: weak-form building blocks (derivatives, variable coefficients, integration, Dirichlet basis recombination + Robin boundary terms) map directly to compact MPOs, preserving SPD without ever assembling dense arrays. Multi-D and coupled vector components (e.g., 3D displacement) combine cleanly via tensor products.

#### Slide 18 — The big idea: solving millions of problems at once *(2:00)*
- **Core message:** The key conceptual payoff for engineering: $u(\mathbf{x}) \to u(\mathbf{x}, \xi_1, \dots, \xi_k)$.
- **Content:** Material properties (e.g., Young's modulus), geometry, load locations, or random inputs enter as extra coordinates/qubits with no derivatives along them. Whenever the solution varies smoothly across parameter space, the whole family compresses into a single MPS and **all problems are solved simultaneously** — exponential advantage in parameter dimension!

#### Slide 19 — Results · Accuracy in 3D linear elasticity *(2:00)*
- **Core message:** Compression does not sacrifice spectral accuracy.
- **Content:** 3D linear elasticity benchmark from `arXiv:2611.06552` (`paper_3d_benchmark.png`): errors below $10^{-8}$ with spectral convergence, outperforming QTT finite differences and FEniCSx $Q_2/Q_4$ in the high-accuracy regime (with honest caveat that FD/FEM are cheaper at low/moderate accuracy).

#### Slide 20 — Results · Scale: parametric design & stochastic elasticity *(2:30)*
- **Core message:** Cost scales with bond dimension $\chi$, not total number of configurations.
- **Content:**
  - **6-parameter cantilever design** (`paper_cantilever_design.png`): $1.7\times 10^7$ designs in **one 92 s solve** (384 GiB → 6 MiB MPS; vs ~290 days solved one by one).
  - **Stochastic elasticity (10 random variables):** 12 TiB → 5 MiB ($2.4\times 10^6\times$ memory compression), doubly-exponential error decay with qubit count.

#### Slide 21 — Limitations & the direct bridge to quantum algorithms *(2:30)*
- **Core message:** Honest scope + why this is a true first step toward fault-tolerant quantum PDE solvers.
- **Content:**
  - **Limitations:** Smooth solutions and smooth/mapped geometries, low-rank compressibility, coercive SPD operators; FEM/meshfree remain indispensable for sharp cracks, singularities, and complex CAD geometries.
  - **Direct quantum mapping (work in progress):** The same Chebyshev–Galerkin weak-form factorization maps cleanly to **block encodings** for quantum linear-system algorithms (QLSAs), with folded preconditioning keeping the effective condition number bounded by coefficient contrast alone (independent of $N, d$ and parameters) and compliance readout — while the QTT rank $\chi$ serves as the exact diagnostic for when quantum advantage is possible.

---

### Block 2 · Live Demo 2 (9:30)

#### Slide 22 — [Divider + Preview] Demo 2 · Solving All Problems at Once *(0:30 + 9:00 demo)*
- **Notebook:** `notebooks/2_parametric_mechanics.ipynb`
- **Live flow:**
  1. Visual solid-mechanics / elasticity parametric problem (e.g., an elastic sheet/plate with a localized load/mass swept over **all positions $(x_0, y_0)$**, or a bar/beam with varying Young's modulus + load position — 1 or 2 parameters) solved **all at once** in well under a minute with `seemps-galerkin`.
  2. **Interactive slider** smoothly sweeping the parameter(s) from the single compressed solution.
  3. **Speedup benchmark:** QTT all-at-once solve vs solving parameter points one-by-one with dense matrices (showing seconds vs hours/days for thousands–hundreds of thousands of configurations).

---

### Closing (2:00 + 5:30 Q&A)

#### Slide 23 — Takeaways & Resources *(2:00)*
- **3 core takeaways:**
  1. **Weak entanglement = classical compressibility:** QTT turns smooth high-dimensional functions into quantum-inspired data structures with controllable accuracy.
  2. **Chebyshev–Galerkin in QTT:** Preserves the symmetric variational structure of mechanics & quantum solvers, unlocking spectral accuracy and **solving millions of parametric problems at once**.
  3. **A stepping stone to quantum computing:** The same formulation bridges directly to fault-tolerant quantum algorithms, with $\chi$ as the compass.
- **Links & QR:** Workshop repo (Colab notebooks), `SeeMPS`, `seemps-galerkin`, `arXiv:2611.06552`, acknowledgements.

#### Slide 24 — Questions *(5:30 Q&A)*
- Clean closing slide left up during Q&A.
