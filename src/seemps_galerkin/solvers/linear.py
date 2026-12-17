"""Linear solvers for MPS/MPO systems: SciPy dense, DMRG, and built-in AMEn + TT-FAI."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Final, Literal, Protocol

import numpy as np
import scipy.linalg

from seemps.operators import MPO
from seemps.solve import dmrg_solve
from seemps.state import MPS, CanonicalMPS, Strategy

from ..defaults import DEFAULT_SVD_STRATEGY, DEFAULT_TOLERANCE
from ..logger import Logger
from .amen import AMEnStats, amen_solve_with_stats
from .tt_fai import TTFAIPreconditioner


class LinearSolver(Protocol):
    def solve(self, ρ_A: MPO, ψ_b: MPS, ψ_guess: MPS | None = None) -> MPS: ...


@dataclass
class ScipySolver:
    verbose: bool = False

    def solve(self, ρ_A: MPO, ψ_b: MPS, ψ_guess: MPS | None = None) -> MPS:
        max_dimension = 2**14
        dimension = int(np.prod(ψ_b.physical_dimensions()))
        if dimension > max_dimension:
            raise ValueError(f"Refusing dense solve: matrix dimension is {dimension}.")

        A_dense = ρ_A.to_matrix()
        b_dense = ψ_b.to_vector()

        u = scipy.linalg.solve(A_dense, b_dense)
        ψ = MPS.from_vector(
            u, dimensions=ψ_b.physical_dimensions(), normalize=False, strategy=DEFAULT_SVD_STRATEGY
        )

        Logger.dump("solve.scipy.dimension", dimension)
        Logger.dump("solve.scipy.u.bond_dimensions", ψ.bond_dimensions())
        if self.verbose or Logger.is_active():
            cond = np.linalg.cond(A_dense)
            Logger.dump("solve.scipy.condition_number", cond)
            warning = ""
            if cond > 1e14:
                warning = ", singular"
            elif cond > 1e6:
                warning = ", ill-conditioned"
            level = 0 if self.verbose else 1
            Logger.log(
                f"[SciPy] N={dimension}, κ={cond:.2e}, χ={ψ.max_bond_dimension()}{warning}",
                level=level,
            )
        return ψ


@dataclass
class DMRGSolver:
    maxiter: int = 10
    atol: float = 0.0
    rtol: float = DEFAULT_TOLERANCE
    strategy: Strategy = DEFAULT_SVD_STRATEGY
    method: Literal["cg", "bicg", "bicgstab"] = "cg"

    def solve(self, ρ_A: MPO, ψ_b: MPS, ψ_guess: MPS | None = None) -> MPS:
        initial = ψ_b if ψ_guess is None else ψ_guess
        guess = CanonicalMPS([core.copy() for core in initial], center=0, normalize=False)
        ψ, residual = dmrg_solve(
            ρ_A,
            ψ_b,
            guess,
            maxiter=self.maxiter,
            atol=self.atol,
            rtol=self.rtol,
            strategy=self.strategy,
            method=self.method,
        )
        Logger.dump("solve.dmrg.residual", residual)
        Logger.dump("solve.dmrg.u.bond_dimensions", ψ.bond_dimensions())
        Logger.log(f"[DMRG] χ={ψ.max_bond_dimension()}, r={residual:.2e}")
        return ψ


@dataclass
class AMEnSolver:
    """Built-in 1-site AMEn solver supporting None, Jacobi, Block-Jacobi, and TT-FAI.

    For repeated solves with the same SPD operator ``A`` (e.g. DDCM, implicit dynamics,
    DDI, parametric sweeps), call ``solver.fit(A)`` once or pass a pre-built
    ``TTFAIPreconditioner`` to amortize the TT-FAI build across all solves.
    """

    maxiter: int = 20
    atol: float = 0.0
    rtol: float = DEFAULT_TOLERANCE
    strategy: Strategy = field(
        default_factory=lambda: DEFAULT_SVD_STRATEGY.replace(
            tolerance=1e-14, max_bond_dimension=128
        )
    )
    method: Literal["cg", "gmres"] = "cg"
    enrichment_rank: int = 2
    residual_rank: int = 8
    preconditioner: (
        Literal["jacobi", "block_jacobi", "block-jacobi-left", "block-jacobi-right", "tt_fai"]
        | TTFAIPreconditioner
        | None
    ) = "jacobi"
    tt_fai_chi: int = 8
    tt_fai_row_balanced: bool = True
    block_side: Literal["left", "right", "auto"] = "left"
    max_local_iter: int | None = None
    last_stats: AMEnStats | None = field(default=None, init=False, repr=False, compare=False)

    def fit(self, ρ_A: MPO) -> TTFAIPreconditioner:
        """Pre-build and cache a TT-FAI preconditioner on ``ρ_A`` for repeated solves."""
        prec = TTFAIPreconditioner.fit(
            ρ_A, chi=self.tt_fai_chi, row_balanced=self.tt_fai_row_balanced
        )
        self.preconditioner = prec
        return prec

    def solve(self, ρ_A: MPO, ψ_b: MPS, ψ_guess: MPS | None = None) -> MPS:
        prec_mode: (
            Literal["jacobi", "block_jacobi", "block-jacobi-left", "block-jacobi-right", "tt_fai"]
            | None
        )
        G_L: MPO | None = None

        if isinstance(self.preconditioner, TTFAIPreconditioner):
            prec_mode = "tt_fai"
            G_L = self.preconditioner.G_L
        elif self.preconditioner == "tt_fai":
            prec = TTFAIPreconditioner.fit(
                ρ_A, chi=self.tt_fai_chi, row_balanced=self.tt_fai_row_balanced
            )
            prec_mode = "tt_fai"
            G_L = prec.G_L
        else:
            prec_mode = self.preconditioner

        stats = amen_solve_with_stats(
            ρ_A,
            ψ_b,
            guess=ψ_guess,
            maxiter=self.maxiter,
            atol=self.atol,
            rtol=self.rtol,
            strategy=self.strategy,
            method=self.method,
            enrichment_rank=self.enrichment_rank,
            residual_rank=self.residual_rank,
            preconditioner=prec_mode,
            G_L=G_L,
            block_side=self.block_side,
            max_local_iter=self.max_local_iter,
        )
        self.last_stats = stats
        Logger.dump("solve.amen.u.bond_dimensions", stats.solution.bond_dimensions())
        Logger.dump("solve.amen.cg_iters", stats.cg_iters)
        Logger.dump("solve.amen.residual", stats.residual)
        Logger.log(
            f"[AMEn] χ={stats.max_rank}, sweeps={stats.sweeps:g}, "
            f"cg={stats.cg_iters}, r={stats.residual:.2e}"
        )
        return stats.solution


DEFAULT_SOLVER: Final[LinearSolver] = AMEnSolver()

__all__ = [
    "DEFAULT_SOLVER",
    "AMEnSolver",
    "DMRGSolver",
    "LinearSolver",
    "ScipySolver",
]
