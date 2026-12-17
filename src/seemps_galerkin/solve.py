"""One-shot QTT Chebyshev-Galerkin boundary-value problem solver."""

from __future__ import annotations

from math import prod
from time import perf_counter

import numpy as np

from seemps.operators import mpo_as_mps, simplify_mpo
from seemps.state import MPS, Strategy, simplify

from .assembly import (
    assemble_mps_bulk,
    assemble_mps_dirichlet_operators,
    assemble_mps_robin_correction,
)
from .defaults import DEFAULT_SVD_STRATEGY
from .logger import Logger
from .problem import BoundaryProblem, BulkProblem, DirichletBoundaryCondition
from .solvers.linear import DEFAULT_SOLVER, LinearSolver
from .system import _round_mpo_fast


def solve_bvp(
    bulk: BulkProblem[MPS],
    boundary: BoundaryProblem[MPS],
    guess: MPS | None = None,
    strategy: Strategy = DEFAULT_SVD_STRATEGY,
    solver: LinearSolver = DEFAULT_SOLVER,
) -> MPS:
    """Assemble and solve a QTT Chebyshev-Galerkin elliptic BVP in one call."""
    start = perf_counter()
    if bulk.mesh_shape != boundary.mesh_shape:
        raise ValueError("Bulk and boundary mesh shapes must match")
    if bulk.m != boundary.m:
        raise ValueError("Bulk and boundary component counts must match")

    bulk_chebyshev = bulk.chebyshev_transform(strategy=strategy)
    boundary_chebyshev = boundary.chebyshev_transform(strategy=strategy)

    Logger.log("[QTT] assemble")
    ρ_A, ψ_b = assemble_mps_bulk(bulk_chebyshev, strategy)
    ρ_A_robin, ψ_b_robin = assemble_mps_robin_correction(boundary_chebyshev, strategy)
    ρ_A = simplify_mpo(ρ_A + ρ_A_robin, strategy=strategy)
    ψ_b = simplify(ψ_b + ψ_b_robin, strategy=strategy)
    Logger.dump("solve.mps.A.bond_dimensions", ρ_A.bond_dimensions())
    Logger.dump("solve.mps.b.bond_dimensions", ψ_b.bond_dimensions())
    Logger.log(
        f"[QTT] χ(A)={max(ρ_A.bond_dimensions(), default=1)}, χ(b)={ψ_b.max_bond_dimension()}"
    )

    if not any(
        isinstance(bc, DirichletBoundaryCondition) for bc in boundary_chebyshev.boundary_conditions
    ):
        Logger.dump("solve.mps.time_assembly", perf_counter() - start)
        start = perf_counter()
        ψ_u = solver.solve(ρ_A, ψ_b, guess)
        Logger.dump("solve.mps.time_solver", perf_counter() - start)
        Logger.dump("solve.mps.u.bond_dimensions", ψ_u.bond_dimensions())
        return ψ_u

    ρ_Z, ρ_P, ψ_lift = assemble_mps_dirichlet_operators(boundary_chebyshev, strategy)
    ρ_A_dir_c = _round_mpo_fast((ρ_Z.T.conj() @ ρ_A @ ρ_Z).join(), strategy)
    norm_A = float(np.real_if_close(mpo_as_mps(ρ_A_dir_c).norm()))
    N = prod(ρ_A_dir_c.physical_dimensions())
    scale = max(norm_A / N, 1.0)
    ρ_A_dirichlet = _round_mpo_fast((ρ_A_dir_c + scale * ρ_P).join(), strategy)

    ψ_b_dirichlet: MPS = simplify(ψ_b - ρ_A.apply(ψ_lift, strategy=strategy), strategy=strategy)
    ψ_b_dirichlet = ρ_Z.T.conj().apply(ψ_b_dirichlet, strategy=strategy)
    Logger.dump("solve.mps.A_dirichlet.bond_dimensions", ρ_A_dirichlet.bond_dimensions())
    Logger.dump("solve.mps.b_dirichlet.bond_dimensions", ψ_b_dirichlet.bond_dimensions())
    Logger.dump("solve.mps.lift.bond_dimensions", ψ_lift.bond_dimensions())
    Logger.dump("solve.mps.projector_scale", scale)
    Logger.log(
        f"[QTT] χ(A_D)={max(ρ_A_dirichlet.bond_dimensions(), default=1)}, "
        f"χ(b_D)={ψ_b_dirichlet.max_bond_dimension()}, s(P)={scale:.2e}"
    )

    Logger.dump("solve.mps.time_assembly", perf_counter() - start)
    start = perf_counter()
    ψ_u_dirichlet = solver.solve(ρ_A_dirichlet, ψ_b_dirichlet, guess)
    Logger.dump("solve.mps.time_solver", perf_counter() - start)

    start = perf_counter()
    ψ_u = ρ_Z.apply(ψ_u_dirichlet, strategy=strategy)
    ψ_u = simplify(ψ_u + ψ_lift, strategy=strategy)
    Logger.dump("solve.mps.time_reconstruction", perf_counter() - start)
    Logger.dump("solve.mps.u.bond_dimensions", ψ_u.bond_dimensions())
    return ψ_u


solve_mps_bvp = solve_bvp

__all__ = ["solve_bvp", "solve_mps_bvp"]
