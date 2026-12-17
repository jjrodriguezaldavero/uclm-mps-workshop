"""QTT linear solvers (AMEn, DMRG, SciPy) and TT-FAI preconditioner."""

from .amen import DEFAULT_AMEN_STRATEGY, AMEnStats, amen_solve, amen_solve_with_stats, residual_norm
from .linear import DEFAULT_SOLVER, AMEnSolver, DMRGSolver, LinearSolver, ScipySolver
from .tt_fai import TTFAIPreconditioner, build_tt_fai

__all__ = [
    "DEFAULT_AMEN_STRATEGY",
    "DEFAULT_SOLVER",
    "AMEnSolver",
    "AMEnStats",
    "DMRGSolver",
    "LinearSolver",
    "ScipySolver",
    "TTFAIPreconditioner",
    "amen_solve",
    "amen_solve_with_stats",
    "build_tt_fai",
    "residual_norm",
]
