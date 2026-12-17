"""Tensor-network (QTT) Chebyshev-Galerkin solver for elliptic boundary-value problems."""

from .defaults import DEFAULT_SVD_STRATEGY, DEFAULT_TOLERANCE
from .logger import Logger
from .problem import (
    BoundaryCondition,
    BoundaryFace,
    BoundaryProblem,
    BulkProblem,
    DirichletBoundaryCondition,
    RobinBoundaryCondition,
    TensorField,
    field_to_mps,
    homogeneous_dirichlet,
    homogeneous_neumann,
)
from .solve import solve_bvp, solve_mps_bvp
from .solvers.amen import (
    DEFAULT_AMEN_STRATEGY,
    AMEnStats,
    amen_solve,
    amen_solve_with_stats,
    residual_norm,
)
from .solvers.linear import DEFAULT_SOLVER, AMEnSolver, DMRGSolver, LinearSolver, ScipySolver
from .solvers.tt_fai import TTFAIPreconditioner, build_tt_fai
from .spectral import (
    bit_reverse_indices,
    chebyshev_derivative,
    chebyshev_derivative_mpo,
    chebyshev_gauss_weights_1d,
    eval_mps_batch,
    mpo_chebyshev_transform,
    mpo_dct2,
    mpo_modal_dealiasing,
    mpo_modal_lowpass_1d,
    mps_chebyshev_eval_1d,
    mps_chebyshev_transform,
)
from .system import GalerkinSystem, assemble_galerkin_system

__all__ = [
    "DEFAULT_AMEN_STRATEGY",
    "DEFAULT_SOLVER",
    "DEFAULT_SVD_STRATEGY",
    "DEFAULT_TOLERANCE",
    "AMEnSolver",
    "AMEnStats",
    "BoundaryCondition",
    "BoundaryFace",
    "BoundaryProblem",
    "BulkProblem",
    "DMRGSolver",
    "DirichletBoundaryCondition",
    "GalerkinSystem",
    "LinearSolver",
    "Logger",
    "RobinBoundaryCondition",
    "ScipySolver",
    "TTFAIPreconditioner",
    "TensorField",
    "amen_solve",
    "amen_solve_with_stats",
    "assemble_galerkin_system",
    "bit_reverse_indices",
    "build_tt_fai",
    "chebyshev_derivative",
    "chebyshev_derivative_mpo",
    "chebyshev_gauss_weights_1d",
    "eval_mps_batch",
    "field_to_mps",
    "homogeneous_dirichlet",
    "homogeneous_neumann",
    "mpo_chebyshev_transform",
    "mpo_dct2",
    "mpo_modal_dealiasing",
    "mpo_modal_lowpass_1d",
    "mps_chebyshev_eval_1d",
    "mps_chebyshev_transform",
    "residual_norm",
    "solve_bvp",
    "solve_mps_bvp",
]
