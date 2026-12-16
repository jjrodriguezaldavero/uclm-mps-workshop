"""Dense baseline for the membrane notebook: one Chebyshev-Galerkin solve per tension value."""

from collections.abc import Callable

import numpy as np
from seemps.analysis.mesh import ChebyshevInterval, Mesh
from seemps_galerkin.problem import (
    BoundaryFace,
    BoundaryProblem,
    BulkProblem,
    DirichletBoundaryCondition,
    TensorField,
)

from .dense import solve_dense_bvp, vec_nd_chebyshev_transform


def solve_dense_membrane(
    n: int, tension: float, kappa: float, load: Callable[[np.ndarray, np.ndarray], np.ndarray]
) -> np.ndarray:
    """Solve -T Δu + κ u = -p(x, y) on [-1, 1]², u = 0 on the edges, for ONE tension T.

    Uses 2^n x 2^n Chebyshev modes and explicit (dense) matrices.
    Returns the deflection at the Chebyshev nodes, as an array of shape (2^n, 2^n).
    """
    N = 2**n
    interval = ChebyshevInterval(-1.0, 1.0, N)
    mesh = Mesh([interval, interval])
    x = interval.to_vector()
    X, Y = np.meshgrid(x, x, indexing="ij")

    principal = TensorField((2, 2, 1, 1), mesh.dimensions)
    principal[0, 0, 0, 0] = principal[1, 1, 0, 0] = np.full(N * N, tension)
    reaction = TensorField((1, 1), mesh.dimensions)
    reaction[0, 0] = np.full(N * N, kappa)
    source = TensorField((1,), mesh.dimensions)
    source[0] = -load(X, Y).ravel()

    conditions = []
    for dim in (0, 1):
        for is_left in (True, False):
            data = TensorField((1,), (N,))
            data[0] = np.zeros(N)
            conditions.append(DirichletBoundaryCondition(BoundaryFace(dim, is_left), data))

    coefficients = solve_dense_bvp(
        BulkProblem(mesh, principal, reaction, source), BoundaryProblem(mesh, conditions)
    )
    return vec_nd_chebyshev_transform(coefficients, (N, N), inverse=True).reshape(N, N)
