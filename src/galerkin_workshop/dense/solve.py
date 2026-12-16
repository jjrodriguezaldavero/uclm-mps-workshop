"""Dense Chebyshev-Galerkin solver, copied from the paper code (Galerkin/Code).

It assembles the same discretization as `seemps_galerkin` with explicit NumPy arrays,
and is used in the workshop only as a reference and as a timing baseline.
"""

import dataclasses

import numpy as np
import scipy.linalg

from seemps_galerkin.problem import (
    BoundaryProblem,
    BulkProblem,
    DirichletBoundaryCondition,
    TensorField,
)
from seemps_galerkin.typing import Vector

from .assembly import (
    assemble_dense_bulk,
    assemble_dense_robin_inplace,
    assemble_dirichlet_operators,
)
from .factories import vec_nd_chebyshev_transform


def _field_to_chebyshev(field: TensorField[Vector], inverse: bool = False) -> TensorField[Vector]:
    """Chebyshev transform of a field whose entries are NumPy arrays."""
    out = TensorField[Vector](field.field_shape, field.mesh_shape)
    for idx in np.ndindex(field.field_shape):
        entry = field[idx]
        if entry is None:
            continue
        if field.mesh_shape == ():
            out[idx] = entry
        else:
            out[idx] = vec_nd_chebyshev_transform(entry, field.mesh_shape, inverse=inverse)
    return out


def _bulk_to_chebyshev(bulk: BulkProblem[Vector]) -> BulkProblem[Vector]:
    return BulkProblem(
        mesh=bulk.mesh,
        principal=_field_to_chebyshev(bulk.principal),
        reaction=_field_to_chebyshev(bulk.reaction),
        source=_field_to_chebyshev(bulk.source),
    )


def _boundary_to_chebyshev(boundary: BoundaryProblem[Vector]) -> BoundaryProblem[Vector]:
    bcs = []
    for bc in boundary.boundary_conditions:
        changes = {"data": _field_to_chebyshev(bc.data)}
        if not isinstance(bc, DirichletBoundaryCondition):
            changes["reaction"] = _field_to_chebyshev(bc.reaction)
        bcs.append(dataclasses.replace(bc, **changes))
    return BoundaryProblem(mesh=boundary.mesh, boundary_conditions=bcs)


def solve_dense_bvp(bulk: BulkProblem[Vector], boundary: BoundaryProblem[Vector]) -> Vector:
    """Solve the Chebyshev-Galerkin system with dense linear algebra.

    Returns the Chebyshev coefficients of the solution (natural ordering).
    """
    if bulk.mesh_shape != boundary.mesh_shape:
        raise ValueError
    if bulk.m != boundary.m:
        raise ValueError

    bulk_chebyshev = _bulk_to_chebyshev(bulk)
    boundary_chebyshev = _boundary_to_chebyshev(boundary)

    A, b = assemble_dense_bulk(bulk_chebyshev)
    assemble_dense_robin_inplace(boundary_chebyshev, A, b)

    if not any(
        isinstance(bc, DirichletBoundaryCondition) for bc in boundary_chebyshev.boundary_conditions
    ):
        u = scipy.linalg.solve(
            A,
            b,
            assume_a="pos",
            check_finite=False,
            overwrite_a=True,
            overwrite_b=True,
        )
        return np.real_if_close(u)

    Z, P, lift = assemble_dirichlet_operators(boundary_chebyshev)
    Z_T = Z.T
    b -= A @ lift
    b = Z_T @ b
    AZ = A @ Z
    del A  # Reduce peak memory

    A_dirichlet = np.empty(P.shape, dtype=np.result_type(AZ, P), order="F")
    np.matmul(Z_T, AZ, out=A_dirichlet)
    A_dirichlet += P
    del AZ, P

    u_dirichlet = scipy.linalg.solve(
        A_dirichlet,
        b,
        assume_a="pos",
        lower=False,
        check_finite=False,
        overwrite_a=True,
        overwrite_b=True,
    )
    u = Z @ u_dirichlet
    u += lift
    return np.real_if_close(u)
