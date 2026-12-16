"""Dense reference solver (explicit arrays), copied from the paper code."""

from .factories import vec_nd_chebyshev_transform
from .solve import solve_dense_bvp

__all__ = ["solve_dense_bvp", "vec_nd_chebyshev_transform"]
