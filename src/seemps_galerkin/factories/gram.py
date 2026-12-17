from __future__ import annotations

from collections.abc import Sequence
from functools import cache

import numpy as np

from seemps.operators import MPO, MPOSum, simplify_mpo
from seemps.state import MPS, Simplification, Strategy, Truncation

from ..defaults import DEFAULT_SVD_STRATEGY
from ..logger import Logger
from .multiplication import _mpo_slice_add, _mpo_slice_subtract, mpo_nd_mult
from .utils import mpo_identity, mpo_tensor_product, mps_insert_zero_site

GRAM_STRATEGY = Strategy(
    method=Truncation.RELATIVE_SINGULAR_VALUE,
    tolerance=1e-15,
    simplification_tolerance=1e-15,
    simplify=Simplification.CANONICAL_FORM,
)


@cache
def _mps_gram_weights_cores(n: int) -> tuple[np.ndarray, ...]:
    k = np.arange(1 << n)
    w = np.zeros(1 << n, dtype=float)
    even = k % 2 == 0
    w[even] = 2.0 / (1.0 - k[even] ** 2)
    reversal = np.zeros_like(k)
    for bit in range(n):
        reversal |= ((k >> bit) & 1) << (n - 1 - bit)
    mps = MPS.from_vector(w[reversal], [2] * n, strategy=GRAM_STRATEGY, normalize=False)
    return tuple(np.ascontiguousarray(c) for c in mps)


def mps_gram_weights(n: int) -> MPS:
    """QTT of w_k = ∫T_k = 2/(1-k²) for even k and 0 for odd k, 0 ≤ k < 2ⁿ, LSB-first."""
    return MPS(list(_mps_gram_weights_cores(n)))


@cache
def _mpo_gram_cores(n: int) -> tuple[np.ndarray, ...]:
    if n < 1:
        raise ValueError("Gram MPO requires n >= 1")
    ψ_w = mps_gram_weights(n + 1)
    cores = ψ_w._data
    terms = [
        MPO(_mpo_slice_add(cores)),
        MPO(_mpo_slice_subtract(cores, is_upper=False)),
        MPO(_mpo_slice_subtract(cores, is_upper=True)),
        mpo_identity(n + 1),
    ]
    data = list(MPOSum(terms, [0.5, 0.5, 0.5, -1.0]).join()._data)
    last = data.pop()[:, 0, 0, :]
    data[-1] = np.tensordot(data[-1], last, axes=(3, 0))
    mpo = simplify_mpo(MPO(data), strategy=GRAM_STRATEGY)
    return tuple(np.ascontiguousarray(c) for c in mpo)


def mpo_gram(n: int) -> MPO:
    """Chebyshev Gram matrix G_ij = ∫T_i T_j over 0 ≤ i, j < 2ⁿ, as an LSB-first MPO (cached)."""
    if n < 1:
        raise ValueError("Gram MPO requires n >= 1")
    mpo = MPO(list(_mpo_gram_cores(n)))
    Logger.log(f"[Gram MPO] n={n}, χ={max(mpo.bond_dimensions(), default=1)}", level=2)
    Logger.dump("gram.TT.bond_dimensions", mpo.bond_dimensions())
    return mpo


def mpo_nd_gram(
    sites_per_dimension: Sequence[int], svd_strategy: Strategy = DEFAULT_SVD_STRATEGY
) -> MPO:
    mpos = [simplify_mpo(mpo_gram(n_k), strategy=svd_strategy) for n_k in sites_per_dimension]
    return mpo_tensor_product(mpos)


def mpo_weighted_gram(
    ψ: MPS,
    sites_per_dimension: Sequence[int],
    svd_strategy: Strategy = DEFAULT_SVD_STRATEGY,
    ρ_G_expand: MPO | None = None,
) -> MPO:
    if ψ.size != sum(sites_per_dimension):
        raise ValueError("MPS size must equal sum(sites_per_dimension)")

    ψ_expand = ψ.copy()
    offset = 0
    for n in sites_per_dimension:
        ψ_expand = mps_insert_zero_site(ψ_expand, offset + n)
        offset += n + 1

    sites_expand = [n + 1 for n in sites_per_dimension]
    ρ_Q_expand = simplify_mpo(mpo_nd_mult(ψ_expand, sites_expand), strategy=svd_strategy)

    if ρ_G_expand is None:
        ρ_G_expand = mpo_nd_gram(sites_expand, svd_strategy)
    elif ρ_G_expand.size != sum(sites_expand):
        raise ValueError("ρ_G_expand size does not match expanded sites")

    ρ_QG_expand = (ρ_G_expand @ ρ_Q_expand).join()

    data = list(ρ_QG_expand._data)
    positions = np.cumsum(sites_expand) - 1
    for pos in reversed(positions.tolist()):
        core = data.pop(pos)[:, 0, 0, :]
        if pos < len(data):
            data[pos] = np.tensordot(core, data[pos], axes=(1, 0))
        else:
            data[pos - 1] = np.tensordot(data[pos - 1], core, axes=(3, 0))
    return simplify_mpo(MPO(data), strategy=svd_strategy)
