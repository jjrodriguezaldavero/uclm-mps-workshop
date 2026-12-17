"""Chebyshev spectral transforms, differentiation MPOs, and LSB-first utilities.

Includes self-contained radix-two DCT-II / Chebyshev transforms and Chebyshev
coefficient-space differentiation MPOs (not yet present in upstream GitHub SeeMPS),
plus LSB-first bit-reversal, point-evaluation, modal de-aliasing, quadrature, and
vectorized batch MPS evaluation utilities.
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import cache

import numpy as np
from scipy.fft import dct

from seemps.analysis.mesh import ChebyshevInterval
from seemps.cython import _destructive_svd, destructively_truncate_vector
from seemps.operators import MPO, MPOList, MPOSum
from seemps.register.transforms import mpo_weighted_shifts
from seemps.state import DEFAULT_STRATEGY, MPS, CanonicalMPS, MPSSum, Simplification, Strategy

from .typing import Tensor4, Vector


# ---------------------------------------------------------------------------
# Radix-two DCT-II & Chebyshev transforms (Perera, arXiv:1503.04106)
# ---------------------------------------------------------------------------


@cache
def _dct2_layer_cores(n: int) -> tuple[tuple[Tensor4, ...], ...]:
    """Cached raw 4D cores for the orthonormal radix-two DCT-II MPO layers."""

    def _mpo_butterfly(k: int) -> MPO:
        hadamard = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2.0)
        if k == 1:
            return MPO([hadamard.reshape(1, 2, 2, 1)])
        operators = []
        for bit in range(2):
            first = np.zeros((2, 2))
            first[:, bit] = hadamard[:, bit]
            tail = [np.eye(2)[:, ::-1] if bit else np.eye(2)] * (k - 1)
            operators.append(MPO([matrix.reshape(1, 2, 2, 1) for matrix in [first, *tail]]))
        return MPOSum(operators).join()

    def _mpo_rotation(k: int) -> MPO:
        if k == 1:
            cosine, sine = np.cos(np.pi / 8), np.sin(np.pi / 8)
            matrix = np.array([[cosine, sine], [sine, -cosine]])
            return MPO([matrix.reshape(1, 2, 2, 1)])
        operators = []
        theta0 = np.pi / (4 * 2**k)
        for input_bit in range(2):
            for output_bit in range(2):
                first = np.zeros((1, 2, 2, 1))
                first[0, input_bit, output_bit, 0] = (
                    -1.0 if (input_bit, output_bit) == (1, 0) else 1.0
                )
                cores: list[np.ndarray] = [first]
                left = np.array([[np.cos(theta0), np.sin(theta0)]])
                right = np.eye(2)[:, [int(input_bit != output_bit)]]
                for site in range(1, k):
                    core = np.zeros((2, 2, 2, 2))
                    for bit in range(2):
                        theta = (bit ^ input_bit) * np.pi / 2 ** (site + 2)
                        cosine, sine = np.cos(theta), np.sin(theta)
                        target = bit ^ input_bit ^ output_bit
                        core[:, bit, target, :] = np.array([[cosine, sine], [-sine, cosine]])
                        if site == k - 1 and input_bit and bit:
                            core[:, bit, target, :] *= -1
                    if site == 1:
                        core = np.einsum("ab,bijd->aijd", left, core)
                    if site == k - 1:
                        core = np.einsum("aijb,bc->aijc", core, right)
                    cores.append(core)
                operators.append(MPO(cores))
        return MPOSum(operators).join()

    def _mpo_rotation_butterfly(k: int) -> MPO:
        tail = k - 1
        identity = MPO([np.eye(2).reshape(1, 2, 2, 1) for _ in range(tail)])
        zero = MPO([np.diag([1.0, 0.0]).reshape(1, 2, 2, 1) for _ in range(tail)])
        last = MPO([np.diag([0.0, 1.0]).reshape(1, 2, 2, 1) for _ in range(tail)])
        up = mpo_weighted_shifts(tail, [1.0], [1], periodic=False).reverse()
        down = up.T
        scale = 1.0 / np.sqrt(2.0)
        operators = []
        for input_bit, output_bit, weight, operator in (
            (0, 0, scale, identity),
            (0, 0, 1.0 - scale, zero),
            (0, 1, scale, up),
            (1, 0, scale, down),
            (1, 1, -scale, identity),
            (1, 1, -(1.0 - scale), last),
        ):
            first = np.zeros((1, 2, 2, 1))
            first[0, input_bit, output_bit, 0] = weight
            cores = list(operator)
            if output_bit:
                cores = [core[:, :, ::-1, :].copy() for core in cores]
                cores[0] *= np.array([-1.0, 1.0]).reshape(1, 1, 2, 1)
            operators.append(MPO([first, *cores]))
        return MPOSum(operators).join()

    def _mpo_select(prefix: int, dct2: MPO, dct4: MPO) -> MPO:
        if prefix == 0:
            return dct2
        transition = np.zeros((2, 2, 2, 2))
        for state in range(2):
            for bit in range(2):
                transition[state, bit, bit, (1 - state) * bit] = 1.0
        cores = [transition[[0]]] + [transition] * (prefix - 1)
        for site, (a, b) in enumerate(zip(dct2, dct4)):
            left = a.shape[0] + b.shape[0]
            right = 1 if site == dct2.size - 1 else a.shape[3] + b.shape[3]
            core = np.zeros((left, 2, 2, right))
            core[: a.shape[0], :, :, : a.shape[3]] = a
            start = 0 if site == dct2.size - 1 else a.shape[3]
            core[a.shape[0] :, :, :, start:] = b
            cores.append(core)
        return MPO(cores)

    layers = [
        _mpo_select(depth, _mpo_butterfly(n - depth), _mpo_rotation(n - depth)) for depth in range(n)
    ]
    for depth in range(n - 2, 0, -1):
        size = n - depth
        identity = MPO([np.eye(2).reshape(1, 2, 2, 1) for _ in range(size)])
        layers.append(_mpo_select(depth, identity, _mpo_rotation_butterfly(size)))
    return tuple(tuple(np.ascontiguousarray(c) for c in layer) for layer in layers)


@cache
def _chebyshev_transform_layer_cores(n: int, inverse: bool) -> tuple[tuple[Tensor4, ...], ...]:
    """Cached raw 4D cores for the 1D Chebyshev-Gauss <-> LSB-modal transform."""
    base_layers = [MPO(list(cores)) for cores in _dct2_layer_cores(n)]
    base_layers[0] = MPO([core[:, :, ::-1, :].copy() for core in base_layers[0]])

    sq2 = np.sqrt(2.0)
    sc = sq2 ** (1 - n)
    if n == 1:
        diagonal = [sq2 / sc, 1.0 / sc] if inverse else [sc / sq2, sc]
        normalization = MPO([np.diag(diagonal).reshape(1, 2, 2, 1)])
    else:
        identity = MPO([np.eye(2).reshape(1, 2, 2, 1) for _ in range(n)])
        zro = MPO([np.diag([1.0, 0.0]).reshape(1, 2, 2, 1) for _ in range(n)])
        weights = [1.0 / sc, (sq2 - 1.0) / sc] if inverse else [sc, sc * (1.0 / sq2 - 1.0)]
        normalization = MPOSum([identity, zro], weights).join()

    ordered = (
        [normalization, *[layer.T for layer in reversed(base_layers)]]
        if inverse
        else [*base_layers, normalization]
    )
    return tuple(tuple(np.ascontiguousarray(c) for c in layer) for layer in ordered)


def mpo_dct2(n: int, strategy: Strategy = DEFAULT_STRATEGY) -> MPO | MPOList:
    """Construct the orthonormal radix-two DCT-II as an MPO or MPOList."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("The DCT requires a positive integer number of sites")
    layers = [MPO(list(cores), strategy) for cores in _dct2_layer_cores(n)]
    return layers[0] if n == 1 else MPOList(layers, strategy)


def mpo_chebyshev_transform(
    n: int, inverse: bool = False, strategy: Strategy = DEFAULT_STRATEGY
) -> MPOList:
    """Construct the 1D transform between ascending Chebyshev-Gauss values and
    LSB-first bit-reversed Chebyshev coefficients (cached layer templates)."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("The Chebyshev transform requires a positive integer number of sites")
    layers = [MPO(list(cores), strategy) for cores in _chebyshev_transform_layer_cores(n, inverse)]
    return MPOList(layers, strategy)


def _chebyshev_transform_axis_slice_fft(
    cores: list[np.ndarray], inverse: bool, strategy: Strategy
) -> list[np.ndarray]:
    """Exact 1D Chebyshev-Gauss <-> LSB-modal transform on a contiguous axis slice via PocketFFT.

    Algebraically identical to applying ``mpo_chebyshev_transform(n, inverse)`` on sites
    ``[start, stop)`` while leaving all other dimensions untouched (30x-100x faster for n <= 9).
    """
    n = len(cores)
    N = 1 << n
    r_l = cores[0].shape[0]
    r_r = cores[-1].shape[2]
    t = cores[0]
    for c in cores[1:]:
        t = (t.reshape(-1, t.shape[-1]) @ c.reshape(c.shape[0], -1)).reshape(r_l, -1, c.shape[-1])

    rev = bit_reverse_indices(n)
    if not inverse:
        c_nat = dct(t[:, ::-1, :], type=2, axis=1) / N
        c_nat[:, 0, :] *= 0.5
        t_out = np.empty_like(c_nat)
        t_out[:, rev, :] = c_nat
    else:
        c_nat = t[:, rev, :].copy()
        c_nat[:, 0, :] *= 2.0
        t_out = (0.5 * dct(c_nat, type=3, axis=1))[:, ::-1, :]

    if n == 1:
        return [np.ascontiguousarray(t_out).reshape(r_l, 2, r_r)]

    out_cores: list[np.ndarray] = []
    cur = np.ascontiguousarray(t_out)
    r_cur = r_l
    strat = strategy.replace(normalize=False)
    for _ in range(n - 1):
        mat = cur.reshape(r_cur * 2, -1).copy(order="C")
        u, s, vh = _destructive_svd(mat)
        destructively_truncate_vector(s, strat)
        keep = max(1, len(s))
        out_cores.append(u[:, :keep].reshape(r_cur, 2, keep))
        cur = (s[:keep, None] * vh[:keep, :]).reshape(keep, -1, r_r)
        r_cur = keep
    out_cores.append(cur.reshape(r_cur, 2, r_r))
    return out_cores


def mps_chebyshev_transform(
    mps: MPS,
    sites_per_dimension: Sequence[int],
    dimensions: Sequence[int] | None = None,
    inverse: bool = False,
    strategy: Strategy = DEFAULT_STRATEGY,
) -> MPS:
    """Transform selected axes between Chebyshev-Gauss grid values and LSB-modal coefficients.

    Uses exact PocketFFT slice transforms for axes with ``n <= 9`` (``N <= 512``) after
    local canonicalization, and falls back to cached radix-two DCT-II MPO layers for larger axes.
    """
    sites = list(sites_per_dimension)
    if any(n < 1 for n in sites) or sum(sites) != mps.size:
        raise ValueError("The dimension sites must match the MPS size")
    axes = list(range(len(sites))) if dimensions is None else list(dimensions)
    if len(set(axes)) != len(axes) or any(axis < 0 or axis >= len(sites) for axis in axes):
        raise ValueError("Invalid dimensions")

    offsets = np.cumsum([0, *sites])
    state = mps
    for axis in axes:
        start, stop = int(offsets[axis]), int(offsets[axis + 1])
        n_a = stop - start
        if n_a <= 9:
            # Canonicalize around start so external bonds are exact isometries for optimal SVD
            canon = CanonicalMPS(list(state), center=start, normalize=False)
            cores = list(canon)
            cores[start:stop] = _chebyshev_transform_axis_slice_fft(
                cores[start:stop], inverse=inverse, strategy=strategy
            )
            state = MPS(cores)
        else:
            axis_sites = list(range(start, stop))
            fast_strat = strategy.replace(simplify=Simplification.CANONICAL_FORM, normalize=False)
            transform = mpo_chebyshev_transform(
                n_a, inverse=inverse, strategy=fast_strat
            ).extend(mps.size, sites=axis_sites)
            state = transform.apply(state)
    return state


# ---------------------------------------------------------------------------
# Chebyshev spectral differentiation in coefficient space
# ---------------------------------------------------------------------------


@cache
def _coefficient_derivative_cores(n: int) -> tuple[Tensor4, ...]:
    """Cached raw 4D cores for the MSB-first Chebyshev coefficient derivative MPO."""

    def core_at(site: int) -> Tensor4:
        weight = 2.0 ** (n - site)
        core = np.zeros((6, 2, 2, 6))
        core[0, 0, 0, 0] = 1.0
        core[0, 1, 1, 0] = 1.0
        core[0, 1, 0, 2] = 1.0
        core[0, 1, 0, 3] = weight
        core[0, 1, 1, 5] = weight
        core[1, :, 0, 1] = 1.0
        core[1, 1, 0, 4] = -0.5 * weight
        core[2, :, :, 2] = 1.0
        core[2, 1, :, 3] = weight
        core[3, :, :, 3] = 1.0
        core[4, :, 0, 4] = 1.0
        core[5, 0, 0, 5] = 1.0
        core[5, 1, 1, 5] = 1.0
        core[5, 1, 0, 3] = 1.0
        return core

    cores = [core_at(site) for site in range(n)]
    cores[0] = (cores[0][0] + cores[0][1])[None, ...]
    cores[-1] = (cores[-1][..., 3] + cores[-1][..., 4])[..., None]
    cores[-1] *= np.array([[0.0, 1.0], [1.0, 0.0]])[None, :, :, None]
    mpo = MPO(cores).T
    return tuple(np.ascontiguousarray(c) for c in mpo)


def _coefficient_derivative_mpo(n: int, strategy: Strategy = DEFAULT_STRATEGY) -> MPO:
    """MSB-first Chebyshev coefficient-space differentiation MPO (cached)."""
    return MPO(list(_coefficient_derivative_cores(n)), strategy)


def chebyshev_derivative_mpo(
    order: int, interval: ChebyshevInterval, strategy: Strategy = DEFAULT_STRATEGY
) -> MPOList:
    """Construct a nodal Chebyshev spectral differentiation operator as an MPOList."""
    if not isinstance(order, int) or isinstance(order, bool) or order < 0:
        raise ValueError("The derivative order must be a nonnegative integer")
    if not (
        isinstance(interval, ChebyshevInterval)
        and not interval.endpoints
        and interval.size >= 2
        and interval.size & (interval.size - 1) == 0
        and interval.length() != 0
    ):
        raise ValueError("Invalid Chebyshev interval")

    n = interval.size.bit_length() - 1
    transform = mpo_chebyshev_transform(n, strategy=strategy)
    transform_inverse = mpo_chebyshev_transform(n, inverse=True, strategy=strategy)
    derivatives: list[MPO] = []
    if order:
        derivative = _coefficient_derivative_mpo(n, strategy).reverse()
        derivatives = [derivative] * order
        derivatives[0] = (2.0 / interval.length()) ** order * derivatives[0]
    return MPOList([*transform.mpos, *derivatives, *transform_inverse.mpos], strategy)


def chebyshev_derivative(
    mps: MPS | MPSSum,
    order: int,
    interval: ChebyshevInterval,
    strategy: Strategy = DEFAULT_STRATEGY,
) -> MPS | MPSSum:
    """Differentiate an MPS on a power-of-two Chebyshev-Gauss grid."""
    if not isinstance(order, int) or isinstance(order, bool) or order < 0:
        raise ValueError("The derivative order must be a nonnegative integer")
    if not (
        isinstance(interval, ChebyshevInterval)
        and not interval.endpoints
        and interval.size >= 2
        and interval.size & (interval.size - 1) == 0
        and interval.length() != 0
    ):
        raise ValueError("Invalid Chebyshev interval")

    n = interval.size.bit_length() - 1
    if mps.size != n:
        raise ValueError("The state size does not match the Chebyshev grid")

    coefficients = mpo_chebyshev_transform(n, strategy=strategy).apply(mps, simplify=False)
    if order:
        derivative = _coefficient_derivative_mpo(n, strategy).reverse()
        derivatives = [derivative] * order
        derivatives[0] = (2.0 / interval.length()) ** order * derivatives[0]
        for derivative in derivatives:
            coefficients = derivative.apply(coefficients)
    return mpo_chebyshev_transform(n, inverse=True, strategy=strategy).apply(coefficients)


# ---------------------------------------------------------------------------
# LSB-first Chebyshev modal utilities (bit-reversal, evaluation, de-aliasing)
# ---------------------------------------------------------------------------


@cache
def bit_reverse_indices(n: int) -> np.ndarray:
    """Return array `rev` of length 2^n where `rev[k]` is the LSB-first index of mode `k`."""
    idx = np.arange(1 << n, dtype=np.int64)
    rev = np.zeros_like(idx)
    for bit in range(n):
        rev |= ((idx >> bit) & 1) << (n - 1 - bit)
    return rev


def mps_chebyshev_eval_1d(n: int, xi: float) -> MPS:
    """Rank-1 or low-rank MPS evaluating an LSB-first Chebyshev expansion at `xi in [-1, 1]`.

    At `xi = ±1` and `xi = 0`, returns an exact rank-1 MPS without allocating a length-2^n vector.
    For general `xi in [-1, 1]`, evaluates `T_k(xi) = cos(k arccos(xi))` in LSB-first order.
    """
    if xi == 1.0:
        return MPS([np.ones((1, 2, 1), dtype=np.float64) for _ in range(n)])
    if xi == -1.0:
        sign = np.array([1.0, -1.0], dtype=np.float64).reshape(1, 2, 1)
        one = np.ones((1, 2, 1), dtype=np.float64)
        return MPS([sign] + [one] * (n - 1))
    if xi == 0.0:
        c0 = np.array([1.0, 0.0], dtype=np.float64).reshape(1, 2, 1)
        if n == 1:
            return MPS([c0])
        c1 = np.array([1.0, -1.0], dtype=np.float64).reshape(1, 2, 1)
        one = np.ones((1, 2, 1), dtype=np.float64)
        return MPS([c0, c1] + [one] * (n - 2))

    # General xi in (-1, 1): exact rank-2 trigonometric QTT in LSB-first order!
    # T_k(xi) = cos(k * theta) = Re(exp(i * k * theta)), with k = sum_{b=0}^{n-1} bit_b * 2^b.
    theta = float(np.arccos(np.clip(xi, -1.0, 1.0)))
    cores: list[np.ndarray] = []
    for bit in range(n):
        angle = theta * (1 << bit)
        c, s = np.cos(angle), np.sin(angle)
        R = np.array([[c, -s], [s, c]], dtype=np.float64)
        if n == 1:
            core = np.array([1.0, c], dtype=np.float64).reshape(1, 2, 1)
        elif bit == 0:
            core = np.zeros((1, 2, 2), dtype=np.float64)
            core[0, 0, :] = [1.0, 0.0]
            core[0, 1, :] = [c, s]
        elif bit == n - 1:
            core = np.zeros((2, 2, 1), dtype=np.float64)
            core[:, 0, 0] = [1.0, 0.0]
            core[:, 1, 0] = [c, -s]
        else:
            core = np.zeros((2, 2, 2), dtype=np.float64)
            core[:, 0, :] = np.eye(2)
            core[:, 1, :] = R.T
        cores.append(core)
    return MPS(cores)


def mpo_modal_lowpass_1d(n: int, k_cut: int) -> MPO:
    """Diagonal MPO keeping LSB-first Chebyshev modes `0 <= k < k_cut` (e.g. Orszag 2/3 rule)."""
    N = 1 << n
    if not 0 < k_cut <= N:
        raise ValueError(f"k_cut={k_cut} must be in (0, {N}]")
    if k_cut == N:
        return MPO([np.eye(2, dtype=np.float64).reshape(1, 2, 2, 1)] * n)
    # Power-of-two cutoff k_cut = 2^p is an exact rank-1 projector on trailing MSB bits!
    if k_cut & (k_cut - 1) == 0:
        p = k_cut.bit_length() - 1
        eye = np.eye(2, dtype=np.float64).reshape(1, 2, 2, 1)
        zero = np.diag([1.0, 0.0]).reshape(1, 2, 2, 1)
        return MPO([eye] * p + [zero] * (n - p))
    rev = bit_reverse_indices(n)
    mask = np.zeros(N, dtype=np.float64)
    mask[rev[:k_cut]] = 1.0
    m = MPS.from_vector(mask, dimensions=[2] * n, normalize=False)
    return MPO([np.einsum("aib,ij->aijb", core, np.eye(2)) for core in m])


def mpo_modal_dealiasing(
    sites_per_dimension: Sequence[int],
    cutoffs: Sequence[int] | None = None,
    *,
    n_extra_sites: int = 0,
) -> MPO:
    """ND Chebyshev modal de-aliasing filter MPO (defaults to Orszag 2/3 rule per axis)."""
    cuts = (
        [max(1, (2 * (1 << n)) // 3) for n in sites_per_dimension]
        if cutoffs is None
        else list(cutoffs)
    )
    cores: list[Tensor4] = []
    for n, k_cut in zip(sites_per_dimension, cuts):
        cores.extend(mpo_modal_lowpass_1d(n, k_cut)._data)
    if n_extra_sites > 0:
        eye = np.eye(2, dtype=np.float64).reshape(1, 2, 2, 1)
        cores.extend([eye] * n_extra_sites)
    return MPO(cores)


def chebyshev_gauss_weights_1d(n: int, start: float = -1.0, stop: float = 1.0) -> Vector:
    """Exact non-weighted integral quadrature weights for `int_{start}^{stop} f(x) dx`
    on the ascending 2^n Chebyshev-Gauss grid."""
    N = 1 << n
    moments = np.zeros(N, dtype=np.float64)
    rev = bit_reverse_indices(n)
    for k in range(0, N, 2):
        moments[rev[k]] = 2.0 / (1.0 - k * k)
    T_fwd = np.real_if_close(mpo_chebyshev_transform(n, inverse=False).to_matrix())
    return 0.5 * (stop - start) * (moments @ T_fwd)


def eval_mps_batch(mps: MPS, indices: np.ndarray) -> np.ndarray:
    """Evaluate a scalar MPS at a batch of multi-indices `indices` of shape `(B, L)`.

    Vectorized batched BLAS matmul across MPS cores (zero Python loop over batch items).
    """
    B, L = indices.shape
    v = np.ones((B, 1, 1), dtype=mps[0].dtype)
    for site in range(L):
        selected = mps[site][:, indices[:, site], :].transpose(1, 0, 2)  # (B, r_l, r_r)
        v = np.matmul(v, selected)
    return np.real_if_close(v[:, 0, 0])


__all__ = [
    "_coefficient_derivative_mpo",
    "bit_reverse_indices",
    "chebyshev_derivative",
    "chebyshev_derivative_mpo",
    "chebyshev_gauss_weights_1d",
    "eval_mps_batch",
    "mpo_chebyshev_transform",
    "mpo_dct2",
    "mpo_modal_dealiasing",
    "mpo_modal_lowpass_1d",
    "mps_chebyshev_eval_1d",
    "mps_chebyshev_transform",
]
