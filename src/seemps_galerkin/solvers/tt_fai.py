"""Row-balanced Factorized Approximate Inverse preconditioner in TT format (TT-FAI).

Based on Torrente Badia, Pérez García, Garcia-Saez, Carignano (arXiv:2611.03859),
enhanced with row-balanced diagonal weighting (rhs = vec(diag(A)^{1/2})) to eliminate
diagonal row starvation on strongly varying Chebyshev-Galerkin stiffness matrices,
plus zero-cost parametric lifting ``G_L ⊗ I`` for high-dimensional parametric/UQ systems.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from time import perf_counter
from typing import Any, Literal

import numpy as np

from seemps.analysis.cross import (
    BlackBoxComposeMPS,
    CrossStrategyPRRLU,
    cross_interpolation,
)
from seemps.operators import MPO, mpo_as_mps, mps_as_mpo
from seemps.operators.projectors import diagonal_mpo_from_mps
from seemps.state import (
    MPS,
    NO_TRUNCATION,
    CanonicalMPS,
    Simplification,
    Strategy,
    Truncation,
    random_mps,
    scprod,
    simplify,
)

from ..factories.utils import mpo_identity, mpo_tensor_product
from .amen import amen_solve_with_stats


def lower_triangular_mask_mpo(dims: Sequence[int]) -> MPO:
    """Exact bond-dimension-2 lower-triangular mask MPO P_L (i >= j)."""
    n = len(dims)
    if n == 0:
        raise ValueError("dims must be non-empty")

    def _blocks(d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        I_d = np.eye(d, dtype=np.float64)
        O_d = np.ones((d, d), dtype=np.float64)
        return I_d, O_d, np.tril(O_d, k=0), np.tril(O_d, k=-1)

    if n == 1:
        _, _, L_d, _ = _blocks(dims[0])
        return MPO([L_d.reshape(1, dims[0], dims[0], 1)])

    cores: list[np.ndarray] = []
    I_0, _, _, J_0 = _blocks(dims[0])
    c0 = np.zeros((1, dims[0], dims[0], 2), dtype=np.float64)
    c0[0, :, :, 0], c0[0, :, :, 1] = I_0, J_0
    cores.append(c0)

    for d in dims[1:-1]:
        I_k, O_k, _, J_k = _blocks(d)
        ck = np.zeros((2, d, d, 2), dtype=np.float64)
        ck[0, :, :, 0], ck[0, :, :, 1], ck[1, :, :, 1] = I_k, J_k, O_k
        cores.append(ck)

    _, O_n, L_n, _ = _blocks(dims[-1])
    cn = np.zeros((2, dims[-1], dims[-1], 1), dtype=np.float64)
    cn[0, :, :, 0], cn[1, :, :, 0] = L_n, O_n
    cores.append(cn)
    return MPO(cores)


def strictly_upper_mask_mpo(dims: Sequence[int]) -> MPO:
    """Exact bond-dimension-2 strictly-upper mask MPO P_U = O - P_L (i < j)."""
    n = len(dims)
    if n == 0:
        raise ValueError("dims must be non-empty")

    def _blocks(d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        I_d = np.eye(d, dtype=np.float64)
        O_d = np.ones((d, d), dtype=np.float64)
        return I_d, O_d, np.triu(O_d, k=1)

    if n == 1:
        _, _, U_d = _blocks(dims[0])
        return MPO([U_d.reshape(1, dims[0], dims[0], 1)])

    cores: list[np.ndarray] = []
    I_0, _, U_0 = _blocks(dims[0])
    c0 = np.zeros((1, dims[0], dims[0], 2), dtype=np.float64)
    c0[0, :, :, 0], c0[0, :, :, 1] = I_0, U_0
    cores.append(c0)

    for d in dims[1:-1]:
        I_k, O_k, U_k = _blocks(d)
        ck = np.zeros((2, d, d, 2), dtype=np.float64)
        ck[0, :, :, 0], ck[0, :, :, 1], ck[1, :, :, 1] = I_k, U_k, O_k
        cores.append(ck)

    _, O_n, U_n = _blocks(dims[-1])
    cn = np.zeros((2, dims[-1], dims[-1], 1), dtype=np.float64)
    cn[0, :, :, 0], cn[1, :, :, 0] = U_n, O_n
    cores.append(cn)
    return MPO(cores)


def _fast_svd_compress_mpo(op: MPO, tol: float, max_bond_dimension: int = 1000) -> MPO:
    """Two-pass TT-rounding (orthogonalize left-to-right, then SVD truncate right-to-left)."""
    psi = mpo_as_mps(op)
    n = psi.size
    strat = Strategy(
        method=Truncation.RELATIVE_SINGULAR_VALUE,
        tolerance=tol,
        max_bond_dimension=max_bond_dimension,
        simplify=Simplification.DO_NOT_SIMPLIFY,
        normalize=False,
    )
    c = CanonicalMPS(psi, center=n - 1, strategy=NO_TRUNCATION.replace(normalize=False), normalize=False)
    c = CanonicalMPS(list(c), center=0, strategy=strat, normalize=False)
    return mps_as_mpo(c)


def build_projected_system(
    A: MPO,
    mu: float,
    compress_tol: float | None = 1e-12,
    max_bond_dimension: int = 1000,
) -> tuple[MPO, MPS]:
    """Build projected vectorized operator ``T = P_L (I ⊗ A^T) P_L + mu (I - P_L)`` and ``vec(I)``."""
    dims = list(A.physical_dimensions())
    n = len(dims)
    P_L = lower_triangular_mask_mpo(dims)
    P_U = strictly_upper_mask_mpo(dims)

    t_cores: list[np.ndarray] = []
    rhs_cores: list[np.ndarray] = []
    dtype = np.result_type(A[0].dtype, np.float64)

    for k in range(n):
        d = dims[k]
        d2 = d * d
        Pk, Uk, Ak = P_L[k], P_U[k], A[k]
        p_l, _, _, p_r = Pk.shape
        u_l, _, _, u_r = Uk.shape
        a_l, _, _, a_r = Ak.shape

        raw1 = np.einsum("sijS,akjA,tikT->satijkSAT", Pk, Ak, Pk, optimize=True)
        b1_l = p_l * a_l * p_l
        b1_r = p_r * a_r * p_r
        raw1 = raw1.reshape(b1_l, d, d, d, b1_r)

        T1_k = np.zeros((b1_l, d, d, d, d, b1_r), dtype=dtype)
        idx = np.arange(d)
        T1_k[:, idx, :, idx, :, :] = raw1.transpose(1, 0, 2, 3, 4)
        T1_k = T1_k.reshape(b1_l, d2, d2, b1_r)

        T2_k = np.zeros((u_l, d2, d2, u_r), dtype=dtype)
        diag_idx = np.arange(d2)
        scale = mu if k == 0 else 1.0
        T2_k[:, diag_idx, diag_idx, :] = scale * Uk.reshape(u_l, d2, u_r)

        if n == 1:
            Tk = T1_k + T2_k
        elif k == 0:
            Tk = np.concatenate([T1_k, T2_k], axis=3)
        elif k == n - 1:
            Tk = np.concatenate([T1_k, T2_k], axis=0)
        else:
            Tk = np.zeros((b1_l + u_l, d2, d2, b1_r + u_r), dtype=dtype)
            Tk[:b1_l, :, :, :b1_r] = T1_k
            Tk[b1_l:, :, :, b1_r:] = T2_k

        t_cores.append(Tk)
        rhs_cores.append(np.eye(d, dtype=dtype).reshape(1, d2, 1))

    T = MPO(t_cores)
    rhs = MPS(rhs_cores)
    if compress_tol is not None:
        T = _fast_svd_compress_mpo(T, tol=compress_tol, max_bond_dimension=max_bond_dimension)
    return T, rhs


def extract_diagonal_mps(G: MPO, strategy: Strategy | None = None) -> MPS:
    """Extract ``diag(G)`` as an MPS by taking ``i_k == j_k`` on every core."""
    psi = MPS([np.einsum("aiib->aib", core) for core in G])
    if strategy is not None:
        psi = simplify(psi, strategy=strategy.replace(normalize=False))
    return psi


def estimate_lambda_max(
    A: MPO, n_iters: int = 8, max_chi: int = 4, seed: int = 0
) -> float:
    """Estimate ``lambda_max(A)`` via fast low-rank TT power iteration."""
    dims = list(A.physical_dimensions())
    rng = np.random.default_rng(seed)
    v = random_mps(dims, D=min(2, max_chi), rng=rng)
    v = (1.0 / float(v.norm())) * v
    strat = Strategy(
        method=Truncation.RELATIVE_SINGULAR_VALUE,
        tolerance=1e-4,
        max_bond_dimension=max_chi,
        simplify=Simplification.DO_NOT_SIMPLIFY,
        normalize=False,
    )
    lam = 1.0
    for _ in range(n_iters):
        w = CanonicalMPS(A.apply(v, simplify=False), center=0, strategy=strat, normalize=False)
        nrm = float(w.norm())
        if nrm == 0.0:
            break
        lam = nrm
        v = (1.0 / nrm) * w
    w = CanonicalMPS(A.apply(v, simplify=False), center=0, strategy=strat, normalize=False)
    rq = float(np.real(scprod(v, w)))
    return max(rq, lam)


def _diag_mps_to_vec_rhs(diag_mps: MPS) -> MPS:
    cores = []
    for c in diag_mps:
        al, d, ar = c.shape
        out = np.zeros((al, d, d, ar), dtype=c.dtype)
        idx = np.arange(d)
        out[:, idx, idx, :] = c
        cores.append(out.reshape(al, d * d, ar))
    return MPS(cores)


def _unvectorize_mps_to_mpo(psi: MPS, dims: Sequence[int]) -> MPO:
    cores = []
    for core, d in zip(psi, dims):
        al, d2, ar = core.shape
        if d2 != d * d:
            raise ValueError(f"Expected physical dim {d * d}, got {d2}")
        cores.append(core.reshape(al, d, d, ar))
    return MPO(cores)


@dataclass
class TTFAIPreconditioner:
    """Reusable row-balanced TT-FAI preconditioner ``M^{-1} = G_L^H G_L ≈ A^{-1}``.

    Supports zero-cost parametric lifting via ``.lift(n_extra_sites) -> G_L ⊗ I``.
    """

    G_L: MPO
    mu: float
    chi_target: int
    row_balanced: bool
    timings: dict[str, float] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)

    @property
    def rank(self) -> int:
        return max(self.G_L.bond_dimensions(), default=1)

    @property
    def build_time_s(self) -> float:
        return self.timings.get("total_s", 0.0)

    def lift(self, n_extra_sites: int) -> TTFAIPreconditioner:
        """Lift ``G_L`` onto ``n_extra_sites`` trailing parameter/stochastic qubits (``G_L ⊗ I``)."""
        if n_extra_sites < 0:
            raise ValueError("n_extra_sites must be nonnegative")
        if n_extra_sites == 0:
            return self
        G_L_ext = mpo_tensor_product([self.G_L, mpo_identity(n_extra_sites)])
        return TTFAIPreconditioner(
            G_L=G_L_ext,
            mu=self.mu,
            chi_target=self.chi_target,
            row_balanced=self.row_balanced,
            timings={**self.timings, "lift_s": 0.0},
            diagnostics={**self.diagnostics, "n_extra_sites": n_extra_sites},
        )

    @classmethod
    def fit(
        cls,
        A: MPO,
        chi: int = 8,
        *,
        row_balanced: bool = True,
        mu: float | None = None,
        build_preconditioner: Literal["jacobi", "block_jacobi"] | None = "jacobi",
        build_rtol: float = 1e-1,
        build_maxiter: int = 4,
        build_enrichment_rank: int | None = None,
        build_residual_rank: int | None = None,
        compress_T_tol: float | None = 1e-12,
        rescale_tol: float = 1e-5,
        chi_D: int | None = None,
        seed: int = 0,
    ) -> TTFAIPreconditioner:
        """Build a TT-FAI preconditioner for an SPD MPO ``A``."""
        t0 = perf_counter()
        dims = list(A.physical_dimensions())

        tick = perf_counter()
        if mu is None:
            mu = estimate_lambda_max(A, n_iters=8, max_chi=4, seed=seed)
        t_mu = perf_counter() - tick

        tick = perf_counter()
        T, rhs = build_projected_system(A, mu=mu, compress_tol=compress_T_tol)
        sqrt_diag_A: MPS | None = None
        if row_balanced:
            diag_A = extract_diagonal_mps(A)
            cstrat_a = CrossStrategyPRRLU(
                tol=1e-6,
                num_samples=128,
                range_max_bonds=(1, max(12, chi)),
                range_iters=(2, 8),
                error_relative=True,
                rng=np.random.default_rng(seed),
            )
            sqrt_diag_A = cross_interpolation(
                cstrat_a,
                BlackBoxComposeMPS(lambda v: np.sqrt(np.real_if_close(v[0])), [diag_A]),
            ).mps
            rhs = _diag_mps_to_vec_rhs(sqrt_diag_A)
        t_proj = perf_counter() - tick

        tick = perf_counter()
        enr = min(4, chi) if build_enrichment_rank is None else build_enrichment_rank
        res_r = min(6, max(2, chi)) if build_residual_rank is None else build_residual_rank
        solve_strat = Strategy(
            method=Truncation.RELATIVE_SINGULAR_VALUE,
            tolerance=min(1e-12, build_rtol * 1e-3),
            max_bond_dimension=chi,
            normalize=False,
        )
        init_guess = (1.0 / mu) * rhs
        stats = amen_solve_with_stats(
            T,
            rhs,
            guess=init_guess,
            maxiter=build_maxiter,
            atol=0.0,
            rtol=build_rtol,
            strategy=solve_strat,
            method="cg",
            enrichment_rank=enr,
            residual_rank=res_r,
            preconditioner=build_preconditioner,
            max_local_iter=500,
            verify_global_residual=False,
            warn_nonconvergence=False,
        )
        G_tilde = _unvectorize_mps_to_mpo(stats.solution, dims)
        t_solve = perf_counter() - tick

        tick = perf_counter()
        d_rank = chi if chi_D is None else chi_D
        diag_G = extract_diagonal_mps(G_tilde)
        cstrat_d = CrossStrategyPRRLU(
            tol=rescale_tol,
            num_samples=128,
            range_max_bonds=(1, d_rank),
            range_iters=(2, 8),
            error_relative=True,
            rng=np.random.default_rng(seed),
        )
        if row_balanced and sqrt_diag_A is not None:

            def _bal_inv_sqrt(vals: list[np.ndarray]) -> np.ndarray:
                p = np.real_if_close(vals[0]) * np.real_if_close(vals[1])
                if np.iscomplexobj(p) or np.any(p <= 0) or not np.isfinite(p).all():
                    raise ValueError(
                        f"Non-positive balanced diagonal in TT-FAI: min={float(np.min(np.real(p))):.3e}"
                    )
                return 1.0 / np.sqrt(p)

            d_mps = cross_interpolation(
                cstrat_d, BlackBoxComposeMPS(_bal_inv_sqrt, [sqrt_diag_A, diag_G])
            ).mps
        else:

            def _inv_sqrt(vals: list[np.ndarray]) -> np.ndarray:
                x = np.real_if_close(vals[0])
                if np.iscomplexobj(x) or np.any(x <= 0) or not np.isfinite(x).all():
                    raise ValueError(
                        f"Non-positive diagonal in TT-FAI: min={float(np.min(np.real(x))):.3e}"
                    )
                return 1.0 / np.sqrt(x)

            d_mps = cross_interpolation(cstrat_d, BlackBoxComposeMPS(_inv_sqrt, [diag_G])).mps

        D = diagonal_mpo_from_mps(d_mps, strategy=NO_TRUNCATION)
        t_rescale = perf_counter() - tick

        tick = perf_counter()
        G_L = _fast_svd_compress_mpo((D @ G_tilde).join(), tol=1e-12, max_bond_dimension=chi)
        t_mul = perf_counter() - tick

        t_total = perf_counter() - t0
        return cls(
            G_L=G_L,
            mu=mu,
            chi_target=chi,
            row_balanced=row_balanced,
            timings={
                "mu_s": t_mu,
                "proj_mpo_s": t_proj,
                "solve_s": t_solve,
                "rescale_s": t_rescale,
                "multiply_s": t_mul,
                "total_s": t_total,
            },
            diagnostics={
                "rank_T": max(T.bond_dimensions(), default=1),
                "rank_G_tilde": max(G_tilde.bond_dimensions(), default=1),
                "rank_D": max(D.bond_dimensions(), default=1),
                "rank_G_L": max(G_L.bond_dimensions(), default=1),
                "build_cg_iters": stats.cg_iters,
            },
        )


def build_tt_fai(A: MPO, chi: int = 8, **kwargs: Any) -> TTFAIPreconditioner:
    """Functional convenience wrapper around ``TTFAIPreconditioner.fit``."""
    return TTFAIPreconditioner.fit(A, chi=chi, **kwargs)


__all__ = [
    "TTFAIPreconditioner",
    "build_projected_system",
    "build_tt_fai",
    "estimate_lambda_max",
    "extract_diagonal_mps",
    "lower_triangular_mask_mpo",
    "strictly_upper_mask_mpo",
]
