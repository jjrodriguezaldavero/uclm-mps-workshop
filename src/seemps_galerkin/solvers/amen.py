"""Self-contained 1-site AMEn linear solver with Jacobi, Block-Jacobi, and TT-FAI preconditioning.

Implemented directly inside ``seemps_galerkin`` so the library depends only on upstream
GitHub SeeMPS (without requiring unmerged AMEn/preconditioner PRs). Optimizations:
  - Pre-packed contiguous BLAS GEMM contractions with zero-transpose batched path on
    large interior bonds.
  - Lean inline preconditioned CG bypassing SciPy LinearOperator Python overhead.
  - Direct Cholesky solves on small SPD boundary sites (n <= direct_solve_threshold).
  - Vectorized batched LAPACK Cholesky inversions for Block-Jacobi.
  - Projected local TT-FAI preconditioners ``M_loc^{-1} = G_{L,loc}^H G_{L,loc}``.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import dataclass
from time import perf_counter
from typing import Any, Literal

import numpy as np
import scipy.linalg
from scipy.sparse.linalg import LinearOperator, cg, gmres

from seemps.cython import (
    _contract_last_and_first,
    _destructive_svd,
    destructively_truncate_vector,
)
from seemps.operators import MPO
from seemps.operators.quadratic import QuadraticForm
from seemps.state import (
    MPS,
    CanonicalMPS,
    Simplification,
    Strategy,
    Truncation,
    random_mps,
)
from seemps.state.antilinear import AntilinearForm
from seemps.tools import make_logger

from ..typing import Matrix, Tensor3, Tensor4, Vector

_SCIPY_CG = cg
_SCIPY_GMRES = gmres

DEFAULT_AMEN_STRATEGY = Strategy(
    method=Truncation.RELATIVE_SINGULAR_VALUE,
    tolerance=1e-14,
    max_bond_dimension=128,
    simplify=Simplification.DO_NOT_SIMPLIFY,
    normalize=False,
)


@dataclass(frozen=True)
class _Packed1SiteOp:
    """Pre-packed contiguous 2D views for fast 3-GEMM local 1-site MPO application.

    Computes ``einsum('acb, cjie, def, bif -> ajd', L, W, R, v)`` using flat 2D BLAS GEMMs.
    """

    L_2d: np.ndarray  # (a*c, b)
    W_2d: np.ndarray  # (c*i, j*e)
    R_2d: np.ndarray  # (e*f, d)
    a: int
    c: int
    b: int
    j: int
    i: int
    e: int
    d: int
    f: int

    @classmethod
    def from_blocks(cls, L: Tensor3, W: Tensor4, R: Tensor3) -> _Packed1SiteOp:
        a, c, b = L.shape
        _, j, i, e = W.shape
        d, _, f = R.shape
        L_2d = np.ascontiguousarray(L).reshape(a * c, b)
        W_2d = np.ascontiguousarray(W.transpose(0, 2, 1, 3)).reshape(c * i, j * e)
        R_2d = np.ascontiguousarray(R.transpose(1, 2, 0)).reshape(e * f, d)
        return cls(L_2d=L_2d, W_2d=W_2d, R_2d=R_2d, a=a, c=c, b=b, j=j, i=i, e=e, d=d, f=f)

    def apply(self, v: Vector) -> Vector:
        t1 = (self.L_2d @ v.reshape(self.b, self.i * self.f)).reshape(
            self.a, self.c, self.i, self.f
        )
        t2 = (
            t1.transpose(0, 3, 1, 2).reshape(self.a * self.f, self.c * self.i) @ self.W_2d
        ).reshape(self.a, self.f, self.j, self.e)
        return (
            t2.transpose(0, 2, 3, 1).reshape(self.a * self.j, self.e * self.f) @ self.R_2d
        ).reshape(-1)

    def to_dense_matrix(self, L: Tensor3, W: Tensor4, R: Tensor3) -> Matrix:
        """Assemble exact dense local matrix of shape ``(a*j*d, b*i*f)`` for tiny sites."""
        # L(a,c,b) * W(c,j,i,e) -> T(a,b,j,i,e); T * R(d,e,f) -> H(a,j,d,b,i,f)
        T = np.tensordot(L, W, axes=([1], [0]))  # (a, b, j, i, e)
        H = np.tensordot(T, R, axes=([4], [1]))  # (a, b, j, i, d, f)
        return np.ascontiguousarray(H.transpose(0, 2, 4, 1, 3, 5)).reshape(
            self.a * self.j * self.d, self.b * self.i * self.f
        )


def _fast_pcg(
    matvec: Callable[[Vector], Vector],
    rhs: Vector,
    x0: Vector,
    atol: float,
    maxiter: int,
    prec_apply: Callable[[Vector], Vector] | None,
) -> tuple[Vector, int, int]:
    """Lean inline Preconditioned Conjugate Gradient bypassing SciPy wrapper overhead.

    Returns ``(x, info, n_iters)`` where ``info == 0`` on convergence, ``info > 0`` on maxiter.
    """
    x = x0.astype(np.result_type(rhs, x0), copy=True)
    is_complex = np.iscomplexobj(x) or np.iscomplexobj(rhs)

    def _rdot(a: Vector, b: Vector) -> float:
        return float(np.real(np.vdot(a, b) if is_complex else np.dot(a, b)))

    r = rhs - matvec(x)
    tol2 = atol * atol
    r_norm2 = _rdot(r, r)
    if r_norm2 <= tol2:
        return x, 0, 0

    z = r if prec_apply is None else prec_apply(r)
    p = z.copy()
    rz = _rdot(r, z)
    if not np.isfinite(rz) or rz <= 0.0:
        return x, -1, 0

    for it in range(1, maxiter + 1):
        Ap = matvec(p)
        pAp = _rdot(p, Ap)
        if not np.isfinite(pAp) or pAp <= 0.0:
            return x, -1, it
        alpha = rz / pAp
        x += alpha * p
        r -= alpha * Ap
        r_norm2 = _rdot(r, r)
        if r_norm2 <= tol2:
            return x, 0, it
        z = r if prec_apply is None else prec_apply(r)
        rz_new = _rdot(r, z)
        if not np.isfinite(rz_new) or rz_new <= 0.0:
            return x, -1, it
        beta = rz_new / rz
        p *= beta
        p += z
        rz = rz_new

    return x, maxiter, maxiter


def residual_norm(A: MPO, x: MPS, b: MPS) -> float:
    """Exact untruncated QR relative residual ``||A x - b||_2 / ||b||_2``."""
    norm_b = float(b.norm())
    if norm_b == 0.0:
        return 0.0
    if b.size == 1:
        r = A[0][0, :, :, 0] @ x[0].reshape(-1) - b[0].reshape(-1)
        return float(scipy.linalg.norm(r) / norm_b)
    residual = (A.apply(x, simplify=False) - b).join()
    carry = residual[0]
    for core in list(residual)[1:]:
        matrix = carry.reshape(-1, carry.shape[-1])
        (r_mat,) = scipy.linalg.qr(matrix, mode="r", check_finite=False)
        carry = _contract_last_and_first(r_mat[: min(matrix.shape)], core)
    return float(scipy.linalg.norm(carry) / norm_b)


def _jacobi_inv_diag(L_diag: Matrix, W_diag: Tensor3, R_diag: Matrix, method: str) -> Vector:
    diagonal = np.real_if_close(
        np.einsum("ja,jnp,nr->apr", L_diag, W_diag, R_diag, optimize=True)
    ).reshape(-1)
    if not np.isfinite(diagonal).all() or np.any(diagonal == 0):
        raise ValueError("Jacobi preconditioner requires a finite nonzero local diagonal")
    if method == "cg" and (np.iscomplexobj(diagonal) or np.any(np.real(diagonal) <= 0)):
        raise ValueError("CG Jacobi preconditioner requires a strictly positive real diagonal")
    return 1.0 / diagonal


def _jacobi_preconditioner(
    L_diag: Matrix, W_diag: Tensor3, R_diag: Matrix, method: str, dtype: np.dtype
) -> LinearOperator:
    inv_diag = _jacobi_inv_diag(L_diag, W_diag, R_diag, method)
    return LinearOperator(
        (inv_diag.size, inv_diag.size),
        matvec=lambda v: v * inv_diag,
        rmatvec=lambda v: v * inv_diag,
        dtype=dtype,
    )


def _block_jacobi_apply(
    L: Tensor3,
    W: Tensor4,
    R: Tensor3,
    side: Literal["left", "right", "auto"],
    method: str,
) -> tuple[Callable[[Vector], Vector], int]:
    α, p, β = L.shape[0], W.shape[1], R.shape[0]
    chosen: Literal["left", "right"] = ("left" if α <= β else "right") if side == "auto" else side
    if chosen == "left":
        blocks = np.einsum(
            "ajb,jikn,nc->caibk", L, W, np.diagonal(R, axis1=0, axis2=2), optimize=True
        ).reshape(β, α * p, α * p)
    else:
        blocks = np.einsum(
            "ja,jikn,cnd->aickd", np.diagonal(L, axis1=0, axis2=2), W, R, optimize=True
        ).reshape(α, p * β, p * β)

    if method == "cg":
        # Single batched LAPACK Cholesky validates SPD (raises LinAlgError if non-SPD)
        # and computes exact Hermitian-symmetric inverses L^{-H} L^{-1}.
        chol = np.linalg.cholesky(blocks)
        chol_inv = np.linalg.inv(chol)
        inverses = np.matmul(chol_inv.conj().transpose(0, 2, 1), chol_inv)
    else:
        inverses = np.linalg.inv(blocks)

    if chosen == "left":

        def apply(v: Vector) -> Vector:
            rhs = v.reshape(α * p, β).T
            out = np.matmul(inverses, rhs[..., None])[..., 0]
            return out.T.reshape(-1)
    else:

        def apply(v: Vector) -> Vector:
            rhs = v.reshape(α, p * β)
            out = np.matmul(inverses, rhs[..., None])[..., 0]
            return out.reshape(-1)

    return apply, α * p * β


def _block_jacobi_preconditioner(
    L: Tensor3,
    W: Tensor4,
    R: Tensor3,
    side: Literal["left", "right", "auto"],
    method: str,
    dtype: np.dtype,
) -> LinearOperator:
    apply, size = _block_jacobi_apply(L, W, R, side, method)
    return LinearOperator((size, size), matvec=apply, rmatvec=apply, dtype=dtype)


def _ttfai_local_apply(L: Tensor3, G: Tensor4, R: Tensor3) -> Callable[[Vector], Vector]:
    op_g = _Packed1SiteOp.from_blocks(L, G, R)
    is_complex = np.iscomplexobj(L) or np.iscomplexobj(G) or np.iscomplexobj(R)
    L_H = L.conj().transpose(2, 1, 0) if is_complex else L.transpose(2, 1, 0)
    G_H = G.conj().transpose(0, 2, 1, 3) if is_complex else G.transpose(0, 2, 1, 3)
    R_H = R.conj().transpose(2, 1, 0) if is_complex else R.transpose(2, 1, 0)
    op_gH = _Packed1SiteOp.from_blocks(L_H, G_H, R_H)

    def apply(v: Vector) -> Vector:
        return op_gH.apply(op_g.apply(v))

    return apply


@dataclass
class AMEnStats:
    """Diagnostic statistics returned by ``amen_solve_with_stats``."""

    solution: CanonicalMPS
    sweeps: float
    residual: float
    cg_iters: int
    local_solves: int
    time_s: float
    max_rank: int
    converged: bool


_VALID_PRECONDITIONERS = {
    None,
    "jacobi",
    "block_jacobi",
    "block-jacobi-left",
    "block-jacobi-right",
    "tt_fai",
}


def amen_solve_with_stats(
    A: MPO,
    b: MPS,
    guess: MPS | None = None,
    *,
    maxiter: int = 20,
    atol: float = 0.0,
    rtol: float = 1e-8,
    strategy: Strategy = DEFAULT_AMEN_STRATEGY,
    method: Literal["cg", "gmres"] = "cg",
    enrichment_rank: int = 2,
    residual_rank: int = 8,
    preconditioner: Literal[
        "jacobi", "block_jacobi", "block-jacobi-left", "block-jacobi-right", "tt_fai"
    ]
    | None = None,
    G_L: MPO | None = None,
    block_side: Literal["left", "right", "auto"] = "left",
    max_local_iter: int | None = None,
    direct_solve_threshold: int = 32,
    verify_global_residual: bool = True,
    warn_nonconvergence: bool = True,
) -> AMEnStats:
    """Solve ``A x = b`` via 1-site AMEn and return solution plus convergence diagnostics."""
    t0 = perf_counter()
    if preconditioner not in _VALID_PRECONDITIONERS:
        raise ValueError(f"Unknown preconditioner {preconditioner!r}")
    if preconditioner == "tt_fai" and G_L is None:
        raise ValueError("preconditioner='tt_fai' requires G_L MPO")

    norm_b = float(b.norm())
    if norm_b == 0.0:
        sol = CanonicalMPS(b.zero_state(), normalize=False)
        return AMEnStats(sol, 0.0, 0.0, 0, 0, perf_counter() - t0, 1, True)

    target = max(atol / norm_b, rtol)
    local_tol = target * 0.05 / np.sqrt(b.size)
    strategy = strategy.replace(normalize=False)
    guess_scaled = (1.0 / norm_b) * (b if guess is None else guess)
    b_scaled = (1.0 / norm_b) * b
    x = CanonicalMPS([c.copy() for c in guess_scaled], center=0, strategy=strategy)
    complex_data = any(np.iscomplexobj(c) for state in (A, b_scaled, x) for c in state)
    random = random_mps(
        b_scaled.physical_dimensions(),
        residual_rank,
        complex=complex_data,
        rng=np.random.default_rng(0),
    )
    z = CanonicalMPS(
        random, center=0, strategy=strategy.replace(max_bond_dimension=residual_rank)
    )

    center = 0

    def _shift(enrichment: np.ndarray, i: int, direction: int) -> None:
        nonlocal center
        matrix, extra, zmat = [
            t.reshape(-1, t.shape[2]) if direction > 0 else t.reshape(t.shape[0], -1).conj().T
            for t in (x[i], enrichment, z[i])
        ]
        u, s, vh = _destructive_svd(matrix.copy(order="C"))
        destructively_truncate_vector(s, strategy)
        keep = len(s)
        q, transfer = u[:, :keep], s[:keep, None] * vh[:keep]
        max_rank = strategy.get_max_bond_dimension()
        room = min(enrichment_rank, max_rank - keep, matrix.shape[0] - keep)
        if room > 0:
            extra = extra - q @ (q.conj().T @ extra)
            extra = extra - q @ (q.conj().T @ extra)
            uq, sq, _ = _destructive_svd(extra)
            if sq.size > 0 and sq[0] > 0:
                room = min(room, int(np.count_nonzero(sq > np.finfo(sq.dtype).eps * sq[0])))
                if room > 0:
                    q = np.concatenate((q, uq[:, :room]), axis=1)
                    transfer = np.concatenate(
                        (transfer, np.zeros((room, transfer.shape[1]), dtype=transfer.dtype))
                    )
        zq, zr = scipy.linalg.qr(zmat, mode="economic", check_finite=False)
        j = i + direction
        for state, basis, weight in ((x, q, transfer), (z, zq, zr)):
            a, n_phys, b_dim = state[i].shape
            if direction > 0:
                state[i] = basis.reshape(a, n_phys, -1)
                state[j] = _contract_last_and_first(weight, state[j])
            else:
                state[i] = basis.conj().T.reshape(-1, n_phys, b_dim)
                state[j] = state[j] @ weight.conj().T
        center = j

    xx, zx = QuadraticForm(A, x), QuadraticForm(A, z, ket=x)
    gx = QuadraticForm(G_L, x) if preconditioner == "tt_fai" and G_L is not None else None
    xb, zb = AntilinearForm(x, b_scaled), AntilinearForm(z, b_scaled)

    krylov: Callable[..., tuple[np.ndarray, int]]
    if method == "cg":
        krylov = cg
    elif method == "gmres":
        krylov = gmres
    else:
        raise ValueError(f"Unknown Krylov method {method!r}")

    # Fast inline PCG & tiny-site direct Cholesky are used whenever cg is unpatched.
    use_fast_cg = method == "cg" and krylov is _SCIPY_CG

    total_cg = 0
    local_solves = 0
    error = endpoint = float("inf")
    sweeps_done = 0.0
    converged = False

    with make_logger() as logger:
        for half in range(2 * maxiter):
            sweeps_done = (half + 1) / 2.0
            direction = 1 if half % 2 == 0 else -1
            sites = range(b_scaled.size) if direction > 0 else range(b_scaled.size - 1, -1, -1)
            for i in sites:
                op_xx = _Packed1SiteOp.from_blocks(xx.left_env[i], A[i], xx.right_env[i])
                rhs, value = xb.tensor1site().reshape(-1), x[i].reshape(-1)
                applied = op_xx.apply(value)
                if scipy.linalg.norm(rhs - applied) > local_tol:
                    n_loc = rhs.size
                    dtype = np.result_type(rhs, value, applied)

                    # Validate preconditioner even if direct solve applies on small sites
                    prec_fn: Callable[[Vector], Vector] | None = None
                    M_linop: LinearOperator | None = None
                    if preconditioner == "jacobi":
                        inv_d = _jacobi_inv_diag(
                            np.diagonal(xx.left_env[i], axis1=0, axis2=2),
                            np.diagonal(A[i], axis1=1, axis2=2),
                            np.diagonal(xx.right_env[i], axis1=0, axis2=2),
                            method,
                        )
                        def _apply_jacobi(v: Vector, _d: Vector = inv_d) -> Vector:
                            return v * _d

                        if use_fast_cg:
                            prec_fn = _apply_jacobi
                        else:
                            M_linop = LinearOperator(
                                (n_loc, n_loc),
                                matvec=_apply_jacobi,
                                rmatvec=_apply_jacobi,
                                dtype=dtype,
                            )
                    elif preconditioner in ("block_jacobi", "block-jacobi-left", "block-jacobi-right"):
                        side_eff: Literal["left", "right", "auto"] = (
                            "left"
                            if preconditioner == "block-jacobi-left"
                            else "right"
                            if preconditioner == "block-jacobi-right"
                            else block_side
                        )
                        prec_fn, _ = _block_jacobi_apply(
                            xx.left_env[i], A[i], xx.right_env[i], side_eff, method
                        )
                        if not use_fast_cg:
                            M_linop = LinearOperator(
                                (n_loc, n_loc), matvec=prec_fn, rmatvec=prec_fn, dtype=dtype
                            )
                    elif preconditioner == "tt_fai" and gx is not None and G_L is not None:
                        prec_fn = _ttfai_local_apply(gx.left_env[i], G_L[i], gx.right_env[i])
                        if not use_fast_cg:
                            M_linop = LinearOperator(
                                (n_loc, n_loc), matvec=prec_fn, rmatvec=prec_fn, dtype=dtype
                            )

                    if use_fast_cg and n_loc <= direct_solve_threshold and b_scaled.size > 1:
                        # Direct Cholesky solve for tiny boundary local SPD systems (0 CG iters!)
                        H_loc = op_xx.to_dense_matrix(xx.left_env[i], A[i], xx.right_env[i])
                        try:
                            value = scipy.linalg.solve(
                                H_loc, rhs, assume_a="pos", check_finite=False
                            )
                            local_solves += 1
                            info = 0
                        except scipy.linalg.LinAlgError:
                            max_it = 10 * n_loc if max_local_iter is None else max_local_iter
                            value, info, n_it = _fast_pcg(
                                op_xx.apply, rhs, value, local_tol, max_it, prec_fn
                            )
                            total_cg += n_it
                            local_solves += 1
                    elif use_fast_cg:
                        max_it = 10 * n_loc if max_local_iter is None else max_local_iter
                        value, info, n_it = _fast_pcg(
                            op_xx.apply, rhs, value, local_tol, max_it, prec_fn
                        )
                        total_cg += n_it
                        local_solves += 1
                    else:
                        operator = LinearOperator((n_loc, n_loc), matvec=op_xx.apply, dtype=dtype)
                        local_iters = 0

                        def _cb(_xk: Any) -> None:
                            nonlocal local_iters
                            local_iters += 1

                        kw: dict[str, Any] = {"rtol": 0.0, "atol": local_tol, "M": M_linop}
                        if krylov in (_SCIPY_CG, _SCIPY_GMRES):
                            kw["callback"] = _cb
                        if max_local_iter is not None:
                            kw["maxiter"] = max_local_iter
                        value, info = krylov(operator, rhs, x0=value, **kw)
                        total_cg += local_iters
                        local_solves += 1

                    if info < 0 or not np.isfinite(value).all():
                        raise RuntimeError(f"AMEn local {method} failed at site {i}: {info}")
                    if info:
                        logger(f"AMEn site={i}: local {method} iteration limit reached")

                x[i] = value.reshape(x[i].shape)
                op_zx = _Packed1SiteOp.from_blocks(zx.left_env[i], A[i], zx.right_env[i])
                z[i] = zb.tensor1site() - op_zx.apply(value).reshape(z[i].shape)
                endpoint = float(scipy.linalg.norm(z[i]))

                j = i + direction
                if 0 <= j < b_scaled.size:
                    if direction > 0:
                        L_en, R_en, LB, RB = xx.left_env[i], zx.right_env[i], xb.L[i], zb.R[i]
                    else:
                        L_en, R_en, LB, RB = zx.left_env[i], xx.right_env[i], zb.L[i], xb.R[i]
                    enrichment = _contract_last_and_first(LB, b_scaled[i]) @ RB
                    op_en = _Packed1SiteOp.from_blocks(L_en, A[i], R_en)
                    enrichment -= op_en.apply(value).reshape(enrichment.shape)
                    _shift(enrichment, i, direction)
                    forms = (xx, zx, gx) if gx is not None else (xx, zx)
                    for form in forms:
                        (form.move_right if direction > 0 else form.move_left)(j)
                    xb.update(direction)
                    zb.update(direction)

            logger(
                f"AMEn sweep={sweeps_done:g}: projected residual={endpoint:.3e}, "
                f"rank={x.max_bond_dimension()}"
            )
            if endpoint <= target or half + 1 == 2 * maxiter:
                error = residual_norm(A, x, b_scaled) if verify_global_residual else endpoint
                logger(f"AMEn verified residual={error:.3e}, target={target:.3e}")
                if error <= target:
                    converged = True
                    break
        else:
            if warn_nonconvergence:
                warnings.warn(
                    f"AMEn did not converge: relative residual {error:.3e} > {target:.3e}",
                    RuntimeWarning,
                    stacklevel=2,
                )

    x[center] = norm_b * x[center]
    sol = CanonicalMPS(list(x), center=center, strategy=strategy, is_canonical=True, error=x.error())
    return AMEnStats(
        solution=sol,
        sweeps=sweeps_done,
        residual=float(error),
        cg_iters=total_cg,
        local_solves=local_solves,
        time_s=perf_counter() - t0,
        max_rank=sol.max_bond_dimension(),
        converged=converged,
    )


def amen_solve(
    A: MPO,
    b: MPS,
    guess: MPS | None = None,
    maxiter: int = 20,
    atol: float = 0.0,
    rtol: float = 1e-8,
    strategy: Strategy = DEFAULT_AMEN_STRATEGY,
    method: Literal["cg", "gmres"] = "cg",
    enrichment_rank: int = 2,
    residual_rank: int = 8,
    preconditioner: Literal[
        "jacobi", "block_jacobi", "block-jacobi-left", "block-jacobi-right", "tt_fai"
    ]
    | None = None,
    G_L: MPO | None = None,
    block_side: Literal["left", "right", "auto"] = "left",
    max_local_iter: int | None = None,
    direct_solve_threshold: int = 32,
) -> CanonicalMPS:
    """Solve ``A x = b`` via 1-site AMEn (supports None, Jacobi, Block-Jacobi, and TT-FAI)."""
    return amen_solve_with_stats(
        A,
        b,
        guess=guess,
        maxiter=maxiter,
        atol=atol,
        rtol=rtol,
        strategy=strategy,
        method=method,
        enrichment_rank=enrichment_rank,
        residual_rank=residual_rank,
        preconditioner=preconditioner,
        G_L=G_L,
        block_side=block_side,
        max_local_iter=max_local_iter,
        direct_solve_threshold=direct_solve_threshold,
    ).solution


__all__ = [
    "DEFAULT_AMEN_STRATEGY",
    "AMEnStats",
    "amen_solve",
    "amen_solve_with_stats",
    "residual_norm",
]
