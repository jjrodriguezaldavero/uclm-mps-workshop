"""Reusable persistent Chebyshev-Galerkin system for multi-solve, dynamic, and parametric PDEs.

Unlike one-shot ``solve_mps_bvp``, ``GalerkinSystem`` preserves all assembled modal operators
(bulk stiffness, optional mass matrix, Dirichlet recombination/projector/lift, modal gradient,
weak divergence, cached DCT-II transforms, LSB-first point evaluation, and de-aliasing filters)
and supports zero-rank-growth parametric lifting ``A ⊗ I`` for all-at-once sweeps and UQ.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from math import prod

import numpy as np

from seemps.analysis.mesh import Mesh
from seemps.operators import MPO, mpo_as_mps, mps_as_mpo, simplify_mpo
from seemps.state import (
    MPS,
    NO_TRUNCATION,
    CanonicalMPS,
    Simplification,
    Strategy,
    mps_tensor_product,
    scprod,
    simplify,
)

from .assembly import (
    assemble_mps_bulk,
    assemble_mps_dirichlet_operators,
    assemble_mps_robin_correction,
)
from .defaults import DEFAULT_SVD_STRATEGY
from .factories.gram import mpo_nd_gram
from .factories.utils import (
    checked_sites_per_dimension,
    mpo_identity,
    mpo_kron_expand,
    mpo_sequential_simplify,
    mpo_tensor_product,
    mps_project_site,
    mps_vector_field,
)
from .problem import BoundaryProblem, BulkProblem, DirichletBoundaryCondition
from .solvers.linear import DEFAULT_SOLVER, LinearSolver
from .spectral import (
    _coefficient_derivative_mpo,
    mpo_modal_dealiasing,
    mps_chebyshev_eval_1d,
    mps_chebyshev_transform,
)


def _extend_mpo_right(op: MPO, n_extra_sites: int) -> MPO:
    if n_extra_sites <= 0:
        return op
    return mpo_tensor_product([op, mpo_identity(n_extra_sites)])


def _round_mpo_fast(op: MPO, strategy: Strategy) -> MPO:
    """Two-pass exact SVD TT-rounding (QR L->R, SVD R->L) — faster than variational sweeps."""
    psi = mpo_as_mps(op)
    c = CanonicalMPS(
        psi, center=psi.size - 1, strategy=NO_TRUNCATION.replace(normalize=False), normalize=False
    )
    c = CanonicalMPS(
        list(c),
        center=0,
        strategy=strategy.replace(simplify=Simplification.DO_NOT_SIMPLIFY, normalize=False),
        normalize=False,
    )
    return mps_as_mpo(c)


def _canonical_strategy(strategy: Strategy) -> Strategy:
    """Single-pass canonical SVD truncation strategy for fast low-rank MPO applications."""
    return strategy.replace(simplify=Simplification.CANONICAL_FORM, normalize=False)


@dataclass
class GalerkinSystem:
    """Assembled Chebyshev-Galerkin system in LSB-first modal QTT format.

    Supports both spatial-only systems (`n_extra_sites == 0`) and lifted
    space-parameter systems (`n_extra_sites > 0`) sharing the exact same API.
    """

    mesh: Mesh
    m: int
    sites: list[int]
    scales: list[float]
    J: float
    has_dirichlet: bool
    A_bulk: MPO
    b_bulk: MPS
    A_dir: MPO
    b_dir: MPS
    Z: MPO | None
    Z_T: MPO | None
    P: MPO | None
    scale_P: float
    lift: MPS | None
    M_bulk: MPO | None = None
    M_dir: MPO | None = None
    strategy: Strategy = DEFAULT_SVD_STRATEGY
    n_extra_sites: int = 0
    # Cached scalar modal differential operators (lazily built on first use)
    _gram: MPO | None = field(default=None, init=False, repr=False)
    _diffs: list[MPO] | None = field(default=None, init=False, repr=False)
    _divs: list[MPO] | None = field(default=None, init=False, repr=False)

    @property
    def d(self) -> int:
        return len(self.sites)

    @property
    def n_spatial_sites(self) -> int:
        return sum(self.sites)

    @property
    def n_scalar_sites(self) -> int:
        return self.n_spatial_sites + self.n_extra_sites

    def _ensure_diff_ops(self) -> tuple[list[MPO], list[MPO]]:
        if self._diffs is None or self._divs is None:
            gram_sp = mpo_nd_gram(self.sites, self.strategy)
            diffs_sp = [
                mpo_kron_expand(
                    _coefficient_derivative_mpo(self.sites[α], self.strategy).reverse(),
                    self.sites,
                    α,
                )
                for α in range(self.d)
            ]
            divs_sp = [
                (self.J * self.scales[α])
                * mpo_sequential_simplify([gram_sp, diffs_sp[α].T], self.strategy)
                for α in range(self.d)
            ]
            self._gram = _extend_mpo_right(gram_sp, self.n_extra_sites)
            self._diffs = [_extend_mpo_right(D, self.n_extra_sites) for D in diffs_sp]
            self._divs = [_extend_mpo_right(D, self.n_extra_sites) for D in divs_sp]
        return self._diffs, self._divs

    @property
    def gram(self) -> MPO:
        self._ensure_diff_ops()
        assert self._gram is not None
        return self._gram

    @property
    def diffs(self) -> list[MPO]:
        return self._ensure_diff_ops()[0]

    @property
    def divs(self) -> list[MPO]:
        return self._ensure_diff_ops()[1]

    def split_components(self, u: MPS) -> list[MPS]:
        """Split a vector modal MPS `u` into `m` scalar modal MPS components."""
        if self.m == 1:
            return [u]
        return [mps_project_site(u, 0, μ) for μ in range(self.m)]

    def combine_components(self, components: Sequence[MPS | None]) -> MPS:
        """Pack `m` scalar modal MPSs into a single vector modal MPS."""
        return simplify(mps_vector_field(components, self.n_scalar_sites), strategy=self.strategy)

    def constrain_rhs(self, b_bulk: MPS) -> MPS:
        """Project an unconstrained bulk load vector into the Dirichlet subspace (`Z^T b`)."""
        if self.Z_T is None:
            return b_bulk
        return self.Z_T.apply(b_bulk, strategy=self.strategy)

    def reconstruct(self, u_dir: MPS, *, include_lift: bool = True) -> MPS:
        """Map a constrained Dirichlet-subspace solution back to full modal space (`Z u_dir + lift`)."""
        u = u_dir if self.Z is None else self.Z.apply(u_dir, strategy=self.strategy)
        if include_lift and self.lift is not None:
            u = simplify(u + self.lift, strategy=self.strategy)
        return u

    def solve(
        self,
        rhs_dir: MPS | None = None,
        *,
        guess: MPS | None = None,
        solver: LinearSolver = DEFAULT_SOLVER,
        reconstruct: bool = True,
    ) -> MPS:
        """Solve `A_dir u_dir = rhs_dir` (defaults to assembled `b_dir`) and optionally reconstruct `u`."""
        rhs = self.b_dir if rhs_dir is None else rhs_dir
        u_dir = solver.solve(self.A_dir, rhs, guess)
        return self.reconstruct(u_dir) if reconstruct else u_dir

    def modal_to_nodal(
        self,
        fields: Sequence[MPS],
        *,
        strategy: Strategy | None = None,
    ) -> list[MPS]:
        """Inverse Chebyshev transform along spatial axes (preserving any extra parameter qubits)."""
        strat = self.strategy if strategy is None else strategy
        all_sites = [*self.sites, *([1] * self.n_extra_sites)]
        dims = list(range(self.d))
        return [
            mps_chebyshev_transform(f, all_sites, dimensions=dims, inverse=True, strategy=strat)
            for f in fields
        ]

    def nodal_to_modal(
        self,
        fields: Sequence[MPS],
        *,
        strategy: Strategy | None = None,
    ) -> list[MPS]:
        """Forward Chebyshev transform along spatial axes (preserving any extra parameter qubits)."""
        strat = self.strategy if strategy is None else strategy
        all_sites = [*self.sites, *([1] * self.n_extra_sites)]
        dims = list(range(self.d))
        return [
            mps_chebyshev_transform(f, all_sites, dimensions=dims, inverse=False, strategy=strat)
            for f in fields
        ]

    def dealiasing_mpo(self, cutoffs: Sequence[int] | None = None) -> MPO:
        """Build an Orszag 2/3-rule Chebyshev modal low-pass filter MPO on spatial axes."""
        return mpo_modal_dealiasing(self.sites, cutoffs=cutoffs, n_extra_sites=self.n_extra_sites)

    def derivative_modal(self, scalar_field: MPS, axis: int, *, strategy: Strategy | None = None) -> MPS:
        """Exact physical modal derivative `d/dx_{axis}` of a scalar Chebyshev MPS."""
        strat = _canonical_strategy(self.strategy if strategy is None else strategy)
        return self.scales[axis] * self.diffs[axis].apply(scalar_field, strategy=strat)

    def strain_modal(self, u: MPS, *, strategy: Strategy | None = None) -> list[MPS]:
        """Compute exact modal symmetric Voigt strain `B u` for 2D (3 comps) or 3D (6 comps) elasticity.

        Voigt ordering:
          - 2D: `[eps_xx, eps_yy, gamma_xy]`
          - 3D: `[eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy]`
        """
        if self.m != self.d or self.d not in (2, 3):
            raise ValueError(f"strain_modal requires 2D or 3D vector elasticity (got d={self.d}, m={self.m})")
        strat = _canonical_strategy(self.strategy if strategy is None else strategy)
        comps = self.split_components(u)
        if self.d == 2:
            ux, uy = comps
            exx = self.derivative_modal(ux, 0, strategy=strat)
            eyy = self.derivative_modal(uy, 1, strategy=strat)
            gxy = simplify(
                self.derivative_modal(ux, 1, strategy=strat)
                + self.derivative_modal(uy, 0, strategy=strat),
                strategy=strat,
            )
            return [exx, eyy, gxy]

        ux, uy, uz = comps
        exx = self.derivative_modal(ux, 0, strategy=strat)
        eyy = self.derivative_modal(uy, 1, strategy=strat)
        ezz = self.derivative_modal(uz, 2, strategy=strat)
        gyz = simplify(
            self.derivative_modal(uy, 2, strategy=strat)
            + self.derivative_modal(uz, 1, strategy=strat),
            strategy=strat,
        )
        gxz = simplify(
            self.derivative_modal(ux, 2, strategy=strat)
            + self.derivative_modal(uz, 0, strategy=strat),
            strategy=strat,
        )
        gxy = simplify(
            self.derivative_modal(ux, 1, strategy=strat)
            + self.derivative_modal(uy, 0, strategy=strat),
            strategy=strat,
        )
        return [exx, eyy, ezz, gyz, gxz, gxy]

    def weak_divergence(self, voigt_modal: Sequence[MPS], *, strategy: Strategy | None = None) -> MPS:
        """Compute exact Galerkin weak divergence `B^T q = int eps(v)^T q dOmega` in 2D or 3D."""
        if self.m != self.d or self.d not in (2, 3):
            raise ValueError(
                f"weak_divergence requires 2D or 3D vector elasticity (got d={self.d}, m={self.m})"
            )
        strat = _canonical_strategy(self.strategy if strategy is None else strategy)
        divs = self.divs
        if self.d == 2:
            qxx, qyy, qxy = voigt_modal
            fx = simplify(divs[0].apply(qxx, strategy=strat) + divs[1].apply(qxy, strategy=strat), strategy=strat)
            fy = simplify(divs[0].apply(qxy, strategy=strat) + divs[1].apply(qyy, strategy=strat), strategy=strat)
            return simplify(mps_vector_field([fx, fy], self.n_scalar_sites), strategy=strat)

        qxx, qyy, qzz, qyz, qxz, qxy = voigt_modal
        fx = simplify(
            divs[0].apply(qxx, strategy=strat)
            + divs[1].apply(qxy, strategy=strat)
            + divs[2].apply(qxz, strategy=strat),
            strategy=strat,
        )
        fy = simplify(
            divs[0].apply(qxy, strategy=strat)
            + divs[1].apply(qyy, strategy=strat)
            + divs[2].apply(qyz, strategy=strat),
            strategy=strat,
        )
        fz = simplify(
            divs[0].apply(qxz, strategy=strat)
            + divs[1].apply(qyz, strategy=strat)
            + divs[2].apply(qzz, strategy=strat),
            strategy=strat,
        )
        return simplify(mps_vector_field([fx, fy, fz], self.n_scalar_sites), strategy=strat)

    def voigt_linear_map(
        self, voigt_modal: Sequence[MPS], mat: np.ndarray, *, strategy: Strategy | None = None
    ) -> list[MPS]:
        """Apply a constant Voigt matrix (3x3 or 6x6) to modal Voigt scalar MPS components."""
        strat = _canonical_strategy(self.strategy if strategy is None else strategy)
        n_v = mat.shape[0]
        out: list[MPS] = []
        for i in range(n_v):
            terms = [float(mat[i, j]) * voigt_modal[j] for j in range(n_v) if abs(mat[i, j]) > 0.0]
            acc = terms[0]
            for t in terms[1:]:
                acc = simplify(acc + t, strategy=strat)
            out.append(acc)
        return out

    def point_eval_mps(self, coords: Sequence[float]) -> MPS:
        """Low-rank spatial MPS evaluating an LSB-first Chebyshev expansion at physical `coords`."""
        if len(coords) != self.d:
            raise ValueError(f"Expected {self.d} coordinates, got {len(coords)}")
        factors: list[MPS] = []
        for x_val, n_k, iv in zip(coords, self.sites, self.mesh.intervals):
            xi = 2.0 * (x_val - iv.start) / (iv.stop - iv.start) - 1.0
            factors.append(mps_chebyshev_eval_1d(n_k, xi))
        return mps_tensor_product(factors)

    def evaluate_point(self, u_modal: MPS, coords: Sequence[float], component: int = 0) -> float | MPS:
        """Evaluate modal solution `u_modal` at physical `coords`.

        Returns a float for purely spatial systems (`n_extra_sites == 0`), or the remaining
        `n_extra_sites`-qubit parameter MPS when `n_extra_sites > 0`.
        """
        comp_mps = u_modal if self.m == 1 else mps_project_site(u_modal, 0, component)
        ev = self.point_eval_mps(coords)
        if self.n_extra_sites == 0:
            return float(np.real(scprod(ev, comp_mps)))
        v = np.ones((1, 1), dtype=np.result_type(ev[0].dtype, comp_mps[0].dtype))
        for k in range(self.n_spatial_sites):
            v = np.einsum("ab,aic,bid->cd", v, ev[k], comp_mps[k])
        n_sp = self.n_spatial_sites
        p_cores = [np.tensordot(v, comp_mps[n_sp], axes=([1], [0]))] + list(comp_mps[n_sp + 1 :])
        return MPS(p_cores)

    def lift_parametric(self, n_extra_sites: int, *, rhs_extra: MPS | None = None) -> GalerkinSystem:
        """Lift all spatial operators onto `n_extra_sites` trailing parameter qubits (`A ⊗ I`)
        with ZERO MPO bond-dimension growth!"""
        if n_extra_sites <= 0:
            return self
        extra_ones = (
            MPS([np.ones((1, 2, 1), dtype=np.float64) for _ in range(n_extra_sites)])
            if rhs_extra is None
            else rhs_extra
        )
        lifted = GalerkinSystem(
            mesh=self.mesh,
            m=self.m,
            sites=list(self.sites),
            scales=list(self.scales),
            J=self.J,
            has_dirichlet=self.has_dirichlet,
            A_bulk=_extend_mpo_right(self.A_bulk, n_extra_sites),
            b_bulk=mps_tensor_product([self.b_bulk, extra_ones]),
            A_dir=_extend_mpo_right(self.A_dir, n_extra_sites),
            b_dir=mps_tensor_product([self.b_dir, extra_ones]),
            Z=None if self.Z is None else _extend_mpo_right(self.Z, n_extra_sites),
            Z_T=None if self.Z_T is None else _extend_mpo_right(self.Z_T, n_extra_sites),
            P=None if self.P is None else _extend_mpo_right(self.P, n_extra_sites),
            scale_P=self.scale_P,
            lift=None if self.lift is None else mps_tensor_product([self.lift, extra_ones]),
            M_bulk=None if self.M_bulk is None else _extend_mpo_right(self.M_bulk, n_extra_sites),
            M_dir=None if self.M_dir is None else _extend_mpo_right(self.M_dir, n_extra_sites),
            strategy=self.strategy,
            n_extra_sites=self.n_extra_sites + n_extra_sites,
        )
        if self._diffs is not None and self._divs is not None and self._gram is not None:
            lifted._gram = _extend_mpo_right(self._gram, n_extra_sites)
            lifted._diffs = [_extend_mpo_right(D, n_extra_sites) for D in self._diffs]
            lifted._divs = [_extend_mpo_right(D, n_extra_sites) for D in self._divs]
        return lifted


def assemble_galerkin_system(
    bulk: BulkProblem[MPS],
    boundary: BoundaryProblem[MPS],
    *,
    mass_bulk: BulkProblem[MPS] | None = None,
    strategy: Strategy = DEFAULT_SVD_STRATEGY,
    already_chebyshev: bool = False,
) -> GalerkinSystem:
    """Assemble a reusable ``GalerkinSystem`` (with optional mass operator for dynamics)."""
    if bulk.mesh_shape != boundary.mesh_shape or bulk.m != boundary.m:
        raise ValueError("Bulk and boundary mesh shapes and component counts must agree")

    bulk_c = bulk if already_chebyshev else bulk.chebyshev_transform(strategy=strategy)
    bc_c = boundary if already_chebyshev else boundary.chebyshev_transform(strategy=strategy)

    A_bulk, b_bulk = assemble_mps_bulk(bulk_c, strategy)
    A_rob, b_rob = assemble_mps_robin_correction(bc_c, strategy)
    A_bulk = simplify_mpo(A_bulk + A_rob, strategy=strategy)
    b_bulk = simplify(b_bulk + b_rob, strategy=strategy)

    M_bulk: MPO | None = None
    if mass_bulk is not None:
        m_c = mass_bulk if already_chebyshev else mass_bulk.chebyshev_transform(strategy=strategy)
        M_bulk, _ = assemble_mps_bulk(m_c, strategy)

    sites = checked_sites_per_dimension(bulk.mesh_shape)
    scales = [2.0 / (iv.stop - iv.start) for iv in bulk.mesh.intervals]
    J = float(1.0 / prod(scales))

    has_dir = any(isinstance(bc, DirichletBoundaryCondition) for bc in bc_c.boundary_conditions)
    if not has_dir:
        return GalerkinSystem(
            mesh=bulk.mesh,
            m=bulk.m,
            sites=sites,
            scales=scales,
            J=J,
            has_dirichlet=False,
            A_bulk=A_bulk,
            b_bulk=b_bulk,
            A_dir=A_bulk,
            b_dir=b_bulk,
            Z=None,
            Z_T=None,
            P=None,
            scale_P=0.0,
            lift=None,
            M_bulk=M_bulk,
            M_dir=M_bulk,
            strategy=strategy,
        )

    Z, P, lift = assemble_mps_dirichlet_operators(bc_c, strategy)
    Z_T = Z.T.conj()
    # Two-pass SVD TT-rounding compresses Z_T @ A_bulk @ Z before computing norm and adding P
    A_dir_compressed = _round_mpo_fast((Z_T @ A_bulk @ Z).join(), strategy)
    norm_A = float(np.real_if_close(mpo_as_mps(A_dir_compressed).norm()))
    N = prod(A_dir_compressed.physical_dimensions())
    scale_P = max(norm_A / N, 1.0)
    A_dir = _round_mpo_fast((A_dir_compressed + scale_P * P).join(), strategy)

    b_shifted = simplify(b_bulk - A_bulk.apply(lift, strategy=strategy), strategy=strategy)
    b_dir = Z_T.apply(b_shifted, strategy=strategy)

    M_dir: MPO | None = None
    if M_bulk is not None:
        M_dir = _round_mpo_fast((Z_T @ M_bulk @ Z).join(), strategy)

    return GalerkinSystem(
        mesh=bulk.mesh,
        m=bulk.m,
        sites=sites,
        scales=scales,
        J=J,
        has_dirichlet=True,
        A_bulk=A_bulk,
        b_bulk=b_bulk,
        A_dir=A_dir,
        b_dir=b_dir,
        Z=Z,
        Z_T=Z_T,
        P=P,
        scale_P=scale_P,
        lift=lift,
        M_bulk=M_bulk,
        M_dir=M_dir,
        strategy=strategy,
    )


__all__ = [
    "GalerkinSystem",
    "assemble_galerkin_system",
]
