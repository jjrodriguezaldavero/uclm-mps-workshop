"""Geometry, dense baseline, and visualization helpers for the circular elastic plate demo.

Keeps Notebook 2 focused on the core SeeMPS / seemps_galerkin primitives while abstracting
Jacobian pullback math, dense reference assembly, and plotting boilerplate.
"""

from __future__ import annotations

from dataclasses import dataclass
import time

import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
from seemps.analysis.mesh import ChebyshevInterval, Mesh
from seemps.state import MPS, Strategy
from seemps_galerkin.problem import (
    BoundaryFace,
    BoundaryProblem,
    BulkProblem,
    DirichletBoundaryCondition,
    TensorField,
)

from .dense import solve_dense_bvp, vec_nd_chebyshev_transform


@dataclass
class CircularPlateGeometry:
    """Reference intervals, physical disk coordinates, and pullback metric fields."""

    n_spatial: int
    n_load: int
    iv_sp: ChebyshevInterval
    iv_p: ChebyshevInterval
    X_disk: np.ndarray
    Y_disk: np.ndarray
    detJ: np.ndarray
    C00: np.ndarray
    C01: np.ndarray
    C11: np.ndarray
    p_grid: np.ndarray

    @property
    def sites_4d(self) -> tuple[int, int, int, int]:
        return (self.n_spatial, self.n_load, self.n_spatial, self.n_load)

    @property
    def n_load_positions(self) -> int:
        return (2**self.n_load) ** 2


def squircle_map(x: np.ndarray, y: np.ndarray):
    """Smooth singularity-free diffeomorphism [-1, 1]^2 -> unit disk X^2 + Y^2 <= 1."""
    sx = np.sqrt(1.0 - 0.5 * x**2)
    sy = np.sqrt(1.0 - 0.5 * y**2)
    X, Y = x * sy, y * sx
    J00, J01 = sy, -0.5 * x * y / sy
    J10, J11 = -0.5 * x * y / sx, sx
    detJ = J00 * J11 - J01 * J10
    C00 = (J11**2 + J01**2) / detJ
    C11 = (J10**2 + J00**2) / detJ
    C01 = -(J11 * J10 + J01 * J00) / detJ
    return X, Y, detJ, C00, C01, C11


def build_circular_plate_geometry(
    n_spatial: int = 4, n_load: int = 7, load_radius: float = 0.65
) -> CircularPlateGeometry:
    """Create Chebyshev grids and pullback metric tensors for the unit circular disk."""
    iv_sp = ChebyshevInterval(-1.0, 1.0, 2**n_spatial)
    iv_p = ChebyshevInterval(-load_radius, load_radius, 2**n_load)
    x_sp, p_grid = iv_sp.to_vector(), iv_p.to_vector()
    X2, Y2 = np.meshgrid(x_sp, x_sp, indexing="ij")
    X_disk, Y_disk, detJ, C00, C01, C11 = squircle_map(X2, Y2)
    return CircularPlateGeometry(
        n_spatial=n_spatial,
        n_load=n_load,
        iv_sp=iv_sp,
        iv_p=iv_p,
        X_disk=X_disk,
        Y_disk=Y_disk,
        detJ=detJ,
        C00=C00,
        C01=C01,
        C11=C11,
        p_grid=p_grid,
    )


def lift_spatial_to_4d(arr_2d: np.ndarray, geom: CircularPlateGeometry, strategy: Strategy) -> MPS:
    """Embed a 2D spatial field f(x, y) into 4D ordering (x, x0, y, y0) constant in (x0, y0)."""
    n_sp, n_p = geom.n_spatial, geom.n_load
    m2 = MPS.from_vector(arr_2d.ravel(), [2] * (2 * n_sp), normalize=False, strategy=strategy)
    cx, cy = list(m2)[:n_sp], list(m2)[n_sp:]
    r = cx[-1].shape[2]
    id_x0 = [np.stack([np.eye(r), np.eye(r)], axis=1) for _ in range(n_p)]
    ones_y0 = [np.ones((1, 2, 1)) for _ in range(n_p)]
    return MPS(cx + id_x0 + cy + ones_y0)


def slice_plate_mps(
    mps_4d: MPS, geom: CircularPlateGeometry, x0: float, y0: float
) -> tuple[np.ndarray, float, float]:
    """Extract the 2D deflection field w(X, Y) at the nearest load grid point to (x0, y0)."""
    n_sp, n_p = geom.n_spatial, geom.n_load
    ix0 = int(np.argmin(np.abs(geom.p_grid - x0)))
    iy0 = int(np.argmin(np.abs(geom.p_grid - y0)))
    bx = [(ix0 >> (n_p - 1 - k)) & 1 for k in range(n_p)]
    by = [(iy0 >> (n_p - 1 - k)) & 1 for k in range(n_p)]
    cores = list(mps_4d)

    Mx = np.eye(cores[n_sp].shape[0])
    for core, bit in zip(cores[n_sp : n_sp + n_p], bx):
        Mx = Mx @ core[:, bit, :]

    vy = np.array([1.0])
    for core, bit in zip(reversed(cores[2 * n_sp + n_p :]), reversed(by)):
        vy = core[:, bit, :] @ vy

    sp_x = list(cores[:n_sp])
    sp_x[-1] = np.einsum("ijk,kl->ijl", sp_x[-1], Mx)
    sp_y = list(cores[n_sp + n_p : 2 * n_sp + n_p])
    sp_y[-1] = np.einsum("ijk,k->ij", sp_y[-1], vy)[..., None]

    N_sp = 2**n_sp
    w = np.real(MPS(sp_x + sp_y).to_vector()).reshape(N_sp, N_sp)
    return w, float(geom.p_grid[ix0]), float(geom.p_grid[iy0])


def solve_dense_circular_plate(
    geom: CircularPlateGeometry,
    x0: float,
    y0: float,
    stiffness: float = 1.0,
    kappa: float = 1.5,
    sigma: float = 0.28,
) -> np.ndarray:
    """Dense Chebyshev-Galerkin baseline for ONE load position (x0, y0)."""
    N_sp = 2**geom.n_spatial
    mesh = Mesh([geom.iv_sp, geom.iv_sp])

    principal = TensorField((2, 2, 1, 1), mesh.dimensions)
    principal[0, 0, 0, 0] = (stiffness * geom.C00).ravel()
    principal[1, 1, 0, 0] = (stiffness * geom.C11).ravel()
    principal[0, 1, 0, 0] = (stiffness * geom.C01).ravel()
    principal[1, 0, 0, 0] = (stiffness * geom.C01).ravel()

    reaction = TensorField((1, 1), mesh.dimensions)
    reaction[0, 0] = (kappa * geom.detJ).ravel()

    source = TensorField((1,), mesh.dimensions)
    source[0] = (
        -geom.detJ * np.exp(-((geom.X_disk - x0) ** 2 + (geom.Y_disk - y0) ** 2) / (2 * sigma**2))
    ).ravel()

    conds = []
    for dim in (0, 1):
        for is_left in (True, False):
            tf = TensorField((1,), (N_sp,))
            tf[0] = np.zeros(N_sp)
            conds.append(DirichletBoundaryCondition(BoundaryFace(dim, is_left), tf))

    coeffs = solve_dense_bvp(BulkProblem(mesh, principal, reaction, source), BoundaryProblem(mesh, conds))
    return vec_nd_chebyshev_transform(coeffs, (N_sp, N_sp), inverse=True).reshape(N_sp, N_sp)


def plot_benchmark(
    w_mps_4d: MPS,
    geom: CircularPlateGeometry,
    t_mps: float,
    load_pos: tuple[float, float] = (-0.4, 0.4),
    stiffness: float = 1.0,
    kappa: float = 1.5,
    sigma: float = 0.28,
) -> None:
    """Compare one MPS slice against a dense single solve and plot accuracy + speedup."""
    t0 = time.perf_counter()
    w_mps, x0, y0 = slice_plate_mps(w_mps_4d, geom, *load_pos)
    t_slice = time.perf_counter() - t0

    t0 = time.perf_counter()
    w_dense = solve_dense_circular_plate(geom, x0, y0, stiffness, kappa, sigma)
    t_dense_one = time.perf_counter() - t0

    rel_err = np.linalg.norm(w_mps - w_dense) / np.linalg.norm(w_dense)
    t_dense_all = t_dense_one * geom.n_load_positions
    print(f"Slice error vs dense : {rel_err:.2e}  (extracted in {t_slice * 1e3:.2f} ms)")
    print(
        f"Dense (1 position)   : {t_dense_one:.2f} s  ->  "
        f"{geom.n_load_positions:,} positions = {t_dense_all / 3600:.1f} hours"
    )
    print(
        f"MPS (all {geom.n_load_positions:,})   : {t_mps:.2f} s  ->  "
        f"{t_dense_all / t_mps:,.0f}× speedup!"
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.5))
    mid = geom.X_disk.shape[1] // 2
    ax1.plot(geom.X_disk[:, mid], w_dense[:, mid], lw=3.2, color="#94A3B8", label="Dense (1 solve)")
    ax1.plot(
        geom.X_disk[:, mid],
        w_mps[:, mid],
        "o--",
        ms=4.5,
        lw=1.6,
        color="#2B5B84",
        label="MPS slice (all-at-once)",
    )
    ax1.set(
        xlabel="Radial position $X$",
        ylabel="Deflection $w$",
        title=f"Cross-section at load ({x0:.2f}, {y0:.2f}) | err = {rel_err:.1e}",
    )
    ax1.legend()
    ax1.grid(alpha=0.25)

    ax2.bar(
        [
            f"All-at-once MPS\n({geom.n_load_positions:,} positions)",
            f"Dense one-by-one\n({geom.n_load_positions:,} solves)",
        ],
        [t_mps, t_dense_all],
        color=["#0F766E", "#D94848"],
        width=0.5,
    )
    ax2.set_yscale("log")
    ax2.set_ylabel("Wall-clock time [s]")
    ax2.set_title(f"{t_dense_all / t_mps:,.0f}× faster for all {geom.n_load_positions:,} positions")
    ax2.text(0, t_mps * 1.4, f"{t_mps:.1f} s", ha="center", fontweight="bold", color="#0F766E")
    ax2.text(1, t_dense_all * 0.45, f"{t_dense_all / 3600:.1f} hours", ha="center", fontweight="bold", color="white")
    ax2.set_ylim(1, t_dense_all * 4)
    ax2.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.show()


def plot_plate_snapshots(
    w_mps_4d: MPS,
    geom: CircularPlateGeometry,
    positions: list[tuple[float, float]] | None = None,
) -> None:
    """Plot instant 2D circular deflection contours for several load positions."""
    if positions is None:
        positions = [(0.0, 0.0), (0.25, 0.15), (-0.42, 0.29), (0.55, -0.35)]
    theta_rim = np.linspace(0, 2 * np.pi, 200)

    fig, axes = plt.subplots(1, len(positions), figsize=(3.1 * len(positions), 3.1))
    levels = np.linspace(-0.085, 0.0, 25)
    for ax, (tx, ty) in zip(axes, positions):
        w_sl, x0, y0 = slice_plate_mps(w_mps_4d, geom, tx, ty)
        im = ax.contourf(geom.X_disk, geom.Y_disk, w_sl, levels=levels, cmap="viridis")
        ax.plot(np.cos(theta_rim), np.sin(theta_rim), "k-", lw=1.6)
        ax.plot(x0, y0, "rx", ms=9, mew=2.5)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"Load ({x0:.2f}, {y0:.2f})\nmax |w| = {np.max(np.abs(w_sl)):.3f}", fontsize=9.5)

    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.82, label="Deflection $w(X, Y)$")
    plt.show()


def plot_interactive_plate_3d(
    w_mps_4d: MPS, geom: CircularPlateGeometry, n_frames: int = 30
) -> None:
    """Interactive 3D deformed circular plate with a smooth slider sweeping the load position."""
    ts = np.linspace(0.0, 1.0, n_frames)
    r_path = 0.62 * ts
    ang_path = 3.0 * np.pi * ts
    x_path, y_path = r_path * np.cos(ang_path), r_path * np.sin(ang_path)

    frames, steps = [], []
    for k, (px, py) in enumerate(zip(x_path, y_path)):
        w_sl, x0_k, y0_k = slice_plate_mps(w_mps_4d, geom, float(px), float(py))
        frame_data = [
            go.Surface(
                x=geom.X_disk,
                y=geom.Y_disk,
                z=w_sl,
                colorscale="Viridis",
                cmin=-0.085,
                cmax=0.0,
                showscale=(k == 0),
                colorbar=dict(title="w", len=0.7),
            ),
            go.Scatter3d(
                x=[x0_k, x0_k],
                y=[y0_k, y0_k],
                z=[0.04, -0.09],
                mode="lines+markers",
                line=dict(color="#E11D48", width=6),
                marker=dict(size=[5, 7], color="#E11D48"),
                name="Load",
            ),
        ]
        frames.append(go.Frame(data=frame_data, name=str(k)))
        steps.append(
            dict(
                method="animate",
                label=f"r={np.hypot(x0_k, y0_k):.2f}",
                args=[[str(k)], dict(mode="immediate", frame=dict(duration=0, redraw=True))],
            )
        )

    fig = go.Figure(data=frames[0].data, frames=frames)
    fig.update_layout(
        title="Clamped Circular Elastic Plate — Drag Slider to Move Load",
        width=780,
        height=520,
        showlegend=False,
        scene=dict(
            xaxis_title="X",
            yaxis_title="Y",
            zaxis_title="Deflection w",
            zaxis=dict(range=[-0.095, 0.045]),
            aspectmode="manual",
            aspectratio=dict(x=1, y=1, z=0.45),
            camera=dict(eye=dict(x=1.45, y=1.35, z=0.95)),
        ),
        sliders=[dict(active=0, currentvalue={"prefix": "Load radius: "}, steps=steps)],
        updatemenus=[
            dict(
                type="buttons",
                showactive=False,
                x=0.02,
                y=0.02,
                buttons=[
                    dict(
                        label="Play",
                        method="animate",
                        args=[None, dict(frame=dict(duration=90, redraw=True), fromcurrent=True)],
                    )
                ],
            )
        ],
    )
    fig.show()
