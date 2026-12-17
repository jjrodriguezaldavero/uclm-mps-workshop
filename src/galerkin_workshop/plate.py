"""Helpers for the cantilevered square elastic plate demo (Notebook 2).

Unit square plate [0, 1]^2 clamped at x = 0 and free on the other three edges,
solved for all (2^n_load)^2 point-load positions (x0, y0) simultaneously in MPS form.
"""

from __future__ import annotations

import time

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import plotly.graph_objects as go
from seemps.analysis.mesh import ChebyshevInterval, Mesh
from seemps.state import MPS
from seemps_galerkin.problem import (
    BoundaryFace,
    BoundaryProblem,
    BulkProblem,
    DirichletBoundaryCondition,
    RobinBoundaryCondition,
    TensorField,
)

from .dense import solve_dense_bvp, vec_nd_chebyshev_transform


def slice_cantilever_mps(
    mps_4d: MPS,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    x0: float,
    y0: float,
    n_sp: int,
    n_p: int,
) -> tuple[np.ndarray, float, float]:
    """Extract the 2D deflection w(x, y) at the nearest grid point to load (x0, y0) in < 0.2 ms."""
    ix0 = int(np.argmin(np.abs(x0_grid - x0)))
    iy0 = int(np.argmin(np.abs(y0_grid - y0)))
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
    return w, float(x0_grid[ix0]), float(y0_grid[iy0])


def solve_dense_cantilever(n_sp: int, x0: float, y0: float, sigma: float = 0.12) -> np.ndarray:
    """Dense Chebyshev-Galerkin baseline for ONE load position (x0, y0) on [0, 1]^2."""
    N_sp = 2**n_sp
    iv = ChebyshevInterval(0.0, 1.0, N_sp)
    x = iv.to_vector()
    X, Y = np.meshgrid(x, x, indexing="ij")
    mesh = Mesh([iv, iv])

    principal = TensorField((2, 2, 1, 1), mesh.dimensions)
    principal[0, 0, 0, 0] = np.ones(N_sp * N_sp)
    principal[1, 1, 0, 0] = np.ones(N_sp * N_sp)
    reaction = TensorField((1, 1), mesh.dimensions)
    source = TensorField((1,), mesh.dimensions)
    source[0] = (-np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (2 * sigma**2))).ravel()

    def z1() -> TensorField:
        t = TensorField((1,), (N_sp,))
        t[0] = np.zeros(N_sp)
        return t

    def z2() -> TensorField:
        t = TensorField((1, 1), (N_sp,))
        t[0, 0] = np.zeros(N_sp)
        return t

    bcs = [
        DirichletBoundaryCondition(BoundaryFace(0, True), z1()),
        RobinBoundaryCondition(BoundaryFace(0, False), z2(), z1()),
        RobinBoundaryCondition(BoundaryFace(1, True), z2(), z1()),
        RobinBoundaryCondition(BoundaryFace(1, False), z2(), z1()),
    ]
    coeffs = solve_dense_bvp(BulkProblem(mesh, principal, reaction, source), BoundaryProblem(mesh, bcs))
    return vec_nd_chebyshev_transform(coeffs, (N_sp, N_sp), inverse=True).reshape(N_sp, N_sp)


def plot_benchmark(
    w_mps: MPS,
    x_sp: np.ndarray,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    t_mps: float,
    n_sp: int,
    n_p: int,
    sigma: float = 0.12,
    load_pos: tuple[float, float] = (0.85, 0.85),
) -> None:
    """Verify MPS slice accuracy against a dense solve and plot the all-at-once speedup."""
    n_loads = (2**n_p) ** 2
    t0 = time.perf_counter()
    w_sl, x0, y0 = slice_cantilever_mps(w_mps, x0_grid, y0_grid, *load_pos, n_sp, n_p)
    t_slice = time.perf_counter() - t0

    t0 = time.perf_counter()
    w_dense = solve_dense_cantilever(n_sp, x0, y0, sigma)
    t_dense_one = time.perf_counter() - t0

    rel_err = np.linalg.norm(w_sl - w_dense) / np.linalg.norm(w_dense)
    t_dense_all = t_dense_one * n_loads
    print(f"Slice error vs dense : {rel_err:.2e}  (extracted in {t_slice * 1e3:.2f} ms)")
    print(f"Dense (1 position)   : {t_dense_one * 1e3:.1f} ms  ->  {n_loads:,} positions = {t_dense_all / 60:.1f} min")
    print(f"MPS (all {n_loads:,})   : {t_mps:.2f} s  ->  {t_dense_all / t_mps:,.0f}× speedup!")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.4))
    j_cut = int(np.argmin(np.abs(x_sp - y0)))
    ax1.plot(x_sp, w_dense[:, j_cut], lw=3.2, color="#94A3B8", label="Dense (1 solve)")
    ax1.plot(x_sp, w_sl[:, j_cut], "o--", ms=4.5, lw=1.6, color="#2B5B84", label="MPS slice (all-at-once)")
    ax1.axvline(0.0, color="#0F172A", lw=2.5, label="Clamped edge ($x=0$)")
    ax1.set(
        xlabel="$x$ (distance from clamped wall)",
        ylabel="Deflection $w$",
        title=f"Deflection at load ({x0:.2f}, {y0:.2f}) | err = {rel_err:.1e}",
    )
    ax1.legend(fontsize=8.5)
    ax1.grid(alpha=0.25)

    ax2.bar(
        [f"All-at-once MPS\n({n_loads:,} positions)", f"Dense one-by-one\n({n_loads:,} solves)"],
        [t_mps, t_dense_all],
        color=["#0F766E", "#D94848"],
        width=0.5,
    )
    ax2.set_yscale("log")
    ax2.set_ylabel("Wall-clock time [s]")
    ax2.set_title(f"{t_dense_all / t_mps:,.0f}× faster for all {n_loads:,} positions")
    ax2.text(0, t_mps * 1.45, f"{t_mps:.2f} s", ha="center", fontweight="bold", color="#0F766E")
    ax2.text(1, t_dense_all * 0.42, f"{t_dense_all / 60:.1f} min", ha="center", fontweight="bold", color="white")
    ax2.set_ylim(0.2, t_dense_all * 4)
    ax2.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.show()


def plot_cantilever_bending_3d(
    w_mps: MPS,
    x_sp: np.ndarray,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    n_sp: int,
    n_p: int,
) -> None:
    """3D views of the bending cantilevered plate: near wall, tip bending, and corner torsion."""
    cases = [
        ("Near clamped wall", (0.22, 0.50)),
        ("Free tip (bending)", (0.92, 0.50)),
        ("Free corner (bending + torsion)", (0.92, 0.90)),
    ]
    X, Y = np.meshgrid(x_sp, x_sp, indexing="ij")
    fig = plt.figure(figsize=(13.2, 4.2))

    for k, (title, (tx, ty)) in enumerate(cases, 1):
        ax = fig.add_subplot(1, 3, k, projection="3d")
        w_sl, x0, y0 = slice_cantilever_mps(w_mps, x0_grid, y0_grid, tx, ty, n_sp, n_p)

        # Clamped rigid wall at x = 0
        wall = [[(0, 0, -0.095), (0, 1, -0.095), (0, 1, 0.03), (0, 0, 0.03)]]
        ax.add_collection3d(Poly3DCollection(wall, facecolor="#334155", alpha=0.28, edgecolor="#0F172A", lw=1.2))

        # Undeformed flat reference plate at z = 0
        ax.plot_wireframe(
            np.array([[0, 0], [1, 1]]),
            np.array([[0, 1], [0, 1]]),
            np.zeros((2, 2)),
            color="#94A3B8",
            lw=1.0,
            ls="--",
        )

        # Deformed plate surface
        ax.plot_surface(
            X, Y, w_sl, cmap="viridis", vmin=-0.088, vmax=0.0,
            edgecolor="#1E293B", linewidth=0.25, antialiased=True, alpha=0.95,
        )

        # Downward red force arrow at (x0, y0)
        ix_l = int(np.argmin(np.abs(x_sp - x0)))
        iy_l = int(np.argmin(np.abs(x_sp - y0)))
        w_load = float(w_sl[ix_l, iy_l])
        ax.quiver(x0, y0, w_load + 0.042, 0, 0, -0.038, color="#E11D48", lw=2.6, arrow_length_ratio=0.32)

        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_zlim(-0.095, 0.045)
        ax.set_box_aspect((1.15, 1.0, 0.65))
        ax.view_init(elev=24, azim=-56)
        ax.set_xlabel("$x$ (clamped at 0)", labelpad=4, fontsize=8.5)
        ax.set_ylabel("$y$", labelpad=4, fontsize=8.5)
        ax.set_zlabel("$w$", labelpad=2, fontsize=8.5)
        ax.set_title(f"{title}\nload ({x0:.2f}, {y0:.2f}) · max |w| = {np.max(np.abs(w_sl)):.3f}", fontsize=9.8)

    plt.tight_layout()
    plt.show()


def plot_interactive_cantilever_3d(
    w_mps: MPS,
    x_sp: np.ndarray,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    n_sp: int,
    n_p: int,
) -> None:
    """Native Plotly 3D cantilevered plate with slider + Play sweeping bending and torsion."""
    # Path: (1) wall -> tip along centerline (bending), then (2) tip sweep y0 across free edge (torsion)
    bend_x = np.linspace(0.15, 0.92, 11)
    bend_y = np.full_like(bend_x, 0.50)
    tors_y = np.concatenate([np.linspace(0.55, 0.92, 7), np.linspace(0.85, 0.08, 12)])
    tors_x = np.full_like(tors_y, 0.92)
    path_x = np.concatenate([bend_x, tors_x])
    path_y = np.concatenate([bend_y, tors_y])

    # Undeformed translucent reference plane & clamped wall
    ref_plane = go.Surface(
        x=[0, 1], y=[0, 1], z=[[0, 0], [0, 0]],
        colorscale=[[0, "#94A3B8"], [1, "#94A3B8"]], showscale=False, opacity=0.18, hoverinfo="skip",
    )
    clamped_wall = go.Mesh3d(
        x=[0, 0, 0, 0], y=[0, 1, 1, 0], z=[-0.095, -0.095, 0.03, 0.03],
        i=[0, 0], j=[1, 2], k=[2, 3], color="#334155", opacity=0.35, hoverinfo="skip",
    )

    frames, steps = [], []
    for k, (px, py) in enumerate(zip(path_x, path_y)):
        w_sl, x0_k, y0_k = slice_cantilever_mps(w_mps, x0_grid, y0_grid, float(px), float(py), n_sp, n_p)
        ix_l, iy_l = int(np.argmin(np.abs(x_sp - x0_k))), int(np.argmin(np.abs(x_sp - y0_k)))
        w_load = float(w_sl[ix_l, iy_l])

        surface = go.Surface(
            x=x_sp, y=x_sp, z=w_sl.T, colorscale="Viridis", cmin=-0.090, cmax=0.0,
            showscale=(k == 0), colorbar=dict(title="w", len=0.7),
            contours=dict(z=dict(show=True, usecolormap=False, color="rgba(255,255,255,0.28)", width=1)),
        )
        load_arrow = go.Scatter3d(
            x=[x0_k, x0_k], y=[y0_k, y0_k], z=[w_load + 0.045, w_load],
            mode="lines+markers", line=dict(color="#E11D48", width=8),
            marker=dict(size=[3, 8], color="#E11D48", symbol=["circle", "diamond"]),
            showlegend=False,
        )
        frames.append(go.Frame(data=[surface, load_arrow, ref_plane, clamped_wall], name=str(k)))
        steps.append(
            dict(
                method="animate",
                label=f"({x0_k:.2f}, {y0_k:.2f})",
                args=[[str(k)], dict(mode="immediate", frame=dict(duration=0, redraw=True))],
            )
        )

    fig = go.Figure(data=frames[0].data, frames=frames)
    fig.update_layout(
        title="Cantilevered Plate (Clamped at x = 0) — Drag Slider to Move Point Load (x₀, y₀)",
        width=820,
        height=540,
        showlegend=False,
        scene=dict(
            xaxis=dict(title="x (clamped at 0)", range=[0, 1]),
            yaxis=dict(title="y", range=[0, 1]),
            zaxis=dict(title="Deflection w", range=[-0.095, 0.045]),
            aspectmode="manual",
            aspectratio=dict(x=1.15, y=1.0, z=0.62),
            camera=dict(eye=dict(x=1.55, y=-1.55, z=0.88)),
        ),
        sliders=[dict(active=0, currentvalue={"prefix": "Load (x₀, y₀) = "}, steps=steps)],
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
                        args=[None, dict(frame=dict(duration=110, redraw=True), fromcurrent=True)],
                    )
                ],
            )
        ],
    )
    fig.show()
