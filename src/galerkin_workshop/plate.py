"""Helpers for the cantilevered square elastic plate demo (Notebook 2).

Unit square plate [0, 1]^2 clamped at x = 0 and free on the other three edges,
solved for all (2^n_load)^2 point-load positions (x0, y0) simultaneously in MPS form.
"""

from __future__ import annotations

import json
import time

from IPython.display import HTML, display
import matplotlib.pyplot as plt
import numpy as np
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


def plot_cantilever_snapshots(
    w_mps: MPS,
    x_sp: np.ndarray,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    n_sp: int,
    n_p: int,
) -> None:
    """Show 4 physically distinct load cases: near wall, mid-center, free tip, free corner."""
    cases = [
        ("Near wall", (0.20, 0.50)),
        ("Mid-plate", (0.55, 0.50)),
        ("Free tip (bending)", (0.92, 0.50)),
        ("Free corner (torsion)", (0.92, 0.90)),
    ]
    X, Y = np.meshgrid(x_sp, x_sp, indexing="ij")
    fig, axes = plt.subplots(1, 4, figsize=(12.2, 3.1))
    levels = np.linspace(-0.095, 0.0, 25)
    for ax, (title, (tx, ty)) in zip(axes, cases):
        w_sl, x0, y0 = slice_cantilever_mps(w_mps, x0_grid, y0_grid, tx, ty, n_sp, n_p)
        im = ax.contourf(X, Y, w_sl, levels=levels, cmap="viridis")
        ax.plot([0, 0], [0, 1], color="#0F172A", lw=4.5)
        ax.plot(x0, y0, "rx", ms=9, mew=2.5)
        ax.set_aspect("equal")
        ax.set_xlim(-0.03, 1.02)
        ax.set_ylim(0.0, 1.0)
        ax.set_xticks([0, 0.5, 1])
        ax.set_yticks([0, 0.5, 1])
        ax.set_title(f"{title}\nmax |w| = {np.max(np.abs(w_sl)):.3f}", fontsize=9.5)

    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.82, label="Deflection $w(x, y)$")
    plt.show()


def plot_interactive_cantilever_3d(
    w_mps: MPS,
    x_sp: np.ndarray,
    x0_grid: np.ndarray,
    y0_grid: np.ndarray,
    n_sp: int,
    n_p: int,
    n_slider: int = 9,
) -> None:
    """Interactive 3D cantilevered plate with two independent sliders for load position (x0, y0)."""
    xs_s = np.linspace(float(x0_grid.min()), float(x0_grid.max()), n_slider)
    ys_s = np.linspace(float(y0_grid.min()), float(y0_grid.max()), n_slider)

    # Pre-slice n_slider x n_slider surfaces from the single 4D MPS (~0.02 s total!)
    Z_grid = []
    x0_vals, y0_vals = [], []
    for i, tx in enumerate(xs_s):
        row = []
        for j, ty in enumerate(ys_s):
            w_sl, rx, ry = slice_cantilever_mps(w_mps, x0_grid, y0_grid, float(tx), float(ty), n_sp, n_p)
            if j == 0:
                x0_vals.append(round(rx, 3))
            if i == 0:
                y0_vals.append(round(ry, 3))
            row.append(np.round(w_sl.T, 5).tolist())  # Plotly Surface expects z[iy, ix]
        Z_grid.append(row)

    uid = f"cantilever3d_{int(time.time() * 1000) % 100000}"
    payload = json.dumps({
        "x": np.round(x_sp, 4).tolist(),
        "y": np.round(x_sp, 4).tolist(),
        "x0": x0_vals,
        "y0": y0_vals,
        "Z": Z_grid,
    })

    html = f"""
    <div style="font-family: sans-serif; max-width: 820px;">
      <div style="display:flex; gap:28px; align-items:center; padding:8px 12px; background:#F8FAFC;
                  border:1px solid #CBD5E1; border-radius:8px; margin-bottom:6px;">
        <label style="font-size:14px;">
          <b>Load x<sub>0</sub>:</b>
          <input id="{uid}_sx" type="range" min="0" max="{n_slider - 1}" value="{n_slider - 2}"
                 style="vertical-align:middle; width:180px;">
          <span id="{uid}_vx">{x0_vals[-2]:.2f}</span>
        </label>
        <label style="font-size:14px;">
          <b>Load y<sub>0</sub>:</b>
          <input id="{uid}_sy" type="range" min="0" max="{n_slider - 1}" value="{n_slider // 2}"
                 style="vertical-align:middle; width:180px;">
          <span id="{uid}_vy">{y0_vals[n_slider // 2]:.2f}</span>
        </label>
        <span id="{uid}_maxw" style="font-size:13px; color:#0F766E; font-weight:bold;"></span>
      </div>
      <div id="{uid}_plot" style="width:800px; height:490px;"></div>
    </div>
    <script>
    (function() {{
      const D = {payload};
      const el = document.getElementById("{uid}_plot");
      const sx = document.getElementById("{uid}_sx");
      const sy = document.getElementById("{uid}_sy");
      const vx = document.getElementById("{uid}_vx");
      const vy = document.getElementById("{uid}_vy");
      const mw = document.getElementById("{uid}_maxw");

      function renderPlot() {{
        const ix = parseInt(sx.value), iy = parseInt(sy.value);
        const z = D.Z[ix][iy];
        const x0 = D.x0[ix], y0 = D.y0[iy];
        vx.textContent = x0.toFixed(2);
        vy.textContent = y0.toFixed(2);
        let maxAbs = 0;
        for (const r of z) for (const v of r) if (Math.abs(v) > maxAbs) maxAbs = Math.abs(v);
        mw.textContent = "max |w| = " + maxAbs.toFixed(4);

        const traces = [
          {{ type: "surface", x: D.x, y: D.y, z: z, colorscale: "Viridis", cmin: -0.095, cmax: 0.0,
             colorbar: {{ title: "w", len: 0.7 }} }},
          {{ type: "scatter3d", mode: "lines+markers",
             x: [x0, x0], y: [y0, y0], z: [0.035, -0.095],
             line: {{ color: "#E11D48", width: 7 }}, marker: {{ size: [4, 7], color: "#E11D48" }},
             showlegend: false }},
          {{ type: "scatter3d", mode: "lines",
             x: [0, 0], y: [0, 1], z: [0, 0],
             line: {{ color: "#0F172A", width: 9 }}, showlegend: false }}
        ];
        const layout = {{
          margin: {{ l: 0, r: 0, t: 10, b: 0 }},
          scene: {{
            xaxis: {{ title: "x (0 = clamped)", range: [0, 1] }},
            yaxis: {{ title: "y", range: [0, 1] }},
            zaxis: {{ title: "Deflection w", range: [-0.10, 0.04] }},
            aspectmode: "manual", aspectratio: {{ x: 1, y: 1, z: 0.5 }},
            camera: {{ eye: {{ x: 1.55, y: -1.45, z: 0.95 }} }}
          }},
          uirevision: "keep"
        }};
        Plotly.react(el, traces, layout);
      }}

      function boot() {{
        sx.addEventListener("input", renderPlot);
        sy.addEventListener("input", renderPlot);
        renderPlot();
      }}

      if (window.Plotly) {{
        boot();
      }} else {{
        const s = document.createElement("script");
        s.src = "https://cdn.plot.ly/plotly-2.35.2.min.js";
        s.onload = boot;
        document.head.appendChild(s);
      }}
    }})();
    </script>
    """
    display(HTML(html))
