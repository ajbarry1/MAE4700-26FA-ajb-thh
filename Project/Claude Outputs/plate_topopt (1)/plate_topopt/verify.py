"""
verify.py  -  Runs every verification check and makes the Section 4 plots.
Report link: Section 3.6 (verification plan) and Section 4 (results).

Run:   python verify.py
Output: results/verification_summary.txt and results/*.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from mesh import rect_mesh, nodes_where
from element import element_stiffness, shape_functions
from fea import assemble_stiffness, pressure_load, edge_line_load, solve

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
lines = []


def log(s=""):
    print(s)
    lines.append(s)


def clamp_dofs(nodes):
    nodes = np.asarray(nodes)
    return np.concatenate([3 * nodes, 3 * nodes + 1, 3 * nodes + 2])


# Benchmark material: aluminum (typical 6061 values)
E_AL, NU_AL = 70e9, 0.33

# ---------------------------------------------------------------------------
# 1. Element-level checks
# ---------------------------------------------------------------------------
log("=" * 70)
log("1. ELEMENT CHECKS")
log("=" * 70)

N, dN = shape_functions(0.3, -0.7)
log(f"Shape functions sum to 1:            {N.sum():.15f}")
log(f"Shape function derivatives sum to 0: {np.abs(dN.sum(axis=1)).max():.2e}")

for name, xy in [("square", np.array([[1, 1], [0, 1], [0, 0], [1, 0]], float) * 0.01),
                 ("skewed", np.array([[1.2, 1.1], [0.1, 0.9], [0, 0], [1, 0.2]]) * 0.01)]:
    K, Kb, Ks = element_stiffness(xy, E_AL, NU_AL, 0.001)
    x, y = xy[:, 0], xy[:, 1]
    modes = []
    v = np.zeros(12); v[0::3] = 1.0; modes.append(("lift", v))
    v = np.zeros(12); v[0::3] = x; v[1::3] = 1.0; modes.append(("tilt about y", v))
    v = np.zeros(12); v[0::3] = y; v[2::3] = 1.0; modes.append(("tilt about x", v))
    log(f"\n{name} element:")
    log(f"  symmetry error |K - K^T| / |K|  = {np.abs(K - K.T).max() / np.abs(K).max():.1e}")
    for mname, v in modes:
        r = np.linalg.norm(K @ v) / (np.linalg.norm(K) * np.linalg.norm(v))
        log(f"  rigid mode '{mname}': |K v| / (|K||v|) = {r:.1e}  (should be ~0)")
    h = 0.01
    S = np.diag([1.0, h, h] * 4)                 # make w and h*theta comparable
    ev = np.sort(np.linalg.eigvalsh(S @ K @ S)) / np.abs(np.linalg.eigvalsh(S @ K @ S)).max()
    log(f"  5 smallest scaled eigenvalues: {np.array2string(ev[:5], precision=2)}")
    log(f"  -> {np.sum(np.abs(ev) < 1e-14)} zero-energy modes (expected 3)")

# Thickness scaling of K_b and K_s
xy = np.array([[1, 1], [0, 1], [0, 0], [1, 0]], float) * 0.01
_, Kb1, Ks1 = element_stiffness(xy, E_AL, NU_AL, 0.001)
_, Kb2, Ks2 = element_stiffness(xy, E_AL, NU_AL, 0.002)
log(f"\nDoubling t:  K_b grows by {np.abs(Kb2).max() / np.abs(Kb1).max():.3f} (expected 8)")
log(f"             K_s grows by {np.abs(Ks2).max() / np.abs(Ks1).max():.3f} (expected 2)")

# ---------------------------------------------------------------------------
# 2. Benchmark A: cantilever strip vs Euler-Bernoulli beam
# ---------------------------------------------------------------------------
log("\n" + "=" * 70)
log("2. BENCHMARK A: CANTILEVER STRIP (100 x 10 x 1 mm aluminum)")
log("=" * 70)
L, b, t, P = 0.100, 0.010, 0.001, 1.0
I = b * t**3 / 12
w_EB = P * L**3 / (3 * E_AL * I)
log(f"Beam theory tip deflection PL^3/3EI = {w_EB * 1e3:.4f} mm  (P = {P} N)")
log(f"{'mesh':>8} {'w_tip [mm]':>12} {'w/w_beam':>10} {'sum R / P':>10} {'C - u^T K u':>12}")
strip_rows = []
for nx, ny in [(10, 1), (20, 2), (40, 4), (80, 8)]:
    c, cn = rect_mesh(L, b, nx, ny)
    K = assemble_stiffness(c, cn, E_AL, NU_AL, t)
    root = nodes_where(c, lambda x, y: np.isclose(x, 0))
    tip = nodes_where(c, lambda x, y: np.isclose(x, L))
    F = edge_line_load(c, tip, P, along=1)
    u, R, ch = solve(K, F, clamp_dofs(root))
    w_tip = u[3 * tip].mean()
    rel_energy = abs(ch["compliance"] - ch["strain_energy_x2"]) / ch["compliance"]
    strip_rows.append((nx, w_tip / w_EB))
    log(f"{nx:>4}x{ny:<3} {w_tip * 1e3:12.4f} {w_tip / w_EB:10.4f} "
        f"{-R[3 * root].sum() / P:10.6f} {rel_energy:12.1e}")
log("Plate result is about 1% stiffer than beam theory: the clamp stops the")
log("sideways (Poisson) contraction near the root, which beam theory ignores.")

# ---------------------------------------------------------------------------
# 3. Benchmark B: square cantilever plate (for the ANSYS comparison)
# ---------------------------------------------------------------------------
log("\n" + "=" * 70)
log("3. BENCHMARK B: SQUARE CANTILEVER PLATE (100 x 100 x 1 mm aluminum)")
log("   Clamp x = 0, uniform line load P = 1 N on edge x = 100 mm, other edges free")
log("=" * 70)
L, t, P = 0.100, 0.001, 1.0
log(f"{'mesh':>8} {'avg tip w [mm]':>15} {'corner w [mm]':>14} {'center-edge w [mm]':>19}")
sq_res = []
for n in [4, 8, 16, 32, 64]:
    c, cn = rect_mesh(L, L, n, n)
    K = assemble_stiffness(c, cn, E_AL, NU_AL, t)
    root = nodes_where(c, lambda x, y: np.isclose(x, 0))
    tip = nodes_where(c, lambda x, y: np.isclose(x, L))
    F = edge_line_load(c, tip, P, along=1)
    u, R, ch = solve(K, F, clamp_dofs(root))
    corner = nodes_where(c, lambda x, y: np.isclose(x, L) & np.isclose(y, 0))[0]
    midedge = nodes_where(c, lambda x, y: np.isclose(x, L) & np.isclose(y, L / 2))[0]
    # average over the edge using the trapezoid rule
    ys = c[tip, 1]; order = np.argsort(ys)
    w_avg = np.trapezoid(u[3 * tip][order], ys[order]) / L
    sq_res.append((n, w_avg, u[3 * corner], u[3 * midedge]))
    log(f"{n:>4}x{n:<3} {w_avg * 1e3:15.5f} {u[3 * corner] * 1e3:14.5f} {u[3 * midedge] * 1e3:19.5f}")
    if n == 32:
        sq_plot = (c, u, n)
log("Use these numbers for the ANSYS comparison (same plate, same load).")

c, u, n = sq_plot
fig, ax = plt.subplots(figsize=(5.2, 4.2))
W = u[0::3].reshape(n + 1, n + 1) * 1e3
cs = ax.contourf(c[:, 0].reshape(n + 1, n + 1) * 1e3, c[:, 1].reshape(n + 1, n + 1) * 1e3, W, 20, cmap="viridis")
fig.colorbar(cs, label="Deflection w [mm]")
ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
ax.set_title("Square cantilever plate, 32 x 32 mesh\n(clamped at x = 0, 1 N line load at x = 100 mm)")
ax.set_aspect("equal"); fig.tight_layout()
fig.savefig(os.path.join(OUT, "B_square_cantilever_deflection.png"), dpi=200); plt.close(fig)

# ---------------------------------------------------------------------------
# 4. Benchmark C: clamped square plate under uniform pressure
# ---------------------------------------------------------------------------
log("\n" + "=" * 70)
log("4. BENCHMARK C: CLAMPED SQUARE PLATE, UNIFORM PRESSURE")
log("   Kirchhoff (thin plate) reference: w_center = 0.00126 q L^4 / D  [Timoshenko]")
log("=" * 70)
W_REF = 0.00126
L, q = 0.100, 1000.0


def clamped_plate(n, t, shear="mitc4"):
    c, cn = rect_mesh(L, L, n, n)
    K = assemble_stiffness(c, cn, E_AL, NU_AL, t, shear)
    edge = nodes_where(c, lambda x, y: np.isclose(x, 0) | np.isclose(y, 0)
                       | np.isclose(x, L) | np.isclose(y, L))
    F = pressure_load(c, cn, q)
    u, _, _ = solve(K, F, clamp_dofs(edge))
    mid = nodes_where(c, lambda x, y: np.isclose(x, L / 2) & np.isclose(y, L / 2))[0]
    D = E_AL * t**3 / (12 * (1 - NU_AL**2))
    return u[3 * mid] * D / (q * L**4)


# 4a. mesh convergence at t/L = 0.01
log("\n4a. Mesh convergence, t/L = 0.01")
log(f"{'mesh':>8} {'w D / (q L^4)':>14} {'error vs 0.00126':>17}")
meshes = [4, 8, 16, 32, 64]
conv = []
for n in meshes:
    wh = clamped_plate(n, 0.01 * L)
    conv.append(wh)
    log(f"{n:>4}x{n:<3} {wh:14.6f} {100 * (wh - W_REF) / W_REF:16.2f}%")
log("The table value 0.00126 is rounded (the series solution is about 0.001265).")
log("The converged result is slightly higher because Mindlin theory includes a")
log("small amount of shear deflection that thin-plate (Kirchhoff) theory ignores.")

fig, ax = plt.subplots(figsize=(5.2, 3.8))
ax.plot(meshes, conv, "o-", label="MITC4 (this code), t/L = 0.01")
ax.axhline(W_REF, color="k", ls="--", label="Kirchhoff reference 0.00126")
ax.set_xscale("log", base=2); ax.set_xticks(meshes); ax.set_xticklabels([f"{m}x{m}" for m in meshes])
ax.set_xlabel("Mesh"); ax.set_ylabel(r"Normalized center deflection $wD/(qL^4)$")
ax.set_title("Clamped square plate: mesh convergence")
ax.legend(); ax.grid(alpha=0.3); fig.tight_layout()
fig.savefig(os.path.join(OUT, "C_clamped_plate_convergence.png"), dpi=200); plt.close(fig)

# 4b. shear locking study: MITC4 vs plain Q4 shear as the plate gets thinner
log("\n4b. Shear locking study, 16 x 16 mesh (ratio = w / w_Kirchhoff)")
log(f"{'t/L':>8} {'MITC4':>10} {'plain Q4 (locks)':>18}")
ratios = [0.1, 0.05, 0.02, 0.01, 0.005, 0.001, 0.0001]
m_vals, p_vals = [], []
for r in ratios:
    m = clamped_plate(16, r * L, "mitc4") / W_REF
    p = clamped_plate(16, r * L, "plain") / W_REF
    m_vals.append(m); p_vals.append(p)
    log(f"{r:>8} {m:10.4f} {p:18.4f}")
log("MITC4 stays near 1 as the plate gets thin. The plain element's deflection")
log("collapses toward 0: that is shear locking.")

fig, ax = plt.subplots(figsize=(5.4, 3.8))
ax.semilogx(ratios, m_vals, "o-", label="MITC4 (this code)")
ax.semilogx(ratios, p_vals, "s--", label="Plain Q4 shear (locks)")
ax.axhline(1.0, color="k", ls=":", label="Kirchhoff thin-plate value")
ax.invert_xaxis()
ax.set_xlabel("Thickness ratio t/L (thinner to the right)")
ax.set_ylabel(r"$w_{center} / w_{Kirchhoff}$")
ax.set_title("Shear locking test, clamped plate, 16 x 16 mesh")
ax.set_ylim(0, 1.3); ax.legend(); ax.grid(alpha=0.3); fig.tight_layout()
fig.savefig(os.path.join(OUT, "C_shear_locking_study.png"), dpi=200); plt.close(fig)

with open(os.path.join(OUT, "verification_summary.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"\nSaved results to {OUT}")
