"""
run_chassis.py  -  Runs the square-chassis topology optimization and the comparisons.
Report link: Section 3 (setup) and Section 4 (results).

Run:   python run_chassis.py
Output: results/chassis_summary.txt and results/chassis_*.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from topopt import SquareChassis, optimize, finite_difference_check, x_plate_mask

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
lines = []


def log(s=""):
    print(s)
    lines.append(s)


# ---------------------------------------------------------------------------
# Setup (Section 3.1 and 3.2). Change values here; keep ANSYS models identical.
# ---------------------------------------------------------------------------
from chassis_setup import SETUP, RHO_CF
VOLFRACS = [0.3, 0.4, 0.5]

ch = SquareChassis(**SETUP)
n, L, t = ch.n, ch.L, ch.t
log("=" * 70)
log("SQUARE CHASSIS SETUP")
log("=" * 70)
log(f"Plate {L*1e3:.0f} x {L*1e3:.0f} mm, t = {t*1e3:.1f} mm, E = {ch.E/1e9:.0f} GPa, nu = {ch.nu}")
log(f"Mesh {n} x {n} MITC4 elements (element size {ch.h*1e3:.2f} mm), {ch.ndof} DOFs")
log(f"Motor pads {ch.pad*1e3:.0f} mm squares at the corners; center {ch.center_width*1e3:.0f} x {ch.center_height*1e3:.0f} mm rectangle protected; clamp {ch.support_size[0]*1e3:.0f} x {ch.support_size[1]*1e3:.0f} mm")
log(f"Fixed solid regions = {100*ch.passive.mean():.1f}% of the plate")
log(f"Load case 1 thrusts [N]: {SETUP['thrusts'][0]}; case 2: {SETUP['thrusts'][1]}; weights {SETUP['weights']}")
log(f"Total load: case 1 = {ch.F[0].sum():.2f} N, case 2 = {ch.F[1].sum():.2f} N")

# ---------------------------------------------------------------------------
# Sensitivity check (finite differences)
# ---------------------------------------------------------------------------
log("\nSENSITIVITY CHECK (analytical vs central finite difference, 16 x 16 mesh)")
log(f"{'element':>8} {'analytical':>14} {'finite diff':>14} {'rel. error':>11}")
for e, a, f, r in finite_difference_check():
    log(f"{e:>8} {a:14.6e} {f:14.6e} {r:11.1e}")


def evaluate(density, label):
    """Analyze a fixed design. Returns compliance, pad deflections and peak stress."""
    rho = density.copy()
    rho[ch.passive] = 1.0
    factors = 1e-9 + rho**3 * (1 - 1e-9)
    U, _ = ch.solve(factors)
    C = sum(w * F @ u for w, F, u in zip(ch.weights, ch.F, U))
    pad_w = [max(np.mean(u[3 * np.unique(ch.conn[pe])]) for pe in ch.pad_elems) for u in U]
    # peak stress in solid elements away from the clamped center region
    solid = rho > 0.5
    near_center = (np.abs(ch.xc[:, 0] - L/2) < ch.support_size[0]/2 + 2*ch.h) & \
                  (np.abs(ch.xc[:, 1] - L/2) < ch.support_size[1]/2 + 2*ch.h)
    vm = [ch.stress(u) for u in U]
    vm_max = [v[solid & ~near_center].max() for v in vm]
    frac = rho.mean()
    mass = frac * L * L * t * RHO_CF
    return dict(label=label, C=C, pad_w=pad_w, vm_max=vm_max, frac=frac, mass=mass, U=U, vm=vm, rho=rho)


def plot_density(rho, title, fname):
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    ax.imshow(1 - rho.reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1,
              extent=[0, L*1e3, 0, L*1e3])
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, fname), dpi=200); plt.close(fig)


# ---------------------------------------------------------------------------
# Optimization runs
# ---------------------------------------------------------------------------
results = {}
for vf in VOLFRACS:
    log(f"\nOPTIMIZING: volume fraction {vf}")
    res = optimize(ch, volfrac=vf, max_iter=1000 if vf == 0.5 else 300)
    results[vf] = res
    h = res["history"]
    status = "converged (max change < 0.01)" if h[-1, 3] < 0.01 else "stopped at the iteration limit"
    log(f"  {status} after {res['iterations']} iterations, final C = {res['C']:.4e} N*m, "
        f"volume = {h[-1, 2]:.4f}, gray elements (0.1 < rho < 0.9) = "
        f"{100*np.mean((res['rho'] > 0.1) & (res['rho'] < 0.9)):.1f}%")
    plot_density(res["rho"], f"Optimized layout, {int(vf*100)}% material", f"chassis_topology_vf{int(vf*100)}.png")

# convergence history plot
fig, ax = plt.subplots(figsize=(5.4, 3.6))
for vf, res in results.items():
    h = res["history"]
    ax.semilogy(h[:, 0], h[:, 1], label=f"{int(vf*100)}% material")
ax.set_xlabel("Iteration"); ax.set_ylabel("Weighted compliance C [N·m]")
ax.set_title("Optimization convergence"); ax.legend(); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "chassis_convergence.png"), dpi=200); plt.close(fig)

# ---------------------------------------------------------------------------
# Comparison at 30% material: optimized (solid/empty) vs X-plate vs full plate
# ---------------------------------------------------------------------------
vf = 0.3
opt_bw = (results[vf]["rho"] > 0.5).astype(float)          # solid/empty version for a fair comparison
xmask, arm_w = x_plate_mask(ch, opt_bw.mean())
full = np.ones(ch.ne)

designs = [evaluate(opt_bw, "Optimized (Python)"),
           evaluate(xmask, f"X-plate baseline (arm width {arm_w*1e3:.1f} mm)"),
           evaluate(full, "Full solid plate")]
plot_density(xmask, "Baseline X-plate, same material", "chassis_baseline_xplate.png")

log("\n" + "=" * 70)
log(f"COMPARISON (designs thresholded to solid/empty, case weights {SETUP['weights']})")
log(f"Mass assumes carbon fiber density {RHO_CF:.0f} kg/m^3")
log("=" * 70)
log(f"{'design':<42} {'material':>8} {'mass [g]':>9} {'C [N*m]':>10} "
    f"{'max pad w [mm] c1/c2':>22} {'peak vM [MPa] c1/c2':>21}")
for d in designs:
    log(f"{d['label']:<42} {100*d['frac']:7.1f}% {1e3*d['mass']:9.1f} {d['C']:10.4e} "
        f"{d['pad_w'][0]*1e3:10.3f} / {d['pad_w'][1]*1e3:<8.3f} "
        f"{d['vm_max'][0]/1e6:9.1f} / {d['vm_max'][1]/1e6:<8.1f}")
gain = designs[1]["C"] / designs[0]["C"]
log(f"\nAt the same mass, the optimized layout is {gain:.2f}x stiffer than the X-plate "
    f"(compliance ratio).")
log(f"Max pad deflection / thickness (optimized, case 1) = {designs[0]['pad_w'][0]/t:.2f} "
    "(should be well below 1 for small-deflection theory)")
log("Peak stresses exclude elements within 2 elements of the clamped center (support singularity).")

# deflection and stress maps of the optimized design, load case 1
d = designs[0]
w_el = d["U"][0][3 * ch.conn].mean(axis=1) * 1e3           # element-average deflection [mm]
W = np.where(d["rho"] > 0.5, w_el, np.nan).reshape(n, n)
fig, axs = plt.subplots(1, 2, figsize=(9.2, 4.0))
cs = axs[0].imshow(W, origin="lower", extent=[0, L*1e3, 0, L*1e3], cmap="viridis")
fig.colorbar(cs, ax=axs[0], label="w [mm]")
axs[0].set_title("Deflection, load case 1", fontsize=10)
vm = np.where(d["rho"] > 0.5, d["vm"][0] / 1e6, np.nan).reshape(n, n)
im = axs[1].imshow(vm, origin="lower", extent=[0, L*1e3, 0, L*1e3], cmap="inferno")
fig.colorbar(im, ax=axs[1], label="von Mises [MPa]")
axs[1].set_title("Surface von Mises stress, load case 1", fontsize=10)
for ax in axs:
    ax.set_aspect("equal"); ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "chassis_deflection_stress.png"), dpi=200); plt.close(fig)

# side-by-side figure: baseline and the three optimized layouts
fig, axs = plt.subplots(1, 4, figsize=(12, 3.4))
panels = [(xmask, "Baseline X-plate")] + [(results[v]["rho"], f"Optimized, {int(v*100)}% material") for v in VOLFRACS]
for ax, (rho, title) in zip(axs, panels):
    ax.imshow(1 - rho.reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1, extent=[0, L*1e3, 0, L*1e3])
    ax.set_title(title, fontsize=10); ax.set_xticks([0, 100, 200]); ax.set_yticks([0, 100, 200])
fig.tight_layout(); fig.savefig(os.path.join(OUT, "chassis_all_layouts.png"), dpi=200); plt.close(fig)

# save the optimized density fields for CAD/ANSYS reconstruction
for v in VOLFRACS:
    np.savetxt(os.path.join(OUT, f"optimized_density_vf{int(v*100)}.csv"), results[v]["rho"].reshape(n, n),
               delimiter=",", fmt="%.4f",
               header=f"{n}x{n} element densities, row 0 = bottom (y=0), column 0 = left (x=0), "
                      f"element size {ch.h*1e3:.3f} mm")

with open(os.path.join(OUT, "chassis_summary.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"\nSaved results to {OUT}")
