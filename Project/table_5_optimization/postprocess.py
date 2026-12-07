"""Postprocess the 80 x 80 and 160 x 160 fresh optimizations and rebuild Table 5 and Figure 5.

Usage:  python postprocess.py            (after run_optimization.py 80 and 160)

Reads   outputs/n80/, outputs/n160/   (density_filtered.csv, history.csv, run_info.json)
Writes  outputs/config_check.txt, outputs/table5_comparison.csv, outputs/fixed_geometry_check.csv,
        outputs/stress_location.txt, outputs/figure5_regenerated.png, outputs/peak_stress_location.png

Definitions used for every quantity are printed in config_check.txt and in README.md.
"""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.ndimage import label

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "code"))
from chassis_setup import SYMMETRIC_SETUP, RHO_CF
from topopt import SquareChassis

cfg = json.load(open(os.path.join(HERE, "config.json")))
OUT = os.path.join(HERE, "outputs")
EXCL = cfg["stress_exclusion_m"]          # physical buffer around the fixture for stress, both meshes
THR = cfg["threshold"]
lines = []
def log(s=""):
    print(s); lines.append(s)

# --------------------------------------------------------------------------------------
# 1. Configuration check: read the model the code actually builds and compare with the report
# --------------------------------------------------------------------------------------
def config_check(n):
    ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
    L = ch.L
    a = ch.area_e
    xc, yc = ch.xc[:, 0], ch.xc[:, 1]
    res = {}
    res["plate_mm"] = (ch.coords[:, 0].max()*1e3, ch.coords[:, 1].max()*1e3)
    res["thickness_mm"] = ch.t*1e3
    res["E_GPa"], res["nu"] = ch.E/1e9, ch.nu
    pad_sizes = []
    for p in ch.pad_elems:
        pad_sizes.append(((xc[p].max()-xc[p].min())*1e3 + ch.h*1e3, (yc[p].max()-yc[p].min())*1e3 + ch.h*1e3, p.size*a*1e6))
    res["pads_mm"] = pad_sizes
    pad_centers = [(xc[p].mean()*1e3, yc[p].mean()*1e3) for p in ch.pad_elems]
    res["pad_centers_mm"] = pad_centers
    c = ch.center_elems
    res["electronics_mm"] = ((xc[c].max()-xc[c].min())*1e3 + ch.h*1e3, (yc[c].max()-yc[c].min())*1e3 + ch.h*1e3,
                             xc[c].mean()*1e3, yc[c].mean()*1e3)
    fn = np.unique(ch.fixed // 3)
    fx, fy = ch.coords[fn, 0]*1e3, ch.coords[fn, 1]*1e3
    res["fixture_nodes"] = fn.size
    res["fixture_span_mm"] = (fx.min(), fx.max(), fy.min(), fy.max())
    dof_types = sorted(set((ch.fixed % 3).tolist()))
    res["fixture_dofs"] = ["w", "theta_x", "theta_y"][0:len(dof_types)] if dof_types == [0, 1, 2] else dof_types
    res["passive_frac"] = ch.passive.mean()
    g = ch.passive.reshape(n, n)
    res["passive_mirror_symmetric"] = bool(np.array_equal(g, g[:, ::-1]) and np.array_equal(g, g[::-1, :]))
    # thrust per pad per case: sum of the transverse (w) nodal forces on each pad's nodes
    pad_nodes = [np.unique(ch.conn[p]) for p in ch.pad_elems]
    owner = -np.ones(ch.coords.shape[0], int)
    for i, pn in enumerate(pad_nodes):
        owner[pn] = i
    thr = []
    for F in ch.F:
        fw = F[0::3]
        thr.append([float(round(fw[owner == i].sum(), 9)) for i in range(4)])
    res["thrust_by_pad_N"] = thr
    res["weights"] = ch.weights.tolist()
    return ch, res

log("CONFIGURATION CHECK (values read from the model the code builds)")
log("=" * 78)
for n in (80, 160):
    ch, r = config_check(n)
    log(f"\nMesh {n} x {n}: element size {ch.h*1e3:.3f} mm, {ch.ne} elements, {ch.ndof} DOFs")
    log(f"  plate {r['plate_mm'][0]:.1f} x {r['plate_mm'][1]:.1f} mm, t = {r['thickness_mm']:.1f} mm, E = {r['E_GPa']:.0f} GPa, nu = {r['nu']:.2f}, density {RHO_CF:.0f} kg/m^3")
    for i, (s, cpos) in enumerate(zip(r["pads_mm"], r["pad_centers_mm"]), 1):
        log(f"  motor pad {i}: {s[0]:.1f} x {s[1]:.1f} mm ({s[2]:.0f} mm^2), centroid ({cpos[0]:.1f}, {cpos[1]:.1f}) mm")
    e = r["electronics_mm"]
    log(f"  electronics rectangle: {e[0]:.1f} x {e[1]:.1f} mm, centered at ({e[2]:.1f}, {e[3]:.1f}) mm")
    s = r["fixture_span_mm"]
    log(f"  fixture: {r['fixture_nodes']} nodes spanning x {s[0]:.2f}-{s[1]:.2f} mm, y {s[2]:.2f}-{s[3]:.2f} mm; restrained DOFs {r['fixture_dofs']}")
    log(f"  protected (passive) fraction {r['passive_frac']:.4f}; passive regions mirror-symmetric: {r['passive_mirror_symmetric']}")
    for k, (t, w) in enumerate(zip(r["thrust_by_pad_N"], r["weights"]), 1):
        log(f"  load case {k}: pad thrusts {t} N, weight {w}")

# --------------------------------------------------------------------------------------
# 2. Results for each mesh
# --------------------------------------------------------------------------------------
def load_run(n):
    d = os.path.join(OUT, f"n{n}")
    rho = np.loadtxt(os.path.join(d, "density_filtered.csv"), delimiter=",").ravel()
    hist = np.loadtxt(os.path.join(d, "history.csv"), delimiter=",", skiprows=1)
    info = json.load(open(os.path.join(d, "run_info.json")))
    return rho, hist, info

def pad_means(ch, u):
    """Mean transverse deflection of each pad = arithmetic mean of w over every node that
    belongs to that pad's elements (each node counted once). Returns mm."""
    return np.array([u[0::3][np.unique(ch.conn[p])].mean() for p in ch.pad_elems]) * 1e3

def outside_fixture_zone(ch, excl):
    """Element centers outside the fixture square grown by `excl` on every side."""
    half = ch.support_size / 2 + excl
    return (np.abs(ch.xc - ch.L/2) >= half - 1e-12).any(axis=1)

def analyze(n, rho, hist, info):
    ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
    out = {"ch": ch, "rho": rho}
    solid = rho > THR
    out["mask"] = solid
    # stopping iteration from the history: first iteration with change < tol at the final target
    target_reached = np.maximum(cfg["volfrac"], 1.0 - cfg["shrink"] * hist[:, 0]) == cfg["volfrac"]  # same test as topopt.optimize
    stop = hist[(hist[:, 3] < cfg["tol"]) & target_reached]
    out["stop_iter"] = int(stop[0, 0]) if stop.size else None
    out["stop_change"] = float(stop[0, 3]) if stop.size else None
    out["iterations_recorded"] = int(hist[-1, 0])
    out["frac"] = solid.mean() * 100
    out["mass_g"] = solid.sum() * ch.area_e * ch.t * RHO_CF * 1e3
    _, parts = label(solid.reshape(n, n))
    g = solid.reshape(n, n)
    out["parts"] = parts
    out["symmetric"] = bool(np.array_equal(g, g[:, ::-1]) and np.array_equal(g, g[::-1, :]))
    # compliance of the filtered (gray) design, SIMP p = 3, exactly as inside the optimizer
    Ug, _ = ch.solve(cfg["Emin_ratio"] + rho**cfg["penal"] * (1 - cfg["Emin_ratio"]))
    out["C_filtered"] = float(sum(w * F @ u for w, F, u in zip(ch.weights, ch.F, Ug)))
    # binary reanalysis: solid = 1, void = Emin
    U, _ = ch.solve(np.where(solid, 1.0, cfg["Emin_ratio"]))
    out["U"] = U
    out["C_binary"] = float(sum(w * F @ u for w, F, u in zip(ch.weights, ch.F, U)))
    pm = [pad_means(ch, u) for u in U]
    out["pad_means"] = pm
    out["w_case1"] = pm[0].max()
    out["w_maneuver"] = max(p.max() for p in pm[1:])
    out["w_maneuver_case"] = 2 + int(np.argmax([p.max() for p in pm[1:]]))
    zone = outside_fixture_zone(ch, EXCL)
    pop = solid & zone
    out["stress_pop"] = int(pop.sum())
    for k in (0, 1):
        vm = ch.stress(U[k]) / 1e6
        i = np.flatnonzero(pop)[np.argmax(vm[pop])]
        out[f"vm_peak_{k+1}"] = float(vm[i])
        out[f"vm_peak_{k+1}_xy"] = (ch.xc[i] * 1e3).tolist()
        out[f"vm_p99_{k+1}"] = float(np.percentile(vm[pop], 99))
        out[f"vm_{k+1}"] = vm
    return out

runs = {}
for n in (80, 160):
    rho, hist, info = load_run(n)
    runs[n] = analyze(n, rho, hist, info)
    runs[n]["info"] = info

# --------------------------------------------------------------------------------------
# 3. Comparison with the numbers reported in Table 5 and the text
# --------------------------------------------------------------------------------------
reported = [  # quantity, key, 80 x 80, 160 x 160, unit
    ("Iteration at stopping criterion", "stop_iter", 97, 328, ""),
    ("Material kept after thresholding", "frac", 28.9, 29.0, "%"),
    ("Mass after thresholding", "mass_g", 55.6, 55.8, "g"),
    ("Weighted compliance before thresholding", "C_filtered", 0.04728, 0.04736, "N m"),
    ("Weighted compliance after binary reanalysis", "C_binary", 0.03944, 0.03876, "N m"),
    ("Largest mean pad deflection, equal thrust", "w_case1", 1.370, 1.346, "mm"),
    ("Largest mean pad deflection, worst maneuver", "w_maneuver", 1.395, 1.372, "mm"),
    ("Peak surface von Mises, equal thrust", "vm_peak_1", 33.3, 35.7, "MPa"),
    ("99th-percentile surface von Mises, equal thrust", "vm_p99_1", 26.3, 26.0, "MPa"),
]
log("\n\nTABLE 5 CHECK (reproduced values are unrounded; changes use unrounded values)")
log("=" * 78)
rows = []
for name, key, r80, r160, unit in reported:
    v80, v160 = runs[80][key], runs[160][key]
    ch_rep = (r160 - r80) / r80 * 100
    ch_rep_str = "" if key == "stop_iter" else f"{ch_rep:+.2f}"
    ch_new = (v160 - v80) / v80 * 100
    rows.append(dict(quantity=name, unit=unit,
                     reported_80=r80, reproduced_80=v80, diff_80=v80 - r80,
                     reported_160=r160, reproduced_160=v160, diff_160=v160 - r160,
                     reported_change_pct=("" if key == "stop_iter" else round(ch_rep, 4)),
                     reproduced_change_pct=("" if key == "stop_iter" else round(ch_new, 4))))
    log(f"{name} [{unit}]")
    log(f"   80x80 : reported {r80}, reproduced {v80:.6g}, diff {v80 - r80:+.3g}")
    log(f"  160x160: reported {r160}, reproduced {v160:.6g}, diff {v160 - r160:+.3g}")
    if key != "stop_iter":
        log(f"  change 80 -> 160: reproduced {ch_new:+.2f}%  (from rounded reported values: {ch_rep_str}%)")

import csv
with open(os.path.join(OUT, "table5_comparison.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

for n in (80, 160):
    r = runs[n]
    log(f"\n{n}x{n}: binary frame connected parts = {r['parts']}, mirror-symmetric = {r['symmetric']}, "
        f"stress population = {r['stress_pop']} solid elements outside the {EXCL*1e3:.0f} mm fixture buffer; "
        f"worst maneuver is case {r['w_maneuver_case']} (cases 2-5 are mirror images)")
    log(f"   pad means case 1 [mm]: {np.round(r['pad_means'][0], 4).tolist()}")
    log(f"   pad means case 2 [mm]: {np.round(r['pad_means'][1], 4).tolist()}")
    log(f"   stopping: first iteration with change < {cfg['tol']} at V* = {cfg['volfrac']}: {r['stop_iter']} "
        f"(change {r['stop_change']:.5f}); history ends at iteration {r['iterations_recorded']}; "
        f"optimizer final C (run_info) {r['info']['final_weighted_compliance_Nm']:.10e}, recomputed {r['C_filtered']:.10e}")

# --------------------------------------------------------------------------------------
# 4. Where is the peak stress?
# --------------------------------------------------------------------------------------
log("\n\nPEAK STRESS LOCATION (equal thrust, case 1)")
log("=" * 78)
for n in (80, 160):
    r = runs[n]; ch = r["ch"]
    x, y = r["vm_peak_1_xy"]
    ew, eh = ch.center_width*1e3, ch.center_height*1e3
    inside_rect = abs(x - 100) < ew/2 and abs(y - 100) < eh/2
    d_rect_edge = min(ew/2 - abs(x - 100), eh/2 - abs(y - 100)) if inside_rect else None
    d_fix = max(abs(x - 100) - ch.support_size[0]*1e3/2, abs(y - 100) - ch.support_size[1]*1e3/2)
    # is the nearest rectangle edge an arm junction? look just outside the long edge below/above it
    ycheck = 100 - eh/2 - ch.h*1e3/2 if y < 100 else 100 + eh/2 + ch.h*1e3/2
    j = np.argmin(np.hypot(ch.xc[:, 0]*1e3 - x, ch.xc[:, 1]*1e3 - ycheck))
    log(f"{n}x{n}: peak {r['vm_peak_1']:.2f} MPa at element center ({x:.2f}, {y:.2f}) mm "
        f"(4 mirror copies). Inside electronics rectangle: {inside_rect}"
        + (f", {d_rect_edge:.2f} mm from its nearest edge" if inside_rect else "")
        + f"; {d_fix:.2f} mm outside the fixture edge. Element just across the long edge "
        f"({ch.xc[j,0]*1e3:.2f}, {ch.xc[j,1]*1e3:.2f}) mm has filtered density {r['rho'][j]:.3f}.")

# --------------------------------------------------------------------------------------
# 5. Fixed-geometry refinement (the repo's separate study): subdivide the 80 x 80 binary
#    frame 2 x 2 onto the 160 x 160 mesh and solve again, with no re-optimization
# --------------------------------------------------------------------------------------
log("\n\nFIXED-GEOMETRY REFINEMENT CHECK (80x80 binary frame subdivided onto 160x160, not re-optimized)")
log("=" * 78)
m80 = runs[80]["mask"].reshape(80, 80)
m160 = np.kron(m80, np.ones((2, 2), int)).astype(bool).ravel()
chf = SquareChassis(**dict(SYMMETRIC_SETUP, n=160))
Uf, _ = chf.solve(np.where(m160, 1.0, cfg["Emin_ratio"]))
Cf = sum(w * F @ u for w, F, u in zip(chf.weights, chf.F, Uf))
pm1 = pad_means(chf, Uf[0]).max()
pmm = max(pad_means(chf, u).max() for u in Uf[1:])
pop = m160 & outside_fixture_zone(chf, EXCL)
vm1 = chf.stress(Uf[0]) / 1e6
fg = dict(mass_g=m160.sum()*chf.area_e*chf.t*RHO_CF*1e3, C_binary=Cf, w_case1=pm1, w_maneuver=pmm,
          vm_peak_1=float(vm1[pop].max()), vm_p99_1=float(np.percentile(vm1[pop], 99)))
claimed = dict(mass_g=55.56, C_binary=0.040233, w_case1=1.397, vm_peak_1=38.59)
with open(os.path.join(OUT, "fixed_geometry_check.csv"), "w", newline="") as f:
    wr = csv.writer(f); wr.writerow(["quantity", "repo_claimed", "recomputed_here"])
    for k, v in fg.items():
        wr.writerow([k, claimed.get(k, ""), v])
        log(f"  {k:12s} recomputed {v:.6g}" + (f"   (repo claims {claimed[k]})" if k in claimed else ""))
log(f"  stress here uses the same {EXCL*1e3:.0f} mm physical exclusion as Table 5; the repo study's exclusion rule is not known to this audit")

log("\n\nSENSITIVITY OF THE PEAK STRESS TO THE EXCLUSION RULE (equal thrust, fresh optimizations)")
log("=" * 78)
for n in (80, 160):
    r = runs[n]; ch = r["ch"]
    for ex in (0.0025, 0.005, 0.0075):
        pop = r["mask"] & outside_fixture_zone(ch, ex)
        log(f"  {n}x{n}: exclusion {ex*1e3:.1f} mm ({ex/ch.h:.0f} elements): peak {r['vm_1'][pop].max():.2f} MPa, "
            f"99th percentile {np.percentile(r['vm_1'][pop], 99):.2f} MPa")

open(os.path.join(OUT, "audit_report.txt"), "w").write("\n".join(lines) + "\n")

# --------------------------------------------------------------------------------------
# 6. Figures
# --------------------------------------------------------------------------------------
L = 200.0
fig, axs = plt.subplots(2, 2, figsize=(8.6, 8.8))
for col, n in enumerate((80, 160)):
    r = runs[n]; ch = r["ch"]
    sw = ch.support_size[0]*1e3
    for row, (img, title) in enumerate([(r["rho"], "filtered density"), (r["mask"].astype(float), f"binary mask (density > {THR})")]):
        ax = axs[row, col]
        ax.imshow(1 - img.reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1, extent=[0, L, 0, L])
        ax.add_patch(Rectangle(((L-sw)/2, (L-sw)/2), sw, sw, fill=False, ec="deepskyblue", lw=1.5))
        ax.set_xticks([]); ax.set_yticks([])
        if row == 0:
            ax.set_title(f"{n} x {n} mesh ({ch.h*1e3:.2f} mm elements)\n{title}", fontsize=10)
        else:
            ax.set_title(f"{title}: mass {r['mass_g']:.2f} g,\nlargest pad deflection {r['w_case1']:.3f} mm (equal thrust)", fontsize=10)
fig.suptitle("Fresh optimizations, same setup, filter radius 7.5 mm on both meshes\n"
             "Top: filtered densities. Bottom: binary masks; mass and deflection labels come from the binary reanalysis.",
             fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "figure5_regenerated.png"), dpi=200)

fig, axs = plt.subplots(1, 2, figsize=(10, 4.6))
for ax, n in zip(axs, (80, 160)):
    r = runs[n]; ch = r["ch"]
    vm = np.where(r["mask"], r["vm_1"], np.nan).reshape(n, n)
    im = ax.imshow(vm, origin="lower", extent=[0, L, 0, L], cmap="inferno", vmax=r["vm_peak_1"])
    sw = ch.support_size[0]*1e3; zw = sw + 2*EXCL*1e3
    ax.add_patch(Rectangle(((L-sw)/2, (L-sw)/2), sw, sw, fill=False, ec="deepskyblue", lw=1.2))
    ax.add_patch(Rectangle(((L-zw)/2, (L-zw)/2), zw, zw, fill=False, ec="deepskyblue", lw=0.8, ls="--"))
    ax.add_patch(Rectangle((50, 82.5), 100, 35, fill=False, ec="lime", lw=0.8))
    x, y = r["vm_peak_1_xy"]
    for sx in (x, L - x):
        for sy in (y, L - y):
            ax.plot(sx, sy, "o", mfc="none", mec="cyan", ms=10, mew=1.5)
    ax.set_xlim(35, 165); ax.set_ylim(55, 145)
    ax.set_title(f"{n} x {n}: equal-thrust von Mises, peak {r['vm_peak_1']:.1f} MPa (circles)", fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.04, label="MPa")
fig.suptitle("Peak stress location. Green: electronics rectangle. Blue: fixture and 5 mm exclusion zone.", fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "peak_stress_location.png"), dpi=170)
print("\nWrote outputs/audit_report.txt, table5_comparison.csv, fixed_geometry_check.csv, figure5_regenerated.png, peak_stress_location.png")
