import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.ndimage import label
sys.path.insert(0, "/home/claude/partner_check")
from chassis_setup import SYMMETRIC_SETUP, RHO_CF
from topopt import SquareChassis
files = {80: "/home/claude/partner_check/results/symmetric_frame/solid_start_final_density.csv",
         160: "/home/claude/meshstudy/density_n160.csv"}
rows = {}
for n, f in files.items():
    ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
    rho = np.loadtxt(f, delimiter=",").ravel()
    solid = rho > 0.5
    g = solid.reshape(n, n); _, parts = label(g)
    U, _ = ch.solve(np.where(solid, 1.0, 1e-9))
    C = sum(w*(F@u) for w, F, u in zip(ch.weights, ch.F, U))
    out = (np.abs(ch.xc - ch.L/2) >= ch.support_size/2 + 0.005).any(axis=1)   # same 5 mm physical buffer
    pads = [max(u[::3][np.unique(ch.conn[p])].mean() for p in ch.pad_elems)*1e3 for u in U[:2]]
    vm = [ch.stress(u)[solid & out].max()/1e6 for u in U[:2]]
    elec = np.abs(U[0][::3][np.unique(ch.conn[ch.center_elems])]).max()*1e3
    rows[n] = dict(frac=solid.mean()*100, mass=solid.sum()*ch.area_e*ch.t*RHO_CF*1e3, C=C,
                   w1=pads[0], w2=pads[1], vm1=vm[0], vm2=vm[1], elec=elec, parts=parts,
                   sym=np.array_equal(g, g[:, ::-1]) and np.array_equal(g, g[::-1, :]), rho=rho, ch=ch)
    # filtered compliance of the raw design
    Uf, _ = ch.solve(1e-9 + rho**3*(1-1e-9))
    rows[n]["Cf"] = sum(w*(F@u) for w, F, u in zip(ch.weights, ch.F, Uf))
keys = [("frac","material kept (%)"),("mass","mass (g)"),("Cf","filtered compliance (N m)"),("C","thresholded compliance (N m)"),
        ("w1","largest pad deflection case 1 (mm)"),("w2","largest pad deflection cases 2-5 (mm)"),("elec","electronics deflection case 1 (mm)"),
        ("vm1","peak vM case 1 (MPa)"),("vm2","peak vM cases 2-5 (MPa)")]
print(f"{'metric':40s} {'80x80':>12s} {'160x160':>12s} {'change':>8s}")
for k, lab in keys:
    a, b = rows[80][k], rows[160][k]
    print(f"{lab:40s} {a:12.6g} {b:12.6g} {100*(b-a)/a:7.2f}%")
print("parts", rows[80]["parts"], rows[160]["parts"], "symmetric", rows[80]["sym"], rows[160]["sym"])
# shape difference: sample the 160 design onto the 80 grid (2x2 average)
r160 = rows[160]["rho"].reshape(160,160); r80c = r160.reshape(80,2,80,2).mean(axis=(1,3))
s80 = rows[80]["rho"].reshape(80,80) > 0.5; s160c = r80c > 0.5
print("elements that differ solid/void on the 80 grid:", (s80 != s160c).sum(), "of", (s80|s160c).sum(), "solid-in-either")
fig, axs = plt.subplots(1, 2, figsize=(8.6, 4.4))
for ax, n in zip(axs, [80, 160]):
    ch = rows[n]["ch"]; L = 200
    ax.imshow(1 - rows[n]["rho"].reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1, extent=[0, L, 0, L])
    sw, sh = ch.support_size*1e3
    ax.add_patch(Rectangle(((L-sw)/2, (L-sh)/2), sw, sh, fill=False, ec="deepskyblue", lw=1.5))
    ax.set_title(f"{n} × {n} mesh ({ch.h*1e3:.2f} mm elements)\nmass {rows[n]['mass']:.1f} g, pad deflection {rows[n]['w1']:.2f} mm", fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("Mesh check: same setup, same 7.5 mm filter radius, twice the resolution", fontsize=11)
fig.tight_layout(); fig.savefig("/home/claude/meshstudy/mesh_check.png", dpi=200)
