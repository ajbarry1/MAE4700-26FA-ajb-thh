"""
make_evolution.py  -  Shows the optimizer carving a solid square down to the final layout.
Starts from a completely solid plate (motor pads and center always kept) and lowers the
material target 2% per iteration until it reaches 30%, then keeps optimizing until converged.

Run:   python make_evolution.py
Output: results/symmetric_frame/ contains the snapshots, GIF and final density grid.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from chassis_setup import SYMMETRIC_SETUP
from topopt import SquareChassis, optimize

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "symmetric_frame")
os.makedirs(OUT, exist_ok=True)
VOLFRAC = 0.3

ch = SquareChassis(**SYMMETRIC_SETUP)
n, L = ch.n, ch.L * 1e3
res = optimize(ch, volfrac=VOLFRAC, start_full=True, shrink=0.02, max_iter=1000,
               keep_snapshots=True, verbose=True, mirror_symmetry=True)
snaps = res["snapshots"]
assert all(np.all(rho[ch.passive] == 1.0) for _, rho, _ in snaps)
np.savetxt(os.path.join(OUT, "solid_start_final_density.csv"), res["rho"].reshape(n, n),
           delimiter=",", header="Final solid-start physical densities; row 0 at y=0")
print(f"Finished after {res['iterations']} iterations, max change = {res['history'][-1,3]:.4f}, final compliance C = {res['C']:.4e} N*m")


from matplotlib.patches import Rectangle
P = ch.pad * 1e3
W, H = ch.center_width * 1e3, ch.center_height * 1e3


def draw(ax, rho, it, frac):
    ax.imshow(1 - rho.reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1,
              extent=[0, L, 0, L])
    # outline the regions that are always kept (motor pads and clamped center)
    for x0, y0, width, height in [(0, 0, P, P), (L-P, 0, P, P), (0, L-P, P, P),
                                  (L-P, L-P, P, P), ((L-W)/2, (L-H)/2, W, H)]:
        ax.add_patch(Rectangle((x0, y0), width, height, fill=False, edgecolor="tab:orange", lw=1.5))
    sw, sh = ch.support_size * 1e3
    ax.add_patch(Rectangle(((L-sw)/2, (L-sh)/2), sw, sh, fill=False, edgecolor="deepskyblue", lw=1.5))
    ax.plot(L/2, L/2, marker="+", color="deepskyblue", markersize=5)
    ax.set_title(f"Iteration {it}: {100 * frac:.0f}% material", fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])


# Report figure: six snapshots at decreasing material
targets = [1.0, 0.85, 0.70, 0.55, 0.40]
picks = [min(snaps, key=lambda s: abs(s[2] - f)) for f in targets] + [snaps[-1]]
fig, axs = plt.subplots(2, 3, figsize=(9, 6.3))
for ax, (it, rho, frac) in zip(axs.ravel(), picks):
    draw(ax, rho, it, frac)
axs[1, 2].set_title(f"Final (iteration {snaps[-1][0]}): {100 * snaps[-1][2]:.0f}% material", fontsize=10)
fig.suptitle("Optimizer removing material from a solid plate\n"
             "Orange: protected material    Blue: clamped fixture", fontsize=11)
fig.tight_layout(h_pad=2.0)
fig.savefig(os.path.join(OUT, "evolution_snapshots.png"), dpi=200)
plt.close(fig)

# Slide animation
# Sample long runs at their actual iteration numbers to bound GIF memory.
stride = max(1, int(np.ceil(len(snaps) / 200)))
frames = snaps[:-1:stride] + [snaps[-1]] * 16
fig, ax = plt.subplots(figsize=(4.4, 4.6))
def update(k):
    ax.clear()
    it, rho, frac = frames[k]
    draw(ax, rho, it, frac)
    return []
anim = FuncAnimation(fig, update, frames=len(frames), blit=False)
anim.save(os.path.join(OUT, "evolution.gif"), writer=PillowWriter(fps=8))
plt.close(fig)
print(f"Saved symmetric-frame snapshots, GIF and final density grid to {OUT}")
