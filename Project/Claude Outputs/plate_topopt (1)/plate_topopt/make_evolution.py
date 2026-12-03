"""
make_evolution.py  -  Shows the optimizer carving a solid square down to the final layout.
Starts from a completely solid plate (motor pads and center always kept) and lowers the
material target 2% per iteration until it reaches 30%, then keeps optimizing until converged.

Run:   python make_evolution.py
Output: results/evolution_snapshots.png (for the report) and results/evolution.gif (for slides)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from chassis_setup import SETUP           # same chassis as the main study
from topopt import SquareChassis, optimize

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
VOLFRAC = 0.3

ch = SquareChassis(**SETUP)
n, L = ch.n, ch.L * 1e3
res = optimize(ch, volfrac=VOLFRAC, start_full=True, shrink=0.02, max_iter=300,
               keep_snapshots=True, verbose=False)
snaps = res["snapshots"]
print(f"Finished after {res['iterations']} iterations, final compliance C = {res['C']:.4e} N*m")


from matplotlib.patches import Rectangle
P, Cc = ch.pad * 1e3, ch.center * 1e3


def draw(ax, rho, it, frac):
    ax.imshow(1 - rho.reshape(n, n), cmap="gray", origin="lower", vmin=0, vmax=1,
              extent=[0, L, 0, L])
    # outline the regions that are always kept (motor pads and clamped center)
    for x0, y0, s in [(0, 0, P), (L - P, 0, P), (0, L - P, P), (L - P, L - P, P),
                      (L / 2 - Cc / 2, L / 2 - Cc / 2, Cc)]:
        ax.add_patch(Rectangle((x0, y0), s, s, fill=False, edgecolor="tab:orange", lw=1.5))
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
             "(orange outlines: motor pads and clamped center, always kept)", fontsize=11)
fig.tight_layout(h_pad=2.0)
fig.savefig(os.path.join(OUT, "evolution_snapshots.png"), dpi=200)
plt.close(fig)

# Slide animation
frames = snaps + [snaps[-1]] * 15                     # hold the final frame
fig, ax = plt.subplots(figsize=(4.4, 4.6))
def update(k):
    ax.clear()
    it, rho, frac = frames[k]
    draw(ax, rho, it, frac)
    return []
anim = FuncAnimation(fig, update, frames=len(frames), blit=False)
anim.save(os.path.join(OUT, "evolution.gif"), writer=PillowWriter(fps=8))
plt.close(fig)
print("Saved results/evolution_snapshots.png and results/evolution.gif")
