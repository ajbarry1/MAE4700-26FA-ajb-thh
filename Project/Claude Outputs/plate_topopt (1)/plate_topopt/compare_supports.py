"""Reanalyze the two solid-start frames with matched loads and compare their shapes."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import label

from chassis_setup import SETUP, RHO_CF
from topopt import SquareChassis


def measure(ch, density):
    solid = density > 0.5
    assert np.all(density[ch.passive] == 1)
    regions, _ = label(solid.reshape(ch.n, ch.n))
    hub = regions.ravel()[ch.center_elems[0]]
    assert hub != 0 and all(np.all(regions.ravel()[pad] == hub) for pad in ch.pad_elems)
    displacement, stiffness = ch.solve(np.where(solid, 1.0, 1e-9))
    electronics = np.unique(ch.conn[ch.center_elems])
    # Omit the fixture and a two-element buffer; flexible electronics material is eligible.
    outside = (np.abs(ch.xc - ch.L / 2) >= ch.support_size / 2 + 2 * ch.h).any(axis=1)
    mass = solid.sum() * ch.area_e * ch.t * RHO_CF * 1000
    compliance = sum(w * (f @ u) for w, f, u in zip(ch.weights, ch.F, displacement))
    for i, (f, u) in enumerate(zip(ch.F, displacement), 1):
        w_mm = u[::3] * 1000
        pad_w = max(w_mm[np.unique(ch.conn[pad])].mean() for pad in ch.pad_elems)
        reaction = stiffness @ u - f
        support_w = ch.fixed[ch.fixed % 3 == 0]
        np.testing.assert_allclose(reaction[support_w].sum(), -f[::3].sum(), rtol=1e-6)
        yield (i, mass, compliance, np.abs(w_mm[electronics]).max(), pad_w,
               ch.stress(u)[solid & outside].max() / 1e6)


def main():
    results = Path(__file__).resolve().parent / "results"
    filename = "solid_start_final_density.csv"
    old = np.loadtxt(results / "full_rectangle_clamp" / filename, delimiter=",").ravel()
    new = np.loadtxt(results / filename, delimiter=",").ravel()
    small = SquareChassis(**SETUP)
    full = SquareChassis(**dict(SETUP, support=SETUP["center"]))
    cases = [("full-clamp design", "100x35", full, old),
             ("full-clamp design", "10x10", small, old),
             ("small-clamp design", "10x10", small, new),
             ("solid starting plate", "10x10", small, np.ones(small.ne))]
    with (results / "support_comparison.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["design", "fixture_mm", "load_case", "mass_g", "weighted_C_Nm",
                         "max_electronics_w_mm", "largest_pad_mean_w_mm", "peak_vM_MPa"])
        for design, fixture, chassis, density in cases:
            for row in measure(chassis, density):
                writer.writerow([design, fixture, *row])

    fig, axes = plt.subplots(1, 2, figsize=(8, 4), constrained_layout=True)
    for ax, rho, ch, title in zip(axes, [old, new], [full, small],
                                   ["100 × 35 mm clamp", "10 × 10 mm clamp"]):
        size = ch.L * 1000
        ax.imshow(rho.reshape(ch.n, ch.n), cmap="gray_r", vmin=0, vmax=1,
                  origin="lower", extent=[0, size, 0, size], interpolation="nearest")
        sw, sh = ch.support_size * 1000
        ax.add_patch(plt.Rectangle(((size-sw)/2, (size-sh)/2), sw, sh,
                                   fill=False, edgecolor="deepskyblue", linewidth=1.8))
        ax.set_title(title)
        ax.set_axis_off()
    fig.suptitle("30% material target   ·   Blue outline shows the fixture")
    fig.savefig(results / "support_comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
