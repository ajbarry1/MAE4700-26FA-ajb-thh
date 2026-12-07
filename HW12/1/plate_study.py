"""Uniform quarter-plate refinement, equilibrium checks and centroid stress maps."""
from pathlib import Path
import sys

import numpy as np
from elasticity import solve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2"))
from BoxGrid_2D import box_grid_2d


def plate_inputs(nx, ny):
    nodes, elems, edges = box_grid_2d(0, 0.15, 0, 0.5, 4, nx, ny)
    top = edges["nodes"][2]
    tractions = [[i, j, 0, 50e6] for i, j in zip(top, top[1:])]
    bc = [[0 if x == 0 else None, 0 if y == 0 and x >= 0.05 - 1e-12 else None]
          for x, y in nodes]
    return (nodes, elems, [[200e9, 0.35]] * len(elems), "plane_stress",
            [[0, 0]] * len(nodes), tractions, bc)


def plot_stress(nodes, elements, stress, folder):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    polygons = np.asarray(nodes)[elements]
    fig, axes = plt.subplots(1, 4, figsize=(9, 5.3), layout="constrained")
    for axis, values, label in zip(axes, stress.T / 1e6,
                                   ["σxx", "σyy", "τxy", "von Mises"]):
        field = PolyCollection(polygons, array=values, cmap="viridis", edgecolors="face",
                               linewidths=0.08)
        axis.add_collection(field)
        axis.autoscale_view()
        axis.set(xlim=(0, 0.15), ylim=(0, 0.5), aspect="equal", xlabel="x (m)", title=label)
        axis.plot([0, 0.05], [0, 0], color="crimson", linewidth=2, clip_on=False)
        fig.colorbar(field, ax=axis, orientation="horizontal", label="MPa", shrink=0.94)
    axes[0].set_ylabel("y (m)")
    fig.savefig(folder / "plate_stresses.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    print("nx,ny,h_mm,energy_J_per_m,max_vm_MPa")
    for nx in [6, 12, 24, 48, 96]:
        ny = nx * 10 // 3
        data = plate_inputs(nx, ny)
        _, reaction, stress, energy = solve(*data)
        np.testing.assert_allclose(reaction.sum(axis=0), [0, -7.5e6], atol=0.1)
        print(f"{nx},{ny},{150/nx:.5f},{energy:.8f},{stress[:, 3].max()/1e6:.5f}")
    plot_stress(data[0], data[1], stress, Path(__file__).resolve().parent)

