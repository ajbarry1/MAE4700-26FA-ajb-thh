"""Run the prescribed beam meshes and the thin-beam comparison."""
from pathlib import Path
import sys

import numpy as np

from BoxGrid_2D import box_grid_2d
from average_tip_displacement import average_tip_displacement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "1"))
from elasticity import solve


def beam(height, count, nx, ny):
    nodes, elements, edges = box_grid_2d(0, 1, 0, height, count, nx, ny)
    right = edges["nodes"][1]
    traction = [[i, j, 0, -50000 / height] for i, j in zip(right, right[1:])]
    boundary = [[0, 0] if x == 0 else [None, None] for x, y in nodes]
    u, reactions, _, _ = solve(nodes, elements, [[200e9, 0.35]] * len(elements),
                               "plane_stress", np.zeros_like(nodes), traction, boundary)
    np.testing.assert_allclose(reactions.sum(axis=0), [0, 50000], atol=0.1)
    tip = average_tip_displacement(nodes, u)
    benchmark = -50000 / (3 * 200e9 * height**3 / 12)
    return tip, 100 * abs(tip / benchmark - 1)


if __name__ == "__main__":
    print("height_m,element,nx,ny,dof,tip_m,error_pct")
    for height in (0.1, 0.01):
        for count, kind in [(3, "T3"), (4, "Q4")]:
            for nx, ny in [(9, 15), (19, 7), (39, 3), (79, 1)]:
                tip, error = beam(height, count, nx, ny)
                print(f"{height},{kind},{nx},{ny},{2*(nx+1)*(ny+1)},{tip:.10g},{error:.6f}")

