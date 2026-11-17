import ast
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.tri import Triangulation


def shape_data(coords, xi, eta):
    if len(coords) == 3:
        N = np.array([1 - xi - eta, xi, eta])
        dN = np.array([
            [-1., 1., 0.],
            [-1., 0., 1.]
        ])
    else:
        sx = np.array([-1., 1., 1., -1.])
        sy = np.array([-1., -1., 1., 1.])
        N = (1 + sx * xi) * (1 + sy * eta) / 4
        dN = np.vstack((
            sx * (1 + sy * eta),
            sy * (1 + sx * xi)
        )) / 4

    J = dN @ (coords - coords[0])
    B = np.linalg.solve(J, dN)

    return N, B, np.linalg.det(J)


def main():
    folder = Path(__file__).resolve().parent

    names = [
        "nodal coordinates.txt",
        "connectivity array.txt",
        "essential BCs.txt",
        "problem parameters.txt"
    ]

    inputs = {
        name: ast.literal_eval(
            (folder / name).read_text(encoding="utf-8-sig")
        )
        for name in names
    }

    xy = np.array(inputs[names[0]], dtype=float)
    elements = np.array(inputs[names[1]], dtype=int)
    bc = inputs[names[2]]
    ga = inputs[names[3]]
    nen = elements.shape[1]

    if nen == 3:
        quadrature = [(1/3, 1/3, 0.5)]
        center = (1/3, 1/3)
    else:
        a = 1 / np.sqrt(3)
        quadrature = [
            (xi, eta, 1.)
            for xi in (-a, a)
            for eta in (-a, a)
        ]
        center = (0., 0.)

    K = np.zeros((len(xy), len(xy)))
    F = np.zeros(len(xy))

    for e, nodes in enumerate(elements):
        ke = np.zeros((nen, nen))
        fe = np.zeros(nen)

        for xi, eta, weight in quadrature:
            N, B, detJ = shape_data(xy[nodes], xi, eta)
            ke += B.T @ B * detJ * weight
            fe += N * (2 * ga[e]) * detJ * weight

        K[np.ix_(nodes, nodes)] += ke
        F[nodes] += fe

    fixed = np.array([
        i for i, v in enumerate(bc) if v is not None
    ], dtype=int)

    free = np.array([
        i for i, v in enumerate(bc) if v is None
    ], dtype=int)

    phi = np.zeros(len(xy))
    phi[fixed] = [bc[i] for i in fixed]

    if len(free):
        phi[free] = np.linalg.solve(
            K[np.ix_(free, free)],
            F[free] - K[np.ix_(free, fixed)] @ phi[fixed]
        )

    stresses = []
    centers = []
    torque = 0.

    for nodes in elements:
        N, B, _ = shape_data(xy[nodes], *center)
        gradient = B @ phi[nodes]

        txz = gradient[1]
        tyz = -gradient[0]
        vm = np.sqrt(3 * (txz**2 + tyz**2))

        stresses.append([txz, tyz, vm])
        centers.append(N @ xy[nodes])

        for xi, eta, weight in quadrature:
            N, _, detJ = shape_data(xy[nodes], xi, eta)
            torque += 2 * (N @ phi[nodes]) * detJ * weight

    stresses = np.array(stresses)
    centers = np.array(centers)

    outputs = {
        "nodal phi.txt": phi.tolist(),
        "element stresses.txt": stresses.tolist(),
        "torsion results.txt": [float(torque)]
    } 

    for name, values in outputs.items():
        (folder / name).write_text(
            repr(values) + "\n", encoding="utf-8"
        )
######################################

    import subprocess

    lines = ["INPUTS:"]
    for name, values in inputs.items():
        lines.extend([name, repr(values)])

    lines.append("OUTPUTS:")
    for name, values in outputs.items():
        lines.extend([name, repr(values)])

    text = "\n".join(lines)
    print(text)

    subprocess.run("clip", input=text, text=True, check=True)

######################################

    triangles = []
    for nodes in elements:
        triangles.append(nodes[:3])
        if nen == 4:
            triangles.append(nodes[[0, 2, 3]])

    tri = Triangulation(
        xy[:, 0], xy[:, 1], np.array(triangles)
    )

    fig, ax = plt.subplots()
    plot = ax.tripcolor(tri, phi, shading="gouraud")
    fig.colorbar(plot, ax=ax, label="phi")
    ax.set(xlabel="x", ylabel="y", title="Stress function")
    ax.set_aspect("equal")
    fig.savefig(
        folder / "phi_contour.png",
        dpi=200, bbox_inches="tight"
    )
    plt.close(fig)

    fig, ax = plt.subplots()
    plot = PolyCollection(
        xy[elements],
        array=stresses[:, 2],
        cmap="viridis"
    )
    ax.add_collection(plot)
    ax.autoscale_view()
    fig.colorbar(plot, ax=ax, label="von Mises stress")
    ax.set(
        xlabel="x", ylabel="y",
        title="Centroid von Mises stress"
    )
    ax.set_aspect("equal")
    fig.savefig(
        folder / "von_mises_contour.png",
        dpi=200, bbox_inches="tight"
    )
    plt.close(fig)

    fig, ax = plt.subplots()
    ax.quiver(
        centers[:, 0], centers[:, 1],
        stresses[:, 0], stresses[:, 1],
        angles="xy",
        scale=None if np.any(stresses[:, :2]) else 1.
    )
    ax.set(
        xlim=(xy[:, 0].min(), xy[:, 0].max()),
        ylim=(xy[:, 1].min(), xy[:, 1].max()),
        xlabel="x", ylabel="y",
        title="Shear stress vectors"
    )
    ax.set_aspect("equal")
    fig.savefig(
        folder / "shear_vectors.png",
        dpi=200, bbox_inches="tight"
    )
    plt.close(fig)

    print("Mesh: rectangle, 80 x 320 Q4 elements")
    print("Total torque:", float(torque), "N*m")
    print("Maximum von Mises stress:", float(stresses[:, 2].max()), "Pa")


if __name__ == "__main__":
    main() 