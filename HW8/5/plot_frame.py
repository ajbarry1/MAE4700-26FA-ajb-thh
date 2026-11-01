from ast import literal_eval
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import Polynomial


DIRECTORY = Path(__file__).resolve().parent
MAGNIFICATION = 300


def read_literal(filename):
    return literal_eval((DIRECTORY / filename).read_text().strip())


def element_displacement_polynomials(coords, connectivity, displacements):
    elements = []

    for node_1, node_2 in connectivity:
        x1, y1 = coords[node_1]
        x2, y2 = coords[node_2]
        dx = x2 - x1
        dy = y2 - y1
        length = np.hypot(dx, dy)
        c = dx / length
        s = dy / length

        ux1, uy1, theta1 = displacements[node_1]
        ux2, uy2, theta2 = displacements[node_2]
        u1 = c * ux1 + s * uy1
        w1 = -s * ux1 + c * uy1
        u2 = c * ux2 + s * uy2
        w2 = -s * ux2 + c * uy2

        r = Polynomial([0.0, 1.0])
        one = Polynomial([1.0])
        u = (one - r) * u1 + r * u2
        w = (
            (one - 3 * r**2 + 2 * r**3) * w1
            + length * (r - 2 * r**2 + r**3) * theta1
            + (3 * r**2 - 2 * r**3) * w2
            + length * (-r**2 + r**3) * theta2
        )
        elements.append((node_1, node_2, length, c, s, u, w))

    return elements


def global_displacement(element, r_values):
    _, _, _, c, s, u, w = element
    local_u = u(r_values)
    local_w = w(r_values)
    ux = c * local_u - s * local_w
    uy = s * local_u + c * local_w
    return ux, uy


def main():
    coords = np.asarray(read_literal("nodal coordinates.txt"), dtype=float)
    connectivity = read_literal("connectivity array.txt")
    displacements = np.asarray(
        read_literal("nodal displacements.txt"), dtype=float
    )
    elements = element_displacement_polynomials(
        coords, connectivity, displacements
    )

    candidates = []
    for element_number, element in enumerate(elements, start=1):
        node_1, node_2, _, _, _, u, w = element
        magnitude_squared = u * u + w * w
        derivative_roots = magnitude_squared.deriv().roots()
        positions = [0.0, 1.0]
        positions.extend(
            float(root.real)
            for root in derivative_roots
            if abs(root.imag) <= 1e-9 and -1e-12 <= root.real <= 1 + 1e-12
        )

        for r_value in positions:
            r_value = min(1.0, max(0.0, r_value))
            ux, uy = global_displacement(element, r_value)
            magnitude = float(np.hypot(ux, uy))
            location = (1 - r_value) * coords[node_1] + r_value * coords[node_2]
            shared_node = None
            if r_value <= 1e-10:
                shared_node = node_1
            elif r_value >= 1 - 1e-10:
                shared_node = node_2
            candidates.append(
                (magnitude, element_number, r_value, location, ux, uy, shared_node)
            )

    maximum = max(candidates, key=lambda candidate: candidate[0])
    magnitude, member, r_value, location, ux, uy, shared_node = maximum
    print(f"Maximum displacement magnitude: {magnitude * 1000:.12g} mm")
    print(f"Member: {member}")
    print(f"Position r: {r_value:.12g}")
    print(f"Original global coordinates: ({location[0]:.12g}, {location[1]:.12g}) m")
    print(f"Global ux: {ux * 1000:.12g} mm")
    print(f"Global uy: {uy * 1000:.12g} mm")
    if shared_node is not None:
        print(f"Shared node: {shared_node}")

    figure, axis = plt.subplots(figsize=(9, 7))
    for member_number, element in enumerate(elements, start=1):
        node_1, node_2, _, _, _, _, _ = element
        original = coords[[node_1, node_2]]
        axis.plot(
            original[:, 0],
            original[:, 1],
            "k--",
            linewidth=1.2,
            label="Undeformed frame" if member_number == 1 else None,
        )

        r_values = np.linspace(0.0, 1.0, 201)
        ux_values, uy_values = global_displacement(element, r_values)
        locations = (
            (1 - r_values[:, None]) * coords[node_1]
            + r_values[:, None] * coords[node_2]
        )
        axis.plot(
            locations[:, 0] + MAGNIFICATION * ux_values,
            locations[:, 1] + MAGNIFICATION * uy_values,
            color="blue",
            label="Deformed frame" if member_number == 1 else None,
        )

        midpoint = (coords[node_1] + coords[node_2]) / 2
        axis.text(midpoint[0], midpoint[1], str(member_number), color="black")

    deformed_maximum = location + MAGNIFICATION * np.array([ux, uy])
    axis.plot(
        deformed_maximum[0],
        deformed_maximum[1],
        marker="o",
        color="red",
        linestyle="None",
        label="Maximum displacement",
    )
    axis.set_xlabel("x (m)")
    axis.set_ylabel("y (m)")
    axis.set_title(f"Question 5(c): Deformed Frame (Magnification {MAGNIFICATION}x)")
    axis.set_aspect("equal", adjustable="box")
    axis.grid(True)
    axis.legend()
    figure.tight_layout()
    figure.savefig(DIRECTORY / "q5c_deformed_shape.png", dpi=300)
    plt.show()


if __name__ == "__main__":
    main()
