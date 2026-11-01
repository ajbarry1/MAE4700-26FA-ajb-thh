from ast import literal_eval
from pathlib import Path
import math
import numpy as np


def read_literal(filename):
    """Read a Python literal from a text file."""
    text = Path(filename).read_text().strip()

    try:
        return literal_eval(text)
    except (SyntaxError, ValueError) as exc:
        raise ValueError(
            f"{filename}: expected a valid Python literal."
        ) from exc


def validate_inputs(coords, connectivity, element_stiffnesses,
                    element_EI, distributed_loads,
                    external_nodal_forces, displacement_bcs):
    """Validate the seven frame-solver inputs."""

    def is_finite_number(value):
        return (
            type(value) in (int, float)
            and math.isfinite(value)
        )

    # Each node has an x and y coordinate.
    if not isinstance(coords, list) or len(coords) < 2:
        raise ValueError("Coordinates must contain at least two nodes.")

    for node, point in enumerate(coords):
        if not isinstance(point, list) or len(point) != 2:
            raise ValueError(
                f"Node {node}: coordinates must be [x, y]."
            )

        if not all(is_finite_number(value) for value in point):
            raise ValueError(
                f"Node {node}: coordinates must be finite numbers."
            )

    num_nodes = len(coords)

    # Elements may have any orientation and connectivity order.
    if not isinstance(connectivity, list) or len(connectivity) == 0:
        raise ValueError("Connectivity must contain at least one element.")

    for e, nodes in enumerate(connectivity):
        if not isinstance(nodes, list) or len(nodes) != 2:
            raise ValueError(
                f"Element {e}: connectivity must contain two node indices."
            )

        if any(
            type(node) is not int or not (0 <= node < num_nodes)
            for node in nodes
        ):
            raise ValueError(f"Element {e}: invalid node index.")

        i, j = nodes
        dx = coords[j][0] - coords[i][0]
        dy = coords[j][1] - coords[i][1]
        length = math.hypot(dx, dy)

        if not math.isfinite(length) or length <= 0.0:
            raise ValueError(
                f"Element {e}: length must be positive and finite."
            )

    num_elements = len(connectivity)

    # One positive axial stiffness EA/L and flexural rigidity EI per element.
    for name, values in (
        ("Element stiffnesses", element_stiffnesses),
        ("Element flexural rigidities", element_EI)
    ):
        if not isinstance(values, list) or len(values) != num_elements:
            raise ValueError(f"{name}: must provide one value per element.")

        for e, value in enumerate(values):
            if not is_finite_number(value) or value <= 0.0:
                raise ValueError(
                    f"{name}, element {e}: value must be positive and finite."
                )

    # Question 5 requires constant transverse loads in local y.
    if (
        not isinstance(distributed_loads, list)
        or len(distributed_loads) != num_elements
    ):
        raise ValueError("Must provide one distributed load per element.")

    for e, p in enumerate(distributed_loads):
        if not is_finite_number(p):
            raise ValueError(
                f"Element {e}: distributed load must be a finite number."
            )

    # One global [Fx, Fy, M] record per node.
    if (
        not isinstance(external_nodal_forces, list)
        or len(external_nodal_forces) != num_nodes
    ):
        raise ValueError("Must provide one external-load record per node.")

    for node, loads in enumerate(external_nodal_forces):
        if not isinstance(loads, list) or len(loads) != 3:
            raise ValueError(
                f"Node {node}: external loads must be [Fx, Fy, M]."
            )

        if not all(is_finite_number(value) for value in loads):
            raise ValueError(
                f"Node {node}: external loads must be finite numbers."
            )

    # One [ux, uy, theta] record per node.
    # None means free; a number prescribes that DOF.
    if (
        not isinstance(displacement_bcs, list)
        or len(displacement_bcs) != num_nodes
    ):
        raise ValueError("Must provide one displacement-BC record per node.")

    for node, bcs in enumerate(displacement_bcs):
        if not isinstance(bcs, list) or len(bcs) != 3:
            raise ValueError(
                f"Node {node}: BCs must be [ux, uy, theta]."
            )

        for value in bcs:
            if value is not None and not is_finite_number(value):
                raise ValueError(
                    f"Node {node}: BC entries must be finite numbers or None."
                )


def element_dofs(nodes):
    """Map two frame nodes to six global degrees of freedom."""
    i, j = nodes
    return [
        3*i, 3*i + 1, 3*i + 2,
        3*j, 3*j + 1, 3*j + 2
    ]


def frame_element(point1, point2, axial_stiffness, EI, p):
    """Construct local frame matrices and the coordinate transformation."""
    x1, y1 = point1
    x2, y2 = point2

    dx = x2 - x1
    dy = y2 - y1
    L = math.hypot(dx, dy)

    if L <= 0.0:
        raise ValueError("Frame element must have positive length.")

    c = dx / L
    s = dy / L

    # Transform global displacements into local displacements.
    # d_local = T @ d_global
    T = np.array([
        [ c,  s, 0,  0,  0, 0],
        [-s,  c, 0,  0,  0, 0],
        [ 0,  0, 1,  0,  0, 0],
        [ 0,  0, 0,  c,  s, 0],
        [ 0,  0, 0, -s,  c, 0],
        [ 0,  0, 0,  0,  0, 1]
    ], dtype=float)

    k_local = np.zeros((6, 6), dtype=float)

    # Axial contribution: axial_stiffness is already EA/L.
    axial_dofs = [0, 3]
    k_local[np.ix_(axial_dofs, axial_dofs)] = (
        axial_stiffness * np.array([
            [1, -1],
            [-1, 1]
        ], dtype=float)
    )

    # Euler–Bernoulli bending contribution.
    bending_dofs = [1, 2, 4, 5]
    k_local[np.ix_(bending_dofs, bending_dofs)] = (
        (EI / L**3) * np.array([
            [12,     6*L,    -12,     6*L],
            [6*L,    4*L**2, -6*L,    2*L**2],
            [-12,    -6*L,    12,    -6*L],
            [6*L,    2*L**2, -6*L,    4*L**2]
        ], dtype=float)
    )

    # Constant distributed load in the local positive y direction.
    f_local = (p * L / 2) * np.array([
        0, 1, L/6, 0, 1, -L/6
    ], dtype=float)

    return k_local, f_local, T


def assemble_system(coords, connectivity, element_stiffnesses,
                    element_EI, distributed_loads,
                    external_nodal_forces):
    """Transform and assemble frame elements into the global system."""

    ndof = 3 * len(coords)

    K = np.zeros((ndof, ndof), dtype=float)
    F = np.zeros(ndof, dtype=float)

    for e, nodes in enumerate(connectivity):
        i, j = nodes
        gdofs = element_dofs(nodes)

        # Construct local element stiffness, load, and transformation.
        k_local, f_local, T = frame_element(
            coords[i],
            coords[j],
            element_stiffnesses[e],
            element_EI[e],
            distributed_loads[e]
        )

        # Transform local stiffness and distributed load to global axes.
        k_global = T.T @ k_local @ T
        f_global = T.T @ f_local

        # Assemble the six element DOFs into the global system.
        K[np.ix_(gdofs, gdofs)] += k_global
        F[gdofs] += f_global

    # Add applied global nodal forces and counterclockwise moments.
    F += np.array(external_nodal_forces, dtype=float).reshape(-1)

    return K, F

def solve_partitioned(K, F, displacement_bcs):
    """Apply prescribed frame DOFs, solve, and calculate reactions."""

    # Flatten node records into global [ux, uy, theta] DOF order.
    flat_bcs = [
        value
        for node_bcs in displacement_bcs
        for value in node_bcs
    ]

    # Numbers prescribe DOFs; None indicates a free DOF.
    constrained = np.array(
        [g for g, value in enumerate(flat_bcs) if value is not None],
        dtype=int
    )

    free = np.array(
        [g for g, value in enumerate(flat_bcs) if value is None],
        dtype=int
    )

    # Initialize the full displacement vector with prescribed values.
    d = np.zeros(len(F), dtype=float)

    d[constrained] = np.array(
        [flat_bcs[g] for g in constrained],
        dtype=float
    )

    if len(free) > 0:
        Kff = K[np.ix_(free, free)]
        Kfc = K[np.ix_(free, constrained)]

        # Include the effect of any nonzero prescribed displacements.
        rhs = F[free] - Kfc @ d[constrained]

        try:
            d[free] = np.linalg.solve(Kff, rhs)
        except np.linalg.LinAlgError as exc:
            raise ValueError(
                "The constrained stiffness system is singular; "
                "check the mesh and boundary conditions."
            ) from exc

    # Recover reactions using the original global stiffness and load.
    residual = K @ d - F

    # The assignment requires zero reactions at free DOFs.
    reactions = np.zeros(len(F), dtype=float)
    reactions[constrained] = residual[constrained]

    # Return one [Rx, Ry, reaction moment] record per node.
    reaction_values = reactions.reshape((-1, 3)).tolist()

    return d, reaction_values

def postprocess_element(point1, point2, axial_stiffness, EI, p, d_e):
    """Recover the six local element end forces and moments."""

    k_local, f_local, T = frame_element(
        point1,
        point2,
        axial_stiffness,
        EI,
        p
    )

    # Convert global element displacements to local coordinates.
    d_local = T @ d_e

    # Subtract equivalent distributed loads to recover element end forces.
    end_forces = k_local @ d_local - f_local

    # Order: [Fx1_local, Fy1_local, M1, Fx2_local, Fy2_local, M2].
    return end_forces.tolist()

def write_list(filename, values):
    """Write a Python list to a text file."""
    Path(filename).write_text(repr(values) + "\n")


def main():
    # 1. Read the seven frame input files.
    coords = read_literal("nodal coordinates.txt")
    connectivity = read_literal("connectivity array.txt")
    element_stiffnesses = read_literal("element stiffnesses.txt")
    element_EI = read_literal("element flexural rigidities.txt")
    distributed_loads = read_literal("distributed loads.txt")
    external_nodal_forces = read_literal("external nodal forces.txt")
    displacement_bcs = read_literal("displacement BCs.txt")

    # 2. Validate inputs.
    validate_inputs(
        coords,
        connectivity,
        element_stiffnesses,
        element_EI,
        distributed_loads,
        external_nodal_forces,
        displacement_bcs
    )

    # 3. Assemble the global stiffness matrix and force vector.
    K, F = assemble_system(
        coords,
        connectivity,
        element_stiffnesses,
        element_EI,
        distributed_loads,
        external_nodal_forces
    )

    # 4. Solve for global displacements and support reactions.
    d, reaction_values = solve_partitioned(
        K,
        F,
        displacement_bcs
    )

    # 5. Recover local end forces and moments for each element.
    internal_forces = []

    for e, nodes in enumerate(connectivity):
        i, j = nodes
        d_e = d[element_dofs(nodes)]

        end_forces = postprocess_element(
            coords[i],
            coords[j],
            element_stiffnesses[e],
            element_EI[e],
            distributed_loads[e],
            d_e
        )

        internal_forces.append(end_forces)

    # 6. Organize global nodal displacements as [ux, uy, theta].
    nodal_displacements = d.reshape((len(coords), 3)).tolist()

    # 7. Write the three required output files.
    write_list("nodal displacements.txt", nodal_displacements)
    write_list("reaction forces.txt", reaction_values)
    write_list("internal forces.txt", internal_forces)

    # # Temporarily print inputs and outputs for homework documentation.
    # print("\nINPUTS:")

    # for filename in [
    #     "nodal coordinates.txt",
    #     "connectivity array.txt",
    #     "element stiffnesses.txt",
    #     "element flexural rigidities.txt",
    #     "distributed loads.txt",
    #     "external nodal forces.txt",
    #     "displacement BCs.txt"
    # ]:
    #     print_file(filename)

    # print("\nOUTPUTS:")

    # for filename in [
    #     "nodal displacements.txt",
    #     "reaction forces.txt",
    #     "internal forces.txt"
    # ]:
    #     print_file(filename)

    # print("Frame FEM solution complete.")
    # print("Three output files written successfully.")

 
# '''###########TEMPORARY##########'''
# def print_file(filename):
#     def round_values(value):
#         if isinstance(value, list):
#             return [round_values(item) for item in value]
#         if isinstance(value, float):
#             rounded = round(value, 6)
#             return 0.0 if rounded == 0 else rounded
#         return value

#     values = literal_eval(Path(filename).read_text().strip())
#     print(filename)
#     print(round_values(values))
# '''###########TEMPORARY##########'''
if __name__ == "__main__":
    main()
