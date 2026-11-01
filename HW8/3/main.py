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


def validate_inputs(coords, connectivity, element_EI,
                    distributed_loads, applied_loads, essential_bcs):
    # Check nodal coordinates
    if not isinstance(coords, list) or len(coords) < 2:
        raise ValueError("Coordinates must contain at least two nodes.")

    for x in coords:
        if type(x) not in (int, float) or not math.isfinite(x):
            raise ValueError("Nodal coordinates must be finite numbers.")

    num_nodes = len(coords)

    # Check element connectivity
    if not isinstance(connectivity, list) or len(connectivity) == 0:
        raise ValueError("Connectivity must contain at least one element.")

    previous_x = None

    for e, nodes in enumerate(connectivity):
        if not isinstance(nodes, (list, tuple)) or len(nodes) != 2:
            raise ValueError(
                f"Element {e} must connect exactly two nodes."
            )

        i, j = nodes

        if any(
            type(n) is not int or not (0 <= n < num_nodes)
            for n in (i, j)
        ):
            raise ValueError(f"Element {e}: invalid node index.")

        if coords[j] <= coords[i]:
            raise ValueError(f"Element {e} must have x2 > x1.")

        if previous_x is not None and coords[i] < previous_x:
            raise ValueError("Elements must be listed left to right.")

        previous_x = coords[i]

    num_elements = len(connectivity)

    # Check element properties and distributed loads
    if not isinstance(element_EI, list) or len(element_EI) != num_elements:
        raise ValueError("Must provide one EI value per element.")

    if not isinstance(distributed_loads, list) or len(distributed_loads) != num_elements:
        raise ValueError("Must provide one distributed load per element.")

    for e, EI in enumerate(element_EI):
        if type(EI) not in (int, float) or not math.isfinite(EI) or EI <= 0:
            raise ValueError(
                f"Element {e}: EI must be positive and finite."
            )

    for e, p in enumerate(distributed_loads):
        if type(p) in (int, float):
            values = [p]
        elif isinstance(p, list) and len(p) == 2:
            values = p
        else:
            raise ValueError(
                f"Element {e}: distributed load must be a number "
                "or a two-number list [p_left, p_right]."
            )

        if any(
            type(value) not in (int, float)
            or not math.isfinite(value)
            for value in values
        ):
            raise ValueError(
                f"Element {e}: distributed-load values must be finite numbers."
            )

    # Check applied loads and essential boundary conditions
    if not isinstance(applied_loads, list) or not isinstance(essential_bcs, list):
        raise ValueError("Applied loads and essential BCs must be lists.")

    for name, records in (
        ("Applied loads", applied_loads),
        ("Essential BCs", essential_bcs)
    ):
        for record in records:
            if not isinstance(record, (list, tuple)) or len(record) != 3:
                raise ValueError(
                    f"{name}: each entry must be [node, dof, value]."
                )

            node, dof, value = record

            if type(node) is not int or not (0 <= node < num_nodes):
                raise ValueError(f"{name}: invalid node index.")

            if type(dof) is not int or dof not in (0, 1):
                raise ValueError(
                    f"{name}: DOF must be 0 (w) or 1 (theta)."
                )

            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f"{name}: value must be finite.")

    # Check for duplicate prescribed DOFs
    prescribed = set()

    for node, dof, value in essential_bcs:
        gdof = 2 * node + dof

        if gdof in prescribed:
            raise ValueError(
                f"Essential BCs: duplicate prescribed DOF {gdof}."
            )

        prescribed.add(gdof)


def element_dofs(nodes):
    """Map the two element nodes to four global degrees of freedom."""
    i, j = nodes
    return [2*i, 2*i + 1, 2*j, 2*j + 1]


def beam_element(x1, x2, EI, p):
    """Construct the beam element stiffness matrix and load vector."""

    L = x2 - x1

    if L <= 0.0:
        raise ValueError("Beam element must have x2 > x1.")

    if EI <= 0.0:
        raise ValueError("EI must be positive.")

    # Element stiffness matrix
    ke = (EI / L**3) * np.array([
        [12,     6*L,    -12,     6*L],
        [6*L,    4*L**2, -6*L,    2*L**2],
        [-12,    -6*L,    12,    -6*L],
        [6*L,    2*L**2, -6*L,    4*L**2]
    ], dtype=float)

    # Interpret a scalar as a constant load
    if isinstance(p, list):
        p_left, p_right = p
    else:
        p_left = p_right = p

    # Consistent load vector for a linearly varying load
    fe = (L / 20) * np.array([
        7*p_left + 3*p_right,
        L*(p_left + (2/3)*p_right),
        3*p_left + 7*p_right,
        -L*((2/3)*p_left + p_right)
    ], dtype=float)

    return ke, fe


def assemble_system(coords, connectivity, element_EI,
                    distributed_loads, applied_loads):
    """Assemble the global stiffness matrix and force vector."""

    ndof = 2 * len(coords)

    K = np.zeros((ndof, ndof), dtype=float)
    F = np.zeros(ndof, dtype=float)

    # Assemble each beam element
    for e, nodes in enumerate(connectivity):
        i, j = nodes

        gdofs = element_dofs(nodes)

        ke, fe = beam_element(
            coords[i],
            coords[j],
            element_EI[e],
            distributed_loads[e]
        )

        for a in range(4):
            A = gdofs[a]

            F[A] += fe[a]

            for b in range(4):
                B = gdofs[b]
                K[A, B] += ke[a, b]

    # Add nodal point forces and moments
    for node, dof, value in applied_loads:
        gdof = 2*node + dof
        F[gdof] += value

    return K, F


def solve_partitioned(K, F, essential_bcs):
    """Apply essential boundary conditions and solve the FEM system."""

    # Identify prescribed degrees of freedom
    constrained = np.array(
        [2*node + dof for node, dof, value in essential_bcs],
        dtype=int
    )

    d_E = np.array(
        [value for node, dof, value in essential_bcs],
        dtype=float
    )

    # Identify free degrees of freedom
    all_dofs = np.arange(len(F))
    free = np.setdiff1d(all_dofs, constrained)

    # Initialize global displacement vector
    d = np.zeros(len(F), dtype=float)
    d[constrained] = d_E

    if len(free) > 0:
        # Partition the stiffness matrix and force vector
        Kff = K[np.ix_(free, free)]
        Kfe = K[np.ix_(free, constrained)]
        Ff = F[free]

        # Solve Kff*d_F = Ff - Kfe*d_E
        rhs = Ff - Kfe @ d_E

        try:
            d_F = np.linalg.solve(Kff, rhs)
        except np.linalg.LinAlgError as exc:
            raise ValueError(
                "The constrained stiffness system is singular; "
                "check the mesh and boundary conditions."
            ) from exc

        # Reconstruct complete displacement vector
        d[free] = d_F

    # Calculate reactions at prescribed DOFs
    residual = K @ d - F

    reaction_values = [
        float(residual[g]) for g in constrained
    ]

    return d, reaction_values


def postprocess_element(x1, x2, EI, d_e):
    """Calculate displacement, bending moment, and shear force."""

    L = x2 - x1

    rows_w = []
    rows_M = []
    rows_V = []

    # Evaluate at left endpoint, midpoint, and right endpoint
    for r in (0.0, 0.5, 1.0):
        x = x1 + r*L

        # Cubic Hermite shape functions
        N = np.array([
            1 - 3*r**2 + 2*r**3,
            L*(r - 2*r**2 + r**3),
            3*r**2 - 2*r**3,
            L*(-r**2 + r**3)
        ])

        # Second derivatives of shape functions
        N_xx = np.array([
            (-6 + 12*r)/L**2,
            (-4 + 6*r)/L,
            (6 - 12*r)/L**2,
            (-2 + 6*r)/L
        ])

        # Third derivatives of shape functions
        N_xxx = np.array([
            12/L**3,
            6/L**2,
            -12/L**3,
            6/L**2
        ])

        # Calculate displacement, bending moment, and shear force
        w = N @ d_e
        M = EI * (N_xx @ d_e)
        V = -EI * (N_xxx @ d_e)

        # Store results as built-in Python floats
        rows_w.append([float(x), float(w)])
        rows_M.append([float(x), float(M)])
        rows_V.append([float(x), float(V)])

    return rows_w, rows_M, rows_V


def write_list(filename, values):
    """Write a Python list to a text file."""
    Path(filename).write_text(repr(values) + "\n")


def main():
    # 1. Read the six input files
    coords = read_literal("nodal coordinates.txt")
    connectivity = read_literal("connectivity array.txt")
    element_EI = read_literal("element flexural rigidities.txt")
    distributed_loads = read_literal("distributed loads.txt")
    applied_loads = read_literal("applied loads.txt")
    essential_bcs = read_literal("essential BCs.txt")

    # 2. Validate inputs
    validate_inputs(
        coords,
        connectivity,
        element_EI,
        distributed_loads,
        applied_loads,
        essential_bcs
    )

    # 3. Assemble global stiffness matrix and force vector
    K, F = assemble_system(
        coords,
        connectivity,
        element_EI,
        distributed_loads,
        applied_loads
    )

    # 4. Solve the system and calculate support reactions
    d, reaction_values = solve_partitioned(K, F, essential_bcs)

    # 5. Postprocess each beam element
    rows_w = []
    rows_M = []
    rows_V = []

    for e, nodes in enumerate(connectivity):
        i, j = nodes

        # Extract element displacement vector
        d_e = d[element_dofs(nodes)]

        # Recover element quantities
        w_e, M_e, V_e = postprocess_element(
            coords[i],
            coords[j],
            element_EI[e],
            d_e
        )

        rows_w.extend(w_e)
        rows_M.extend(M_e)
        rows_V.extend(V_e)

    # 6. Organize nodal displacements as [w, theta] per node
    nodal_displacements = d.reshape((len(coords), 2)).tolist()

    # 7. Write the five required output files
    write_list("nodal displacements.txt", nodal_displacements)
    write_list("reaction forces.txt", reaction_values)
    write_list("displacement.txt", rows_w)
    write_list("bending moment.txt", rows_M)
    write_list("shear force.txt", rows_V)

    '''###########TEMPORARY##########'''
    # Temporarily print inputs for homework documentation
    print("\nINPUTS:")
    for filename in [
        "nodal coordinates.txt",
        "connectivity array.txt",
        "element flexural rigidities.txt",
        "distributed loads.txt",
        "applied loads.txt",
        "essential BCs.txt"
    ]:
        print_file(filename)
    
    print("\nOUTPUTS:")
    for filename in [
        "nodal displacements.txt",
        "reaction forces.txt",
        "displacement.txt",
        "bending moment.txt",
        "shear force.txt"
    ]:
        print_file(filename)
    '''###########TEMPORARY##########'''

    print("Beam FEM solution complete.")
    print("Five output files written successfully.")


'''###########TEMPORARY##########'''
def print_file(filename):
    def round_values(value):
        if isinstance(value, list):
            return [round_values(item) for item in value]
        if isinstance(value, float):
            rounded = round(value, 6)
            return 0.0 if rounded == 0 else rounded
        return value

    values = literal_eval(Path(filename).read_text().strip())
    print(filename)
    print(round_values(values))
'''###########TEMPORARY##########'''
if __name__ == "__main__":
    main()
