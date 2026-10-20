
from ast import literal_eval
from pathlib import Path
import numpy as np

# reading files
def read_literal(filename):
    """Read a Python literal from a text file."""
    return literal_eval(Path(filename).read_text().strip())

# build mesh and add nodes for quadratic or cubic elements
def build_computational_mesh(x_end, end_connectivity, nnpe):
    """
    Build a 1D computational mesh, adding interior nodes
    for quadratic or cubic finite elements.
    """
    if type(nnpe) is not int or nnpe not in (2, 3, 4):
        raise ValueError("nnpe must be 2, 3, or 4.")

    x_all = list(x_end)
    full_connectivity = []

    for left_idx, right_idx in end_connectivity:

        xL = x_end[left_idx]
        xR = x_end[right_idx]

        if xR <= xL:
            raise ValueError("Element length must be positive.")

        element_nodes = [left_idx]

        # Generate interior nodes
        for j in range(1, nnpe - 1):
            x_new = xL + (xR - xL) * j / (nnpe - 1)

            new_idx = len(x_all)
            x_all.append(x_new)
            element_nodes.append(new_idx)

        # Add original right endpoint
        element_nodes.append(right_idx)

        full_connectivity.append(element_nodes)

    return np.array(x_all, dtype=float), full_connectivity

# returns node positions on the reference element [-1, 1]
def reference_nodes(nnpe):
    """Return reference nodes on [-1, 1]."""
    if nnpe not in (2, 3, 4):
        raise ValueError("nnpe must be 2, 3, or 4.") 

    return np.linspace(-1.0, 1.0, nnpe)

# evaluates the N functions for the calculation
def shape_functions(xi, nnpe):
    """Evaluate Lagrange shape functions at xi."""
    nodes = reference_nodes(nnpe)
    N = np.ones(nnpe)

    for i in range(nnpe):
        for j in range(nnpe):
            if i != j:
                N[i] *= (xi - nodes[j]) / (nodes[i] - nodes[j])

    return N

# finds derivatives of N functions 
def shape_derivatives(xi, nnpe):
    """Evaluate dN/dxi for Lagrange shape functions."""
    nodes = reference_nodes(nnpe)
    dN = np.zeros(nnpe)

    for i in range(nnpe):
        for k in range(nnpe):

            if k == i:
                continue

            term = 1.0 / (nodes[i] - nodes[k])

            for j in range(nnpe):
                if j != i and j != k:
                    term *= (xi - nodes[j]) / (nodes[i] - nodes[j])

            dN[i] += term

    return dN


# Section 8: Gauss quadrature
def gauss_rule(nq):
    """Return Gauss-Legendre quadrature points and weights."""
    if type(nq) is not int or not 1 <= nq <= 5:
        raise ValueError("nq must be between 1 and 5.")

    xi_q, w_q = np.polynomial.legendre.leggauss(nq)

    return xi_q, w_q


# Section 10: Evaluate coefficient and source functions
def evaluate_function(expr, x):
    """Evaluate a mathematical expression at position x."""
    allowed = {
        "x": float(x),
        "np": np,
        "abs": abs,
        "min": min,
        "max": max,
    }

    value = eval(expr, {"__builtins__": {}}, allowed)
    value = float(value)

    if not np.isfinite(value):
        raise ValueError("Function evaluation must be finite.")

    return value

# Section 21: Validate input files
def validate_inputs(x_end, end_connectivity, nnpe, nq,
                    p_expr, f_expr, point_sources, boundary_conditions):

    # Check element order
    if type(nnpe) is not int or nnpe not in (2, 3, 4):
        raise ValueError("Nodes per element must be 2, 3, or 4.")

    # Check quadrature points
    if type(nq) is not int or not 1 <= nq <= 5:
        raise ValueError("Quadrature points must be between 1 and 5.")

    # Check connectivity and element lengths
    for element in end_connectivity:
        if len(element) != 2:
            raise ValueError("Each element must have two endpoint indices.")

        left_idx, right_idx = element

        if (type(left_idx) is not int or type(right_idx) is not int
                or not 0 <= left_idx < len(x_end)
                or not 0 <= right_idx < len(x_end)):
            raise ValueError("Invalid connectivity index.")

        if x_end[right_idx] <= x_end[left_idx]:
            raise ValueError("Element length must be positive.")

    # Check point source locations
    x_min = min(x_end)
    x_max = max(x_end)

    for xp, P in point_sources:
        if not x_min <= xp <= x_max:
            raise ValueError("Point source is outside the domain.")

    # Check boundary conditions
    if len(boundary_conditions) != 2:
        raise ValueError("Exactly two boundary conditions are required.")

    for bc in boundary_conditions:
        if len(bc) != 2 or bc[0] not in ("essential", "natural"):
            raise ValueError("Invalid boundary condition.")

    # Check coefficient and source functions at representative points
    for x in np.linspace(x_min, x_max, 5):
        evaluate_function(p_expr, x)
        evaluate_function(f_expr, x)

# Section 10: Calculate element stiffness matrix and force vector
def element_matrices(xe, nnpe, xi_q, w_q, p_expr, f_expr):
    """Calculate stiffness matrix and source vector for one element."""
    ke = np.zeros((nnpe, nnpe))
    fe = np.zeros(nnpe)

    # Integrate over all Gauss quadrature points
    for xi, w in zip(xi_q, w_q):
        N = shape_functions(xi, nnpe)
        dN_dxi = shape_derivatives(xi, nnpe)

        # Section 9: Element mapping and Jacobian
        x = N @ xe
        J = dN_dxi @ xe

        if J <= 0:
            raise ValueError("Element Jacobian must be positive.")

        B = dN_dxi / J

        # Evaluate coefficient and distributed source
        p = evaluate_function(p_expr, x)
        f = evaluate_function(f_expr, x)

        # Add contributions from this quadrature point
        ke += p * np.outer(B, B) * J * w
        fe += N * f * J * w

    return ke, fe


# Section 11: Add point sources to global force vector
def add_point_sources(F, x_all, full_connectivity, nnpe, point_sources):
    """Distribute point sources to element nodes using shape functions."""
    for xp, P in point_sources:
        found = False

        # Find the element containing the point source
        for gdofs in full_connectivity:
            xL = x_all[gdofs[0]]
            xR = x_all[gdofs[-1]]

            if xL <= xp <= xR:
                # Convert physical position to reference coordinate
                xi = 2 * (xp - xL) / (xR - xL) - 1

                # Evaluate shape functions at point source
                N = shape_functions(xi, nnpe)

                # Add equivalent nodal loads
                for a, A in enumerate(gdofs):
                    F[A] += N[a] * P

                found = True
                break

        if not found:
            raise ValueError(f"Point source at x={xp} is outside the mesh.")

    return F


# Section 12: Assemble global stiffness matrix and force vector
def assemble(x_all, full_connectivity, nnpe, xi_q, w_q, p_expr, f_expr):
    """Assemble element matrices into the global FEM system."""
    num_nodes = len(x_all)

    K = np.zeros((num_nodes, num_nodes))
    F = np.zeros(num_nodes)

    # Loop through all elements
    for gdofs in full_connectivity:
        xe = x_all[np.array(gdofs, dtype=int)]

        # Calculate this element's stiffness matrix and force vector
        ke, fe = element_matrices(
            xe, nnpe, xi_q, w_q, p_expr, f_expr
        )

        # Add local contributions to global arrays
        for a, A in enumerate(gdofs):
            F[A] += fe[a]

            for b, B in enumerate(gdofs):
                K[A, B] += ke[a, b]

    return K, F


# Section 13: Apply natural boundary conditions
def apply_natural_bcs(F, x_end, p_expr, boundary_conditions):
    """Add natural boundary condition contributions to the force vector."""
    left_dof = int(np.argmin(x_end))
    right_dof = int(np.argmax(x_end))

    xL = x_end[left_dof]
    xR = x_end[right_dof]

    left_type, left_value = boundary_conditions[0]
    right_type, right_value = boundary_conditions[1]

    # Left boundary: negative contribution
    if left_type == "natural":
        F[left_dof] -= evaluate_function(p_expr, xL) * left_value

    # Right boundary: positive contribution
    if right_type == "natural":
        F[right_dof] += evaluate_function(p_expr, xR) * right_value

    return F



# Section 14: Partition and solve the FEM system
def solve_partitioned(K, F, essential_dofs, prescribed_values):
    """Solve for free DOFs while enforcing essential boundary conditions."""
    num_nodes = len(F)

    essential = np.array(essential_dofs, dtype=int)
    free = np.setdiff1d(np.arange(num_nodes), essential)

    if len(essential) == 0:
        raise ValueError("At least one essential boundary condition is required.")

    # Initialize solution and assign prescribed values
    d = np.zeros(num_nodes)
    d[essential] = prescribed_values

    # Extract partitions of the global stiffness matrix
    Kff = K[np.ix_(free, free)]
    Kfe = K[np.ix_(free, essential)]

    # Solve for unknown nodal values
    if len(free) > 0:
        rhs = F[free] - Kfe @ d[essential]

        try:
            d[free] = np.linalg.solve(Kff, rhs)
        except np.linalg.LinAlgError as exc:
            raise ValueError("FEM system is singular or cannot be solved.") from exc

    return d


# Section 16: Recover solution derivatives at element endpoints
def recover_end_derivatives(x_all, full_connectivity, nnpe, d):
    """Calculate du/dx at the left and right ends of each element."""
    element_derivatives = []

    # Loop through all elements
    for gdofs in full_connectivity:
        indices = np.array(gdofs, dtype=int)

        # Coordinates and solution values for this element
        xe = x_all[indices]
        de = d[indices]

        derivatives = []

        # Evaluate derivative at the left and right endpoints
        for xi in (-1.0, 1.0):
            dN_dxi = shape_derivatives(xi, nnpe)

            J = dN_dxi @ xe

            if J <= 0:
                raise ValueError("Element Jacobian must be positive.")

            B = dN_dxi / J

            dudx = B @ de
            derivatives.append(float(dudx))

        element_derivatives.append(derivatives)

    return element_derivatives


# Section 17: Write FEM results to output files
def write_outputs(nodal_solution, reactions, element_derivatives):
    """Write the FEM results as Python lists in text files."""
    Path("nodal solution.txt").write_text(repr(nodal_solution))
    Path("reactions.txt").write_text(repr(reactions))
    Path("element derivatives.txt").write_text(repr(element_derivatives))

# MAIN function
def main():

    # Section 3: Read the eight input files
    x_end = read_literal("nodal coordinates.txt")
    end_connectivity = read_literal("connectivity array.txt")
    nnpe = read_literal("nodes per element.txt")
    nq = read_literal("num quadrature points.txt")
    p_expr = read_literal("p function.txt")
    f_expr = read_literal("f function.txt")
    point_sources = read_literal("point sources.txt")
    boundary_conditions = read_literal("boundary conditions.txt")

    # Section 21: Validate input settings
    validate_inputs(
        x_end, end_connectivity, nnpe, nq,
        p_expr, f_expr, point_sources, boundary_conditions
    )

    # Section 5: Build computational mesh
    x_all, full_connectivity = build_computational_mesh(
        x_end, end_connectivity, nnpe
    )

    # Section 8: Gauss quadrature
    xi_q, w_q = gauss_rule(nq)

    # Assemble global stiffness matrix and distributed force vector
    K, F = assemble(
        x_all, full_connectivity, nnpe,
        xi_q, w_q, p_expr, f_expr
    )

    # Add point sources
    F = add_point_sources(
        F, x_all, full_connectivity, nnpe, point_sources
    )

    # Apply natural boundary conditions
    F = apply_natural_bcs(
        F, x_end, p_expr, boundary_conditions
    )

    # Identify essential boundary conditions
    left_dof = int(np.argmin(x_end))
    right_dof = int(np.argmax(x_end))

    essential_dofs = []
    prescribed_values = []

    for dof, bc in zip(
        [left_dof, right_dof], boundary_conditions
    ):
        bc_type, bc_value = bc

        if bc_type == "essential":
            essential_dofs.append(dof)
            prescribed_values.append(bc_value)

    # Solve
    d = solve_partitioned(
        K, F, essential_dofs, prescribed_values
    )

    # Calculate reactions
    R = K @ d - F

    # Recover derivatives at element endpoints
    element_derivatives = recover_end_derivatives(
        x_all, full_connectivity, nnpe, d
    )

    # Prepare output arrays
    nodal_solution = [float(value) for value in d[:len(x_end)]]
    
    # Prepare reaction outputs
    left_type = boundary_conditions[0][0]
    right_type = boundary_conditions[1][0]

    reactions = [
        float(R[left_dof]) if left_type == "essential" else 0.0,
        float(R[right_dof]) if right_type == "essential" else 0.0
    ]

    # Write output files
    write_outputs(nodal_solution, reactions, element_derivatives)

    print("Nodal solution:", nodal_solution)
    print("Reactions:", reactions)
    print("Element derivatives:", element_derivatives)
    print("Output files written successfully.")


if __name__ == "__main__":
    main()
