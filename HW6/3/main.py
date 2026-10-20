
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

# helps build additional internal nodes for quadratic or cubic elements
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


# validations
def test_shape_functions():
    """Validate interpolation properties for all element orders."""
    for nnpe in (2, 3, 4):
        nodes = reference_nodes(nnpe)

        # Kronecker-delta property
        for j, xi in enumerate(nodes):
            expected = np.zeros(nnpe)
            expected[j] = 1.0

            np.testing.assert_allclose(
                shape_functions(xi, nnpe),
                expected,
                atol=1e-12
            )

        # Partition of unity and derivative sum
        for xi in np.linspace(-1.0, 1.0, 21):
            N = shape_functions(xi, nnpe)
            dN = shape_derivatives(xi, nnpe)

            np.testing.assert_allclose(
                np.sum(N), 1.0, atol=1e-12
            )

            np.testing.assert_allclose(
                np.sum(dN), 0.0, atol=1e-12
            )

            assert np.all(np.isfinite(N))
            assert np.all(np.isfinite(dN))

        print(f"nnpe = {nnpe}: All tests passed!")


# MAIN function
def main():

    # Step 3: Read the eight input files
    x_end = read_literal("nodal coordinates.txt")
    end_connectivity = read_literal("connectivity array.txt")
    nnpe = read_literal("nodes per element.txt")
    nq = read_literal("num quadrature points.txt")
    p_expr = read_literal("p function.txt")
    f_expr = read_literal("f function.txt")
    point_sources = read_literal("point sources.txt")
    boundary_conditions = read_literal("boundary conditions.txt")

    # Step 3 part 2: Validate input settings
    if type(nnpe) is not int or nnpe not in (2, 3, 4):
        raise ValueError("Invalid nodes per element.")

    if type(nq) is not int or not 1 <= nq <= 5:
        raise ValueError("Invalid quadrature point count.")

    # Step 5: Build computational mesh
    x_all, full_connectivity = build_computational_mesh(
        x_end, end_connectivity, nnpe
    )

    # Temporary debugging output
    print("Computational coordinates:", x_all)
    print("Full connectivity:", full_connectivity)

    
    # Section 8: Gauss quadrature
    xi_q, w_q = gauss_rule(nq)

    # Temporary debugging output
    print("Gauss points:", xi_q)
    print("Gauss weights:", w_q)

    # Section 11: Test point source distribution
    F_test = np.zeros(len(x_all))

    # Apply a point source of magnitude 12 at x = 0.25
    test_sources = [[0.25, 12.0]]

    F_test = add_point_sources(
        F_test, x_all, full_connectivity, nnpe, test_sources
    )

    print("Point source force vector:")
    print(F_test)
    print("Total applied force:", np.sum(F_test))


if __name__ == "__main__":
    main()
