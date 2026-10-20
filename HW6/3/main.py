
from ast import literal_eval
from pathlib import Path
import numpy as np

def read_literal(filename):
    """Read a Python literal from a text file."""
    return literal_eval(Path(filename).read_text().strip())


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


def reference_nodes(nnpe):
    """Return reference nodes on [-1, 1]."""
    if nnpe not in (2, 3, 4):
        raise ValueError("nnpe must be 2, 3, or 4.")

    return np.linspace(-1.0, 1.0, nnpe)


def shape_functions(xi, nnpe):
    """Evaluate Lagrange shape functions at xi."""
    nodes = reference_nodes(nnpe)
    N = np.ones(nnpe)

    for i in range(nnpe):
        for j in range(nnpe):
            if i != j:
                N[i] *= (xi - nodes[j]) / (nodes[i] - nodes[j])

    return N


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


def main():

    # Step 1: Read the eight input files
    x_end = read_literal("nodal coordinates.txt")
    end_connectivity = read_literal("connectivity array.txt")
    nnpe = read_literal("nodes per element.txt")
    nq = read_literal("num quadrature points.txt")
    p_expr = read_literal("p function.txt")
    f_expr = read_literal("f function.txt")
    point_sources = read_literal("point sources.txt")
    boundary_conditions = read_literal("boundary conditions.txt")

    # Step 2: Validate input settings
    if type(nnpe) is not int or nnpe not in (2, 3, 4):
        raise ValueError("Invalid nodes per element.")

    if type(nq) is not int or not 1 <= nq <= 5:
        raise ValueError("Invalid quadrature point count.")

    # Step 3: Build computational mesh
    x_all, full_connectivity = build_computational_mesh(
        x_end, end_connectivity, nnpe
    )

    # Temporary debugging output
    print("Computational coordinates:", x_all)
    print("Full connectivity:", full_connectivity)

    # Later steps will go here:
    # Step 4: Gauss quadrature
    # Step 5: Element matrices and global assembly
    # Step 6: Boundary conditions
    # Step 7: Partitioned linear solve
    # Step 8: Postprocessing and output files


if __name__ == "__main__":
    main()
