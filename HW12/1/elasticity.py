"""Small-strain isotropic elasticity with linear triangular or bilinear quad elements."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def constitutive(materials, analysis):
    young, nu = np.asarray(materials, dtype=float).T
    if analysis == "plane_stress":
        diag = young / (1 - nu**2)
        cross = diag * nu
    elif analysis == "plane_strain":
        scale = young / ((1 + nu) * (1 - 2 * nu))
        diag, cross = scale * (1 - nu), scale * nu
    else:
        raise ValueError(f"Unknown analysis type: {analysis}")
    matrix = np.zeros((len(young), 3, 3))
    matrix[:, 0, 0] = matrix[:, 1, 1] = diag
    matrix[:, 0, 1] = matrix[:, 1, 0] = cross
    matrix[:, 2, 2] = young / (2 * (1 + nu))
    return matrix


def strain_matrix(vertices, xi, eta):
    if vertices.shape[1] == 3:
        derivatives = np.array([[-1, -1], [1, 0], [0, 1]])
    else:
        derivatives = 0.25 * np.array([
            [eta - 1, xi - 1], [1 - eta, -1 - xi],
            [1 + eta, 1 + xi], [-1 - eta, 1 - xi]])
    jacobian = vertices.transpose(0, 2, 1) @ derivatives
    det = np.linalg.det(jacobian)
    if np.any(det <= 0):
        raise ValueError("Elements require a positive Jacobian.")
    grad = derivatives @ np.linalg.inv(jacobian)
    B = np.zeros((len(vertices), 3, 2 * vertices.shape[1]))
    B[:, 0, 0::2] = B[:, 2, 1::2] = grad[:, :, 0]
    B[:, 1, 1::2] = B[:, 2, 0::2] = grad[:, :, 1]
    return B, det


def solve(nodes, elements, materials, analysis, nodal_forces, tractions, boundary):
    nodes = np.asarray(nodes, dtype=float)
    elements = np.asarray(elements, dtype=int)
    vertices = nodes[elements]
    D = constitutive(materials, analysis)
    dofs = (2 * elements[:, :, None] + np.arange(2)).reshape(len(elements), -1)
    count = elements.shape[1]
    if count == 3:
        points = [(1/3, 1/3, 0.5)]
    elif count == 4:
        g = 1 / np.sqrt(3)
        points = [(xi, eta, 1) for xi in (-g, g) for eta in (-g, g)]
    else:
        raise ValueError("Expected T3 or Q4 connectivity.")
    local = np.zeros((len(elements), 2 * count, 2 * count))
    for xi, eta, weight in points:
        B, det = strain_matrix(vertices, xi, eta)
        local += (B.transpose(0, 2, 1) @ D @ B) * (weight * det[:, None, None])
    rows = np.broadcast_to(dofs[:, :, None], local.shape)
    cols = np.broadcast_to(dofs[:, None, :], local.shape)
    K = coo_matrix((local.ravel(), (rows.ravel(), cols.ravel())),
                   shape=(nodes.size, nodes.size)).tocsr()
    force = np.array(nodal_forces, dtype=float, copy=True)
    for i, j, tx, ty in tractions:
        edge_load = 0.5 * np.linalg.norm(nodes[j] - nodes[i]) * np.array([tx, ty])
        force[[i, j]] += edge_load
    force = force.ravel()
    displacement = np.array(boundary, dtype=float, copy=True).ravel()
    free = np.isnan(displacement)
    if free.any():
        rhs = force[free] - K[free][:, ~free] @ displacement[~free]
        displacement[free] = spsolve(K[free][:, free], rhs)
    internal = K @ displacement
    reactions = internal - force
    reactions[free] = 0
    B, _ = strain_matrix(vertices, 0, 0)
    stress = (D @ B @ displacement[dofs, None])[:, :, 0]
    xx, yy, xy = stress.T
    zz = np.asarray(materials)[:, 1] * (xx + yy) if analysis == "plane_strain" else 0
    vm = np.sqrt(((xx - yy)**2 + (yy - zz)**2 + (zz - xx)**2) / 2 + 3 * xy**2)
    return (displacement.reshape(-1, 2), reactions.reshape(-1, 2),
            np.column_stack((stress, vm)), 0.5 * displacement @ internal)

