"""
fea.py  -  Global assembly, loads, boundary conditions and solution.
Report link: Section 2.4 (BCs) and 2.6 (Assembly and Solution).

Global DOF numbering: node n has DOFs [3n, 3n+1, 3n+2] = [w, theta_x, theta_y].
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from element import element_stiffness, element_pressure_load


def element_dofs(conn):
    """(n_elem, 12) global DOF numbers for each element (w, tx, ty per node)."""
    d = np.zeros((conn.shape[0], 12), dtype=int)
    for k in range(3):
        d[:, k::3] = 3 * conn + k
    return d


def assemble_stiffness(coords, conn, E, nu, t, shear="mitc4", factors=None):
    """K = sum over elements of K_e placed in the global matrix (Modules 1 and 2).

    factors : optional (n_elem,) multipliers on each K_e (used by SIMP).
    Returns a sparse matrix K (n_dof x n_dof).
    """
    n_dof = 3 * coords.shape[0]
    edofs = element_dofs(conn)
    rows, cols, vals = [], [], []
    for e, nodes in enumerate(conn):
        Ke, _, _ = element_stiffness(coords[nodes], E, nu, t, shear)
        if factors is not None:
            Ke = factors[e] * Ke
        rows.append(np.repeat(edofs[e], 12))
        cols.append(np.tile(edofs[e], 12))
        vals.append(Ke.ravel())
    K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(n_dof, n_dof)).tocsr()   # repeated entries are summed
    return K


def assemble_uniform(Ke0, edofs, factors, n_dof):
    """Fast assembly when every element has the same K_e0 (uniform rectangular mesh).
    K = sum_e factors[e] * K_e0. Used inside the optimization loop."""
    rows = np.repeat(edofs, 12, axis=1).ravel()
    cols = np.tile(edofs, (1, 12)).ravel()
    vals = (factors[:, None] * Ke0.ravel()[None, :]).ravel()
    return sp.coo_matrix((vals, (rows, cols)), shape=(n_dof, n_dof)).tocsr()


def pressure_load(coords, conn, q, elements=None):
    """Global load vector F from a uniform pressure q [Pa] on the chosen elements."""
    F = np.zeros(3 * coords.shape[0])
    edofs = element_dofs(conn)
    elems = range(conn.shape[0]) if elements is None else elements
    for e in elems:
        F[edofs[e]] += element_pressure_load(coords[conn[e]], q)
    return F


def edge_line_load(coords, edge_nodes, total_force, along=1):
    """Uniform transverse line load along a straight edge, total = total_force [N].

    Consistent load for linear edges: each edge segment of length h carries
    q_l * h, split half to each of its two end nodes (q_l = total / edge length).
    along : 0 if the edge runs along x, 1 if it runs along y
    """
    F = np.zeros(3 * coords.shape[0])
    nodes = np.asarray(edge_nodes)
    nodes = nodes[np.argsort(coords[nodes, along])]
    s = coords[nodes, along]
    q_l = total_force / (s[-1] - s[0])
    for a, b, h in zip(nodes[:-1], nodes[1:], np.diff(s)):
        F[3 * a] += q_l * h / 2
        F[3 * b] += q_l * h / 2
    return F


def solve(K, F, fixed_dofs):
    """Solve K u = F with the fixed DOFs set to zero.

    Steps (Module 2 workflow):
      1. keep only the free DOFs:   K_ff u_f = F_f
      2. solve with a sparse direct solver (SciPy spsolve)
      3. reactions at fixed DOFs:   R = K u - F
    Returns u, R, and a small dict of checks.
    """
    n = K.shape[0]
    fixed = np.unique(np.asarray(fixed_dofs, dtype=int))
    free = np.setdiff1d(np.arange(n), fixed)
    Kff = K[free][:, free].tocsc()
    u = np.zeros(n)
    u[free] = spla.spsolve(Kff, F[free])
    if not np.all(np.isfinite(u)):
        raise RuntimeError("Solution is not finite: the plate is probably not "
                           "held well enough (check the supports).")
    R = K @ u - F
    resid = np.linalg.norm(Kff @ u[free] - F[free])
    scale = spla.norm(Kff) * np.linalg.norm(u[free]) + np.linalg.norm(F[free])
    checks = {"relative_residual": resid / scale if scale > 0 else 0.0,
              "compliance": F @ u,
              "strain_energy_x2": u @ (K @ u)}
    return u, R, checks
