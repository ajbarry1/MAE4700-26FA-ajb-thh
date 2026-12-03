"""
mesh.py  -  Structured mesh of four-node quadrilateral (Q4) elements.
Report link: Section 2.6 (Interpolation) and Section 3.1 (Geometry).

Units: SI throughout (meters).

Node numbering (global): nodes are numbered row by row,
    node = j * (nx + 1) + i,   i = 0..nx along x,  j = 0..ny along y.

Element node order follows Bathe and Dvorkin [1] (counterclockwise,
starting at the corner with natural coordinates (+1, +1)):
    local node 1: (+1, +1)  -> top-right corner
    local node 2: (-1, +1)  -> top-left corner
    local node 3: (-1, -1)  -> bottom-left corner
    local node 4: (+1, -1)  -> bottom-right corner
"""
import numpy as np


def rect_mesh(Lx, Ly, nx, ny):
    """Make a rectangular plate mesh.

    Returns
    -------
    coords : (n_nodes, 2) array of node (x, y) positions [m]
    conn   : (n_elem, 4) array of global node numbers for each element,
             in the Bathe-Dvorkin local order listed above
    """
    if Lx <= 0 or Ly <= 0:
        raise ValueError("Plate dimensions must be positive.")
    if int(nx) != nx or int(ny) != ny or nx < 1 or ny < 1:
        raise ValueError("nx and ny must be positive integers.")

    xs = np.linspace(0.0, Lx, nx + 1)
    ys = np.linspace(0.0, Ly, ny + 1)
    X, Y = np.meshgrid(xs, ys)               # shape (ny+1, nx+1)
    coords = np.column_stack([X.ravel(), Y.ravel()])

    conn = np.zeros((nx * ny, 4), dtype=int)
    e = 0
    for j in range(ny):                      # element rows (bottom to top)
        for i in range(nx):                  # element columns (left to right)
            bl = j * (nx + 1) + i            # bottom-left node
            br = bl + 1                      # bottom-right node
            tl = bl + (nx + 1)               # top-left node
            tr = tl + 1                      # top-right node
            conn[e] = [tr, tl, bl, br]       # (+1,+1), (-1,+1), (-1,-1), (+1,-1)
            e += 1
    return coords, conn


def element_centers(coords, conn):
    """(n_elem, 2) array with the center point of each element."""
    return coords[conn].mean(axis=1)


def nodes_where(coords, condition):
    """Indices of nodes where condition(x, y) is True."""
    x, y = coords[:, 0], coords[:, 1]
    return np.where(condition(x, y))[0]
