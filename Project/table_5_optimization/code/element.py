"""
element.py  -  Four-node Reissner-Mindlin plate element with MITC4 shear.
Report link: Sections 2.1, 2.2 and 2.6.

Sign convention (same as the report):
    u_x = -z * theta_x,   u_y = -z * theta_y,   u_z = w
    curvature   kappa = [ d(theta_x)/dx,  d(theta_y)/dy,  d(theta_x)/dy + d(theta_y)/dx ]
    shear strain gamma = [ dw/dx - theta_x,  dw/dy - theta_y ]

DOFs at each node, in this order: [w, theta_x, theta_y]
Element DOF vector q_e (12 entries): [w1, tx1, ty1, w2, tx2, ty2, w3, tx3, ty3, w4, tx4, ty4]

Natural (parent) coordinates of the 4 nodes, Bathe-Dvorkin order:
    node 1 (+1,+1), node 2 (-1,+1), node 3 (-1,-1), node 4 (+1,-1)
"""
import numpy as np

# Natural coordinates of the four nodes (Bathe and Dvorkin order)
XI_NODES = np.array([1.0, -1.0, -1.0, 1.0])
ETA_NODES = np.array([1.0, 1.0, -1.0, -1.0])

# 2 x 2 Gauss quadrature points and weights (Module 6)
_g = 1.0 / np.sqrt(3.0)
GAUSS_PTS = [(-_g, -_g), (_g, -_g), (_g, _g), (-_g, _g)]
GAUSS_WTS = [1.0, 1.0, 1.0, 1.0]

# MITC4 tying points: midpoints of the four element edges
TYING_A = (0.0, 1.0)    # top edge     -> used for gamma_xi
TYING_C = (0.0, -1.0)   # bottom edge  -> used for gamma_xi
TYING_D = (1.0, 0.0)    # right edge   -> used for gamma_eta
TYING_B = (-1.0, 0.0)   # left edge    -> used for gamma_eta


# ---------------------------------------------------------------------------
# Shape functions and mapping (Module 6)
# ---------------------------------------------------------------------------
def shape_functions(xi, eta):
    """Q4 shape functions N_i = 1/4 (1 + xi_i xi)(1 + eta_i eta).

    Returns
    -------
    N    : (4,)   shape function values
    dNdn : (2, 4) derivatives; row 0 = dN/dxi, row 1 = dN/deta
    """
    N = 0.25 * (1 + XI_NODES * xi) * (1 + ETA_NODES * eta)
    dN_dxi = 0.25 * XI_NODES * (1 + ETA_NODES * eta)
    dN_deta = 0.25 * ETA_NODES * (1 + XI_NODES * xi)
    return N, np.vstack([dN_dxi, dN_deta])


def jacobian(xy, dNdn):
    """Jacobian J = [[dx/dxi, dy/dxi], [dx/deta, dy/deta]] (Module 6 form).

    xy : (4, 2) node coordinates of the element
    """
    J = dNdn @ xy
    detJ = np.linalg.det(J)
    if detJ <= 0:
        raise ValueError("Element is inverted or degenerate (det J <= 0). "
                         "Check node order and geometry.")
    return J, detJ


# ---------------------------------------------------------------------------
# Material matrices (Section 2.2)
# ---------------------------------------------------------------------------
def bending_D(E, nu, t):
    """D_b = t^3/12 * (Module 7 plane-stress matrix).  Units: N*m."""
    if E <= 0 or t <= 0 or not (-1.0 < nu < 0.5):
        raise ValueError("Need E > 0, t > 0 and -1 < nu < 0.5.")
    Dps = E / (1 - nu**2) * np.array([[1, nu, 0],
                                      [nu, 1, 0],
                                      [0, 0, (1 - nu) / 2]])
    return t**3 / 12.0 * Dps


def shear_D(E, nu, t, ks=5.0 / 6.0):
    """D_s = ks * G * t * I.  Units: N/m.  ks = 5/6 shear correction factor."""
    G = E / (2 * (1 + nu))
    return ks * G * t * np.eye(2)


# ---------------------------------------------------------------------------
# Strain operators (Section 2.6)
# ---------------------------------------------------------------------------
def B_bending(dNdx):
    """3 x 12 bending operator: kappa = B_b q_e.

    dNdx : (2, 4) Cartesian derivatives; row 0 = dN/dx, row 1 = dN/dy
    The w columns are zero because curvature only uses the rotations.
    """
    B = np.zeros((3, 12))
    for i in range(4):
        c = 3 * i
        B[0, c + 1] = dNdx[0, i]                # kappa_x  = d(theta_x)/dx
        B[1, c + 2] = dNdx[1, i]                # kappa_y  = d(theta_y)/dy
        B[2, c + 1] = dNdx[1, i]                # kappa_xy = d(theta_x)/dy
        B[2, c + 2] = dNdx[0, i]                #          + d(theta_y)/dx
    return B


def B_shear_plain(N, dNdx):
    """2 x 12 shear operator taken directly from the Q4 fields.
    This version LOCKS for thin plates. Kept only to demonstrate locking."""
    B = np.zeros((2, 12))
    for i in range(4):
        c = 3 * i
        B[0, c] = dNdx[0, i]                    # gamma_x = dw/dx - theta_x
        B[0, c + 1] = -N[i]
        B[1, c] = dNdx[1, i]                    # gamma_y = dw/dy - theta_y
        B[1, c + 2] = -N[i]
    return B


def _covariant_shear_rows(xy, xi, eta):
    """Rows giving the covariant shear strains gamma_xi and gamma_eta at (xi, eta).

    gamma_xi  = dw/dxi  - (theta_x dx/dxi  + theta_y dy/dxi)
    gamma_eta = dw/deta - (theta_x dx/deta + theta_y dy/deta)
    """
    N, dNdn = shape_functions(xi, eta)
    J, _ = jacobian(xy, dNdn)
    g_xi = np.zeros(12)
    g_eta = np.zeros(12)
    for i in range(4):
        c = 3 * i
        g_xi[c] = dNdn[0, i]
        g_xi[c + 1] = -N[i] * J[0, 0]           # dx/dxi
        g_xi[c + 2] = -N[i] * J[0, 1]           # dy/dxi
        g_eta[c] = dNdn[1, i]
        g_eta[c + 1] = -N[i] * J[1, 0]          # dx/deta
        g_eta[c + 2] = -N[i] * J[1, 1]          # dy/deta
    return g_xi, g_eta


def B_shear_mitc4(xy, xi, eta, J):
    """2 x 12 MITC4 assumed-shear operator at (xi, eta) [Bathe and Dvorkin 1985].

    1. Evaluate the covariant shear strains only at the edge midpoints A, B, C, D.
    2. Interpolate linearly:
         gamma_xi  = 1/2 (1 + eta) gamma_xi^A  + 1/2 (1 - eta) gamma_xi^C
         gamma_eta = 1/2 (1 + xi)  gamma_eta^D + 1/2 (1 - xi)  gamma_eta^B
    3. Convert to Cartesian components: [gamma_x, gamma_y] = J^-1 [gamma_xi, gamma_eta]
    """
    gA, _ = _covariant_shear_rows(xy, *TYING_A)
    gC, _ = _covariant_shear_rows(xy, *TYING_C)
    _, gD = _covariant_shear_rows(xy, *TYING_D)
    _, gB = _covariant_shear_rows(xy, *TYING_B)
    G_xi = 0.5 * (1 + eta) * gA + 0.5 * (1 - eta) * gC
    G_eta = 0.5 * (1 + xi) * gD + 0.5 * (1 - xi) * gB
    return np.linalg.solve(J, np.vstack([G_xi, G_eta]))


# ---------------------------------------------------------------------------
# Element stiffness and loads (Section 2.6)
# ---------------------------------------------------------------------------
def element_stiffness(xy, E, nu, t, shear="mitc4"):
    """12 x 12 element stiffness, K_e = K_b + K_s, with 2 x 2 Gauss quadrature.

    shear = "mitc4" (default, locking-free) or "plain" (locks; for comparison only)
    Returns K_e, K_b, K_s
    """
    Db = bending_D(E, nu, t)
    Ds = shear_D(E, nu, t)
    Kb = np.zeros((12, 12))
    Ks = np.zeros((12, 12))
    for (xi, eta), wg in zip(GAUSS_PTS, GAUSS_WTS):
        N, dNdn = shape_functions(xi, eta)
        J, detJ = jacobian(xy, dNdn)
        dNdx = np.linalg.solve(J, dNdn)          # [dN/dx; dN/dy]
        Bb = B_bending(dNdx)
        if shear == "mitc4":
            Bs = B_shear_mitc4(xy, xi, eta, J)
        elif shear == "plain":
            Bs = B_shear_plain(N, dNdx)
        else:
            raise ValueError("shear must be 'mitc4' or 'plain'")
        Kb += Bb.T @ Db @ Bb * detJ * wg
        Ks += Bs.T @ Ds @ Bs * detJ * wg
    return Kb + Ks, Kb, Ks


def element_pressure_load(xy, q):
    """Consistent load vector (12,) for a uniform pressure q [Pa] on the element.
    Only the w DOFs receive load: f_w,i = integral of N_i q dA."""
    f = np.zeros(12)
    for (xi, eta), wg in zip(GAUSS_PTS, GAUSS_WTS):
        N, dNdn = shape_functions(xi, eta)
        _, detJ = jacobian(xy, dNdn)
        f[0::3] += N * q * detJ * wg
    return f


def element_moments(xy, qe, E, nu, t, xi=0.0, eta=0.0):
    """Bending moments M = D_b B_b q_e [N*m/m] at a point (default: element center)."""
    N, dNdn = shape_functions(xi, eta)
    J, _ = jacobian(xy, dNdn)
    dNdx = np.linalg.solve(J, dNdn)
    return bending_D(E, nu, t) @ B_bending(dNdx) @ qe


def surface_von_mises(M, t):
    """Surface bending stress sigma = 6 M / t^2, then von Mises (Module 7). [Pa]
    M can be (3,) or (n, 3)."""
    M = np.atleast_2d(M)
    s = 6.0 * M / t**2
    sxx, syy, sxy = s[:, 0], s[:, 1], s[:, 2]
    return np.sqrt(sxx**2 - sxx * syy + syy**2 + 3 * sxy**2)
