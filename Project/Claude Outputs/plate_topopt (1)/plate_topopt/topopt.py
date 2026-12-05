"""
topopt.py  -  SIMP topology optimization of a plate in bending.
Report link: Section 2.7 (optimization formulation) and Section 3 (setup).

Structure follows the 88-line code of Andreassen et al. (2011) [5], with the
plane-stress element replaced by the MITC4 plate element.

Each loop:
  1. filter the design variables x -> physical densities rho  (density filter)
  2. SIMP: element stiffness factor = Emin/E0 + rho^p (1 - Emin/E0)
  3. FEA: assemble K and solve K u = F for each load case
  4. compliance C = sum_k w_k F_k^T u_k and its sensitivities
  5. Optimality Criteria (OC) update with a move limit and bisection on lambda
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from mesh import rect_mesh, element_centers
from element import element_stiffness, element_pressure_load, bending_D, B_bending, \
    shape_functions, jacobian, surface_von_mises
from fea import element_dofs, assemble_uniform


class SquareChassis:
    """Square plate: motor pads at the corners, protected electronics rectangle and centered fixture.

    All lengths in meters, forces in newtons, moduli in pascals.
    """

    def __init__(self, L=0.200, t=0.002, n=80, pad=0.030, center=(0.100, 0.035),
                 E=60e9, nu=0.3, thrusts=((10, 10, 10, 10), (10, 5, 5, 5)),
                 weights=(0.5, 0.5), support=None):
        self.L, self.t, self.n, self.E, self.nu = L, t, n, E, nu
        self.pad = pad
        # A scalar center retains the original square-region interface.
        self.center_width, self.center_height = np.broadcast_to(center, (2,))
        self.coords, self.conn = rect_mesh(L, L, n, n)
        self.ne = self.conn.shape[0]
        self.ndof = 3 * self.coords.shape[0]
        self.edofs = element_dofs(self.conn)
        self.h = L / n
        self.area_e = self.h**2
        xc = element_centers(self.coords, self.conn)
        self.xc = xc

        # all elements are identical squares, so K_e0 is computed once (E = E0)
        xy0 = self.coords[self.conn[0]]
        self.Ke0, _, _ = element_stiffness(xy0, E, nu, t)

        # passive solid regions: four corner motor pads and the center rectangle
        x, y = xc[:, 0], xc[:, 1]
        self.pad_elems = []
        for cx, cy in [(0, 0), (L, 0), (L, L), (0, L)]:          # motors 1..4
            in_pad = (np.abs(x - cx) < pad) & (np.abs(y - cy) < pad)
            self.pad_elems.append(np.where(in_pad)[0])
        in_center = (np.abs(x - L / 2) < self.center_width / 2) & (np.abs(y - L / 2) < self.center_height / 2)
        self.center_elems = np.where(in_center)[0]
        self.passive = np.zeros(self.ne, dtype=bool)
        for pe in self.pad_elems:
            self.passive[pe] = True
        self.passive[self.center_elems] = True

        # Omitting support reproduces the historical full-rectangle clamp.
        footprint = center if support is None else support
        self.support_size = np.broadcast_to(footprint, (2,))
        if not np.all((self.support_size > 0) & (self.support_size <= [self.center_width, self.center_height])):
            raise ValueError("Support must fit inside the protected electronics rectangle.")
        X, Y = self.coords[:, 0], self.coords[:, 1]
        tol = 1e-9
        cnodes = np.where((np.abs(X - L / 2) <= self.support_size[0] / 2 + tol) &
                          (np.abs(Y - L / 2) <= self.support_size[1] / 2 + tol))[0]
        if not cnodes.size:
            raise ValueError("Mesh has no node inside the support footprint.")
        self.fixed = np.concatenate([3 * cnodes, 3 * cnodes + 1, 3 * cnodes + 2])
        self.free = np.setdiff1d(np.arange(self.ndof), self.fixed)

        # load cases: each motor's thrust spread evenly over its pad (as a pressure)
        self.weights = np.asarray(weights, float)
        self.F = []
        for case in thrusts:
            Fk = np.zeros(self.ndof)
            for T, elems in zip(case, self.pad_elems):
                q = T / (len(elems) * self.area_e)
                for e in elems:
                    Fk[self.edofs[e]] += element_pressure_load(self.coords[self.conn[e]], q)
            self.F.append(Fk)
        self.thrusts = thrusts

    # -- FEA for a given set of stiffness factors --------------------------------
    def solve(self, factors):
        K = assemble_uniform(self.Ke0, self.edofs, factors, self.ndof)
        Kff = K[self.free][:, self.free].tocsc()
        lu = spla.splu(Kff)                       # factorize once, reuse for each load case
        U = []
        for Fk in self.F:
            u = np.zeros(self.ndof)
            u[self.free] = lu.solve(Fk[self.free])
            U.append(u)
        return U, K

    def element_energy(self, u):
        """u_e^T K_e0 u_e for every element (strain energy x 2 if the element were solid)."""
        ue = u[self.edofs]
        return np.einsum("ij,jk,ik->i", ue, self.Ke0, ue)

    def stress(self, u, rho=None):
        """Surface von Mises stress [Pa] at each element center.
        Uses the solid-material stress (strain of the solution x solid material)."""
        _, dNdn = shape_functions(0.0, 0.0)
        J, _ = jacobian(self.coords[self.conn[0]], dNdn)
        Bb = B_bending(np.linalg.solve(J, dNdn))
        M = (bending_D(self.E, self.nu, self.t) @ Bb @ u[self.edofs].T).T
        return surface_von_mises(M, self.t)


def density_filter(chassis, rmin):
    """Sparse filter matrix H with H_ei = max(0, rmin - distance), and its row sums."""
    tree = cKDTree(chassis.xc)
    pairs = tree.query_pairs(rmin, output_type="ndarray")
    d = np.linalg.norm(chassis.xc[pairs[:, 0]] - chassis.xc[pairs[:, 1]], axis=1)
    w = rmin - d
    ne = chassis.ne
    rows = np.concatenate([pairs[:, 0], pairs[:, 1], np.arange(ne)])
    cols = np.concatenate([pairs[:, 1], pairs[:, 0], np.arange(ne)])
    vals = np.concatenate([w, w, np.full(ne, rmin)])
    H = sp.coo_matrix((vals, (rows, cols)), shape=(ne, ne)).tocsr()
    Hs = np.asarray(H.sum(axis=1)).ravel()
    return H, Hs


def compliance_and_sensitivity(chassis, x, H, Hs, p=3.0, Emin_ratio=1e-9):
    """Compliance C and dC/dx for design variables x (all steps of Section 2.7)."""
    rho = (H @ x) / Hs                            # filtered (physical) densities
    rho[chassis.passive] = 1.0                    # passive regions are always solid
    factors = Emin_ratio + rho**p * (1 - Emin_ratio)
    U, _ = chassis.solve(factors)
    C = 0.0
    dC_drho = np.zeros(chassis.ne)
    for wk, Fk, u in zip(chassis.weights, chassis.F, U):
        ce = chassis.element_energy(u)
        C += wk * Fk @ u
        dC_drho += -wk * p * rho**(p - 1) * (1 - Emin_ratio) * ce
    dC_drho[chassis.passive] = 0.0               # fixed densities do not change
    dC_dx = H.T @ (dC_drho / Hs)                  # chain rule through the filter
    return C, dC_dx, rho, U


def volume(chassis, x, H, Hs):
    rho = (H @ x) / Hs
    rho[chassis.passive] = 1.0
    return rho.mean()                             # equal-area elements: mean density


def mirror_average(field, n):
    """Mean derivative in each orbit of elements reflected about the two midlines."""
    grid = field.reshape(n, n)
    pair = (grid + grid[:, ::-1]) / 2
    return ((pair + pair[::-1, :]) / 2).ravel()


def optimize(chassis, volfrac=0.3, p=3.0, rmin=None, move=0.2, max_iter=200,
             tol=0.01, Emin_ratio=1e-9, verbose=True, start_full=False, shrink=0.02,
             keep_snapshots=False, mirror_symmetry=False):
    """Run SIMP with OC updates. Returns final densities and the iteration history.

    start_full = True starts from a completely solid plate and lowers the material
    target by `shrink` each iteration until it reaches volfrac ("volume continuation").
    This shows material being removed step by step; the final design is found the same way.
    keep_snapshots = True stores the physical densities at every iteration.
    """
    if rmin is None:
        rmin = 3.0 * chassis.h
    H, Hs = density_filter(chassis, rmin)
    passive_frac = chassis.passive.mean()
    if volfrac <= passive_frac:
        raise ValueError(f"Volume fraction {volfrac} is less than the fixed solid "
                         f"regions ({passive_frac:.3f}); the problem is infeasible.")

    design = ~chassis.passive
    x = np.full(chassis.ne, volfrac)
    x[chassis.passive] = 1.0
    if start_full:
        x[design] = 1.0                           # begin with a solid plate
    else:
        # start from a uniform design that meets the volume target
        x[design] = (volfrac * chassis.ne - chassis.passive.sum()) / design.sum()
    snapshots = []

    dV_drho = np.ones(chassis.ne)
    dV_drho[chassis.passive] = 0.0
    dV_dx = H.T @ (dV_drho / Hs)
    if mirror_symmetry:
        if not np.array_equal(chassis.passive, mirror_average(chassis.passive.astype(float), chassis.n)):
            raise ValueError("Mirror symmetry requires symmetric passive regions.")
        dV_dx = mirror_average(dV_dx, chassis.n)

    history = []
    for it in range(1, max_iter + 1):
        C, dC_dx, rho, U = compliance_and_sensitivity(chassis, x, H, Hs, p, Emin_ratio)
        if mirror_symmetry:
            # For tied variables the OC ratio uses group sums; the common group
            # size cancels when both objective and volume derivatives are averaged.
            dC_dx = mirror_average(dC_dx, chassis.n)
        if keep_snapshots:
            snapshots.append((it - 1, rho.copy(), rho.mean()))
        target = max(volfrac, 1.0 - shrink * it) if start_full else volfrac

        # Optimality Criteria update: bisection on lambda to hit the volume target
        l1, l2 = 1e-12, 1e12
        xd, dc, dv = x[design], np.minimum(dC_dx[design], 0.0), np.maximum(dV_dx[design], 1e-12)
        while (l2 - l1) / (l1 + l2) > 1e-6:
            lmid = np.sqrt(l1 * l2)
            xnew_d = np.clip(xd * np.sqrt(-dc / (lmid * dv)),
                             np.maximum(0.0, xd - move), np.minimum(1.0, xd + move))
            xtrial = x.copy(); xtrial[design] = xnew_d
            if volume(chassis, xtrial, H, Hs) > target:
                l1 = lmid
            else:
                l2 = lmid
        change = np.abs(xnew_d - xd).max()
        x[design] = xnew_d
        vol = volume(chassis, x, H, Hs)
        history.append((it, C, vol, change))
        if verbose and (it % 10 == 0 or it == 1):
            print(f"  it {it:3d}   C = {C:.4e} N*m   volume = {vol:.4f}   change = {change:.4f}")
        if change < tol and target == volfrac:
            break

    C, _, rho, U = compliance_and_sensitivity(chassis, x, H, Hs, p, Emin_ratio)
    if keep_snapshots:
        snapshots.append((len(history), rho.copy(), rho.mean()))
    return {"x": x, "rho": rho, "U": U, "C": C, "history": np.array(history),
            "rmin": rmin, "volfrac": volfrac, "iterations": len(history),
            "snapshots": snapshots}


def finite_difference_check(n=16, volfrac=0.4, step=1e-6, n_check=6, seed=0):
    """Compare analytical dC/dx with central finite differences (full re-solves).
    Returns a list of (element, analytical, finite difference, relative error)."""
    ch = SquareChassis(n=n)
    rng = np.random.default_rng(seed)
    H, Hs = density_filter(ch, 2.5 * ch.h)
    x = np.clip(volfrac + 0.2 * rng.standard_normal(ch.ne), 0.1, 0.9)
    x[ch.passive] = 1.0
    _, dC, _, _ = compliance_and_sensitivity(ch, x, H, Hs)
    design = np.where(~ch.passive)[0]
    rows = []
    for e in rng.choice(design, n_check, replace=False):
        xp, xm = x.copy(), x.copy()
        xp[e] += step; xm[e] -= step
        Cp, _, _, _ = compliance_and_sensitivity(ch, xp, H, Hs)
        Cm, _, _, _ = compliance_and_sensitivity(ch, xm, H, Hs)
        fd = (Cp - Cm) / (2 * step)
        rows.append((int(e), dC[e], fd, abs(dC[e] - fd) / abs(fd)))
    return rows


def x_plate_mask(chassis, volfrac):
    """Baseline design: straight arms along the diagonals plus the fixed regions,
    with arm width chosen so the material fraction matches volfrac."""
    x, y, L = chassis.xc[:, 0], chassis.xc[:, 1], chassis.L
    d1 = np.abs(x - y) / np.sqrt(2)
    d2 = np.abs(x + y - L) / np.sqrt(2)
    lo, hi = 0.0, L
    for _ in range(60):
        half = 0.5 * (lo + hi)
        mask = (np.minimum(d1, d2) <= half) | chassis.passive
        if mask.mean() > volfrac:
            hi = half
        else:
            lo = half
    # use the slightly wider arm so the baseline never has LESS material than the target
    mask = (np.minimum(d1, d2) <= hi) | chassis.passive
    return mask.astype(float), 2 * hi
