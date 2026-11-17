"""2D steady conduction: T3/Q4 elements, convection, nodal sources.
Use consistent units. Required raw-list input files must be beside main.py.
"""
import ast
from pathlib import Path 
import numpy as np


def read_list(folder, name):
    value = ast.literal_eval((folder / name).read_text())
    if not isinstance(value, list):
        raise ValueError(f'{name} must contain a raw Python list.')
    return value


def shape(nen, xi, eta):
    if nen == 3:
        return (np.array([1-xi-eta, xi, eta]),
                np.array([[-1., 1., 0.], [-1., 0., 1.]]))
    sx = np.array([-1., 1., 1., -1.])
    sy = np.array([-1., -1., 1., 1.])
    N = (1+sx*xi)*(1+sy*eta)/4
    D = np.array([sx*(1+sy*eta), sy*(1+sx*xi)])/4
    return N, D


def gradient(xy, nen, xi, eta):
    N, D = shape(nen, xi, eta)
    J = D @ xy
    det = np.linalg.det(J)
    if det <= 0:
        raise ValueError('Elements must be nondegenerate and counterclockwise.')
    return N, np.linalg.solve(J, D), det


def solve(folder):
    folder = Path(folder)
    names = ['nodal coordinates.txt', 'connectivity array.txt',
             'problem parameters.txt', 'essential BCs.txt',
             'convection BCs.txt', 'point sources.txt']
    coords, conn, conductivity, bc, convection, sources = [
        read_list(folder, name) for name in names]
    xy = np.asarray(coords, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) < 3:
        raise ValueError('Coordinates must be an n-by-2 list.')
    n = len(xy)
    if not conn or len(conn[0]) not in (3, 4):
        raise ValueError('Use a nonempty mesh of T3 or Q4 elements.')
    nen = len(conn[0])
    if any(len(e) != nen or len(set(e)) != nen or
           any(type(i) is not int or not 0 <= i < n for i in e) for e in conn):
        raise ValueError('Connectivity must contain valid, distinct integer nodes.')
    conn = np.asarray(conn, dtype=int)
    kappa = np.asarray(conductivity, dtype=float)
    source = np.asarray(sources, dtype=float)
    if kappa.shape != (len(conn),) or np.any(kappa <= 0):
        raise ValueError('Supply one positive conductivity per element.')
    if len(bc) != n or source.shape != (n,):
        raise ValueError('BCs and point sources must have one entry per node.')
    fixed = np.array([i for i, v in enumerate(bc) if v is not None], dtype=int)
    T = np.zeros(n)
    T[fixed] = [bc[i] for i in fixed]
    if not all(np.isfinite(a).all() for a in (xy, kappa, source, T)):
        raise ValueError('All numerical inputs must be finite.')

    g = 1 / np.sqrt(3)
    quad = [(1/3, 1/3, 0.5)] if nen == 3 else [
        (xi, eta, 1.) for xi in (-g, g) for eta in (-g, g)]
    K = np.zeros((n, n))
    F = source.copy()
    edges = {}
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for nodes, k in zip(conn, kappa):
        xe = xy[nodes]
        # Check Q4 corners as well as integration points for folded elements.
        checks = [(0., 0.)] if nen == 3 else [
            (-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
        for xi, eta in checks:
            gradient(xe, nen, xi, eta)
        ke = np.zeros((nen, nen))
        for xi, eta, weight in quad:
            _, B, det = gradient(xe, nen, xi, eta)
            ke += k * (B.T @ B) * det * weight
        K[np.ix_(nodes, nodes)] += ke
        for a, b in zip(nodes, np.roll(nodes, -1)):
            edge = tuple(sorted((int(a), int(b))))
            edges[edge] = edges.get(edge, 0) + 1
            parent[root(int(b))] = root(int(a))

    anchors = set(int(i) for i in fixed)
    seen = set()
    for row in convection:
        if len(row) != 4:
            raise ValueError('Convection rows must be [node1, node2, h, T_inf].')
        a, b, h, ambient = row
        if any(type(i) is not int or not 0 <= i < n for i in (a, b)) or a == b:
            raise ValueError('Invalid convection-edge nodes.')
        edge = tuple(sorted((a, b)))
        if edges.get(edge) != 1 or edge in seen:
            raise ValueError('Convection must be on distinct exterior mesh edges.')
        seen.add(edge)
        if not np.isfinite([h, ambient]).all() or h < 0:
            raise ValueError('Convection data must be finite, with h >= 0.')
        length = np.linalg.norm(xy[b] - xy[a])
        nodes = [a, b]
        K[np.ix_(nodes, nodes)] += (
            h * length / 6 * np.array([[2., 1.], [1., 2.]]))
        F[nodes] += h * ambient * length / 2
        if h > 0:
            anchors.update(nodes)
    anchored = {root(i) for i in anchors}
    if any(root(i) not in anchored for i in range(n)):
        raise ValueError(
            'Every mesh component needs a prescribed T or positive convection.')

    free = np.setdiff1d(np.arange(n), fixed)
    if len(free):
        rhs = F[free] - K[np.ix_(free, fixed)] @ T[fixed]
        T[free] = np.linalg.solve(K[np.ix_(free, free)], rhs)
    center = (1/3, 1/3) if nen == 3 else (0., 0.)
    flux = np.array([
        -k * (gradient(xy[nodes], nen, *center)[1] @ T[nodes])
        for nodes, k in zip(conn, kappa)])
    residual = K @ T - F
    conv_out = sum(
        h * np.linalg.norm(xy[b]-xy[a]) *
        ((T[a]+T[b])/2 - ambient)
        for a, b, h, ambient in convection)
    prescribed_out = -residual[fixed].sum()
    balance = source.sum() - conv_out - prescribed_out
    (folder / 'nodal temperatures.txt').write_text(repr(T.tolist()))
    (folder / 'element heat fluxes.txt').write_text(repr(flux.tolist()))
    conv_lengths = [
        np.linalg.norm(xy[b] - xy[a]) for a, b, _, _ in convection]
    h_values = [h for _, _, h, _ in convection]
    ambient_values = [ambient for _, _, _, ambient in convection]
    all_on_top = (
        all(np.isclose(xy[[a, b], 1], 10.0, rtol=0, atol=1e-9).all()
            for a, b, _, _ in convection)
        if convection else None)
    print(f'Element type: {"T3" if nen == 3 else "Q4"}')
    print(f'Node count: {n}; element count: {len(conn)}')
    print(
        f'Domain: x = {xy[:, 0].min():.10g} to {xy[:, 0].max():.10g}; '
        f'y = {xy[:, 1].min():.10g} to {xy[:, 1].max():.10g}')
    print(
        f'Conductivity: {kappa.min():.10g} to {kappa.max():.10g}; '
        f'prescribed-temperature nodes: {len(fixed)}')
    if convection:
        print(
            f'Convection edges: {len(convection)}; total length: '
            f'{sum(conv_lengths):.10g}; h: {min(h_values):.10g} to '
            f'{max(h_values):.10g}; T_infinity: '
            f'{min(ambient_values):.10g} to {max(ambient_values):.10g}; '
            f'all on y = 10: {"yes" if all_on_top else "no"}')
    else:
        print(
            'Convection edges: 0; total length: 0; h: n/a; '
            'T_infinity: n/a; all on y = 10: n/a (no edges)')
    nonzero_sources = np.flatnonzero(source != 0.0)
    if len(nonzero_sources):
        print('Nonzero point sources:')
        for i in nonzero_sources:
            print(
                f'  ({xy[i, 0]:.10g}, {xy[i, 1]:.10g}): '
                f'{source[i]:.10g}')
    else:
        print('Nonzero point sources: none')
    print(f'Outward convection heat rate: {conv_out:.10g}')
    print(f'Heat-balance error: {balance:.3e}')
    print(
        f'Maximum absolute free-node residual: '
        f'{np.max(np.abs(residual[free]), initial=0):.3e}')
    for label, (x, y) in (
            ('(2, 5)', (2.0, 5.0)),
            ('(0, 0)', (0.0, 0.0)),
            ('(2, 10)', (2.0, 10.0))):
        matches = np.flatnonzero(
            np.isclose(xy[:, 0], x, rtol=0, atol=1e-9) &
            np.isclose(xy[:, 1], y, rtol=0, atol=1e-9))
        if len(matches) == 1:
            print(f'Temperature at {label}: {T[matches[0]]:.10g}')
        else:
            print(
                f'Temperature at {label}: not reported '
                f'({len(matches)} matching nodes)')
    return xy, conn, T, flux


def save_plots(folder, xy, conn, T, flux):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    triangles = []
    for nodes in conn:
        triangles.append(nodes[:3])
        if len(nodes) == 4:
            triangles.append(nodes[[0, 2, 3]])
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1], np.asarray(triangles))
    fig, ax = plt.subplots()
    field = ax.tripcolor(tri, T, shading='gouraud')
    fig.colorbar(field, ax=ax, label='Temperature')
    ax.set(title='Temperature field', xlabel='x', ylabel='y', aspect='equal')
    fig.savefig(
        Path(folder) / 'temperature field.png', dpi=200, bbox_inches='tight')
    plt.close(fig)
    centers = xy[conn].mean(axis=1)
    step = max(1, int(np.ceil(len(conn)/600)))
    fig, ax = plt.subplots()
    ax.quiver(
        centers[::step, 0], centers[::step, 1],
        flux[::step, 0], flux[::step, 1])
    ax.set(
        title='Centroid heat flux vectors', xlabel='x', ylabel='y', aspect='equal')
    fig.savefig(
        Path(folder) / 'heat flux vectors.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    directory = Path(__file__).resolve().parent
    results = solve(directory)
    try:
        save_plots(directory, *results)
    except ImportError:
        print('Matplotlib unavailable: text outputs saved; plots skipped.')