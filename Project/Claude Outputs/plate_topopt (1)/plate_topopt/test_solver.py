"""
test_solver.py  -  Quick automatic checks. Run with:   python -m pytest -q
Each test matches a verification item in Section 3.6 of the report.
"""
import numpy as np
from mesh import rect_mesh, nodes_where
from element import element_stiffness, shape_functions
from fea import assemble_stiffness, pressure_load, edge_line_load, solve
from topopt import finite_difference_check

E, NU = 70e9, 0.33
XY = np.array([[1, 1], [0, 1], [0, 0], [1, 0]], float) * 0.01


def clamp(nodes):
    return np.concatenate([3 * nodes, 3 * nodes + 1, 3 * nodes + 2])


def test_shape_functions_partition_of_unity():
    N, dN = shape_functions(0.37, -0.81)
    assert abs(N.sum() - 1) < 1e-14 and np.abs(dN.sum(axis=1)).max() < 1e-14


def test_electronics_remain_solid_outside_the_clamp():
    from chassis_setup import SETUP
    from topopt import SquareChassis

    ch = SquareChassis(**SETUP)
    electronics = np.unique(ch.conn[ch.center_elems])
    offset = np.abs(ch.coords - ch.L / 2)
    fixture_nodes = np.flatnonzero((offset <= 0.005 + 1e-12).all(axis=1))
    expected = (3 * fixture_nodes[:, None] + np.arange(3)).ravel()
    np.testing.assert_array_equal(np.sort(ch.fixed), expected)
    assert fixture_nodes.size == 25 and electronics.size == 615
    assert ch.center_elems.size == 560 and np.all(ch.passive[ch.center_elems])
    assert np.isin(fixture_nodes, electronics).all()
    np.testing.assert_allclose([f[::3].sum() for f in ch.F], [40, 25])


def test_symmetric_fixture_and_motor_cases():
    from chassis_setup import SYMMETRIC_SETUP
    from topopt import SquareChassis, mirror_average

    ch = SquareChassis(**SYMMETRIC_SETUP)
    fixed_xy = ch.coords[np.unique(ch.fixed // 3)] * 1000
    assert len(fixed_xy) == 49
    np.testing.assert_allclose(fixed_xy.min(axis=0), [92.5, 92.5])
    np.testing.assert_allclose(fixed_xy.max(axis=0), [107.5, 107.5])
    np.testing.assert_allclose(fixed_xy.mean(axis=0), [100, 100])
    np.testing.assert_allclose(ch.weights, [0.5] + [0.125] * 4)
    for forces, thrusts in zip(ch.F, ch.thrusts):
        actual = [forces[3 * np.unique(ch.conn[p])].sum() for p in ch.pad_elems]
        np.testing.assert_allclose(actual, thrusts)
    values = np.arange(25.0).reshape(5, 5) ** 2
    averaged = mirror_average(values, 5).reshape(5, 5)
    np.testing.assert_array_equal(averaged, averaged[:, ::-1])
    np.testing.assert_array_equal(averaged, averaged[::-1, :])
    np.testing.assert_allclose(averaged.sum(), values.sum())


def test_element_symmetric_with_three_rigid_modes():
    K, _, _ = element_stiffness(XY, E, NU, 0.001)
    assert np.abs(K - K.T).max() < 1e-12 * np.abs(K).max()
    S = np.diag([1, 0.01, 0.01] * 4)
    ev = np.linalg.eigvalsh(S @ K @ S)
    assert np.sum(np.abs(ev / ev.max()) < 1e-14) == 3


def test_thickness_scaling():
    _, Kb1, Ks1 = element_stiffness(XY, E, NU, 0.001)
    _, Kb2, Ks2 = element_stiffness(XY, E, NU, 0.002)
    assert np.allclose(Kb2, 8 * Kb1) and np.allclose(Ks2, 2 * Ks1)


def test_strip_matches_beam_theory_within_2_percent():
    L, b, t, P = 0.1, 0.01, 0.001, 1.0
    c, cn = rect_mesh(L, b, 40, 4)
    root = nodes_where(c, lambda x, y: np.isclose(x, 0))
    tip = nodes_where(c, lambda x, y: np.isclose(x, L))
    u, R, _ = solve(assemble_stiffness(c, cn, E, NU, t), edge_line_load(c, tip, P), clamp(root))
    w_beam = P * L**3 / (3 * E * b * t**3 / 12)
    assert abs(u[3 * tip].mean() / w_beam - 1) < 0.02
    assert abs(-R[3 * root].sum() - P) < 1e-6          # reactions balance the load


def test_clamped_plate_no_locking():
    L, q = 0.1, 1000.0
    for t in [0.001, 0.00001]:                       # t/L = 0.01 and 0.0001
        c, cn = rect_mesh(L, L, 16, 16)
        edge = nodes_where(c, lambda x, y: np.isclose(x, 0) | np.isclose(y, 0)
                           | np.isclose(x, L) | np.isclose(y, L))
        u, _, _ = solve(assemble_stiffness(c, cn, E, NU, t), pressure_load(c, cn, q), clamp(edge))
        mid = nodes_where(c, lambda x, y: np.isclose(x, L / 2) & np.isclose(y, L / 2))[0]
        D = E * t**3 / (12 * (1 - NU**2))
        assert abs(u[3 * mid] * D / (q * L**4) / 0.00126 - 1) < 0.02


def test_sensitivities_match_finite_differences():
    for _, _, _, rel in finite_difference_check(n_check=3):
        assert rel < 1e-3
