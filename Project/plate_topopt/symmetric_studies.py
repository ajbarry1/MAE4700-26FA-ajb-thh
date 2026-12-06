"""Reproduce the three symmetric-frame presentation studies (SI units internally).

Run python symmetric_studies.py history, mesh, or derivatives from this directory.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from chassis_setup import RHO_CF, SYMMETRIC_SETUP
from topopt import (SquareChassis, compliance_and_sensitivity, density_filter,
                    mirror_average, optimize, volume)


ROOT = Path(__file__).resolve().parent / "results" / "symmetric_frame"
OUT = ROOT / "verification"
CASES = ("equal", "high_BL", "high_BR", "high_TR", "high_TL")


def write_rows(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def saved_density():
    return np.loadtxt(ROOT / "solid_start_final_density.csv", delimiter=",")


def history():
    ch = SquareChassis(**SYMMETRIC_SETUP)
    result = optimize(ch, volfrac=0.30, start_full=True, shrink=0.02, max_iter=1000,
                      keep_snapshots=True, mirror_symmetry=True)
    steps = result["history"]
    # Each raw row has a pre-update C and a post-update change. Pair each
    # stored density with the solve for that density, including the final solve.
    compliance = [*steps[:, 1], result["C"]]
    rows = []
    for i, rho, fraction in result["snapshots"]:
        assert np.all(rho[ch.passive] == 1)
        if i:
            np.testing.assert_allclose(fraction, steps[i-1, 2], atol=1e-12)
        rows.append(dict(iteration=i, target_material_fraction=max(0.3, 1-0.02*i),
                         achieved_filtered_fraction=fraction, weighted_compliance_Nm=compliance[i],
                         max_design_variable_change=steps[i-1, 3] if i else ""))
    delta = result["rho"].reshape(ch.n, ch.n) - saved_density()
    print("Maximum absolute density difference from archived run:", np.abs(delta).max())
    assert np.array_equal(result["rho"] > 0.5, saved_density().ravel() > 0.5)
    write_rows("optimizer_history.csv", rows)
    print(rows[-1])


def mesh():
    coarse = saved_density() > 0.5
    rows, summaries = [], []
    for n in (80, 160):
        ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
        scale = n // 80
        frame = coarse.repeat(scale, axis=0).repeat(scale, axis=1)
        pad_nodes = [np.unique(ch.conn[indices]) for indices in ch.pad_elems]
        electronics = np.unique(ch.conn[ch.center_elems])
        support_w = ch.fixed[ch.fixed % 3 == 0]
        assert len(support_w) == {80: 49, 160: 169}[n]
        # Square exclusion region: remove cells inside fixture plus 5 mm per side.
        outside = (np.abs(ch.xc - ch.L/2) >= ch.support_size/2 + 0.005).any(axis=1)
        for design, grid in (("solid", np.ones_like(frame)), ("frame", frame)):
            solid = grid.ravel()
            assert label(grid)[1] == 1 and np.all(solid[ch.passive])
            assert np.array_equal(grid, grid[::-1]) and np.array_equal(grid, grid[:, ::-1])
            if design == "frame":
                assert solid.sum() == 1852 * scale**2
            mass = solid.sum() * ch.area_e * ch.t * RHO_CF * 1000
            displacements, stiffness = ch.solve(np.where(solid, 1.0, 1e-9))
            batch = []
            for k, (f, u) in enumerate(zip(ch.F, displacements)):
                force = f[::3].sum()
                reaction = (stiffness @ u - f)[support_w].sum()
                target = ch.thrusts[k]
                np.testing.assert_allclose([f[3*nd].sum() for nd in pad_nodes], target, atol=1e-10)
                np.testing.assert_allclose(reaction, -sum(target), rtol=1e-6)
                w = u[::3] * 1000
                pads = [w[nd].mean() for nd in pad_nodes]
                stress = ch.stress(u)
                peak = np.argmax(np.where(solid & outside, stress, -np.inf))
                row = dict(n=n, design=design, case=CASES[k], weight=ch.weights[k],
                           retained_elements=solid.sum(), fixed_nodes=len(support_w),
                           volume_fraction=solid.mean(), mass_g=mass, applied_N=force,
                           reaction_N=reaction, balance_N=force+reaction, compliance_Nm=f@u,
                           largest_pad_mean_mm=max(pads), electronics_max_abs_mm=np.abs(w[electronics]).max(),
                           peak_vM_MPa=stress[peak]/1e6, peak_x_mm=ch.xc[peak, 0]*1000,
                           peak_y_mm=ch.xc[peak, 1]*1000)
                row.update(zip(("pad_BL_mm", "pad_BR_mm", "pad_TR_mm", "pad_TL_mm"), pads))
                batch.append(row)
            rows.extend(batch)
            summary = dict(n=n, design=design, mass_g=mass,
                           weighted_compliance_Nm=sum(r["weight"]*r["compliance_Nm"] for r in batch))
            for metric in ("largest_pad_mean_mm", "electronics_max_abs_mm", "peak_vM_MPa"):
                summary["equal_"+metric] = batch[0][metric]
                summary["worst_maneuver_"+metric] = max(r[metric] for r in batch[1:])
            summaries.append(summary)
            print(summary, flush=True)
    write_rows("mesh_by_case.csv", rows)
    write_rows("mesh_summary.csv", summaries)
    changes = []
    for a, b in zip(summaries[:2], summaries[2:]):
        for key in list(a)[2:]:
            changes.append(dict(design=a["design"], metric=key, coarse=a[key], fine=b[key],
                                change_pct=100*(b[key]/a[key]-1)))
    write_rows("mesh_change.csv", changes)
    ratios = []
    for solid, frame in zip(summaries[::2], summaries[1::2]):
        for key in list(solid)[2:]:
            ratios.append(dict(n=solid["n"], metric=key, frame_to_solid=frame[key]/solid[key]))
    write_rows("frame_to_solid.csv", ratios)


def derivatives():
    ch = SquareChassis(**SYMMETRIC_SETUP)
    H, Hs = density_filter(ch, 0.0075)
    rng = np.random.default_rng(4700)
    x = mirror_average(rng.uniform(0.25, 0.75, ch.ne), ch.n)
    x[ch.passive] = 1
    _, dc, _, _ = compliance_and_sensitivity(ch, x, H, Hs)
    dv = H.T @ ((~ch.passive).astype(float)/(ch.ne*Hs))
    directions = {}
    # Lower-left representatives identify one four-element reflection orbit.
    for name, point_mm in (("near_electronics", (48.75, 86.25)), ("interior", (61.25, 61.25))):
        v = np.zeros(ch.ne)
        cell = np.argmin(np.linalg.norm(ch.xc*1000 - point_mm, axis=1))
        v[cell] = 1
        directions[name] = mirror_average(v, ch.n)
    directions["distributed"] = mirror_average(rng.uniform(0, 1, ch.ne), ch.n)
    rows = []
    for name, v in directions.items():
        v[ch.passive] = 0
        v /= np.abs(v).max()
        analytical = (mirror_average(dc, ch.n) @ v, mirror_average(dv, ch.n) @ v)
        for h in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            pair = []
            for trial in (x+h*v, x-h*v):
                assert np.all((trial >= 0) & (trial <= 1)) and np.all(trial[ch.passive] == 1)
                # Independent scalar evaluation: reassemble and solve all five cases.
                rho = (H @ trial)/Hs
                rho[ch.passive] = 1
                u, _ = ch.solve(1e-9+(1-1e-9)*rho**3)
                objective = sum(w*(f @ q) for w, f, q in zip(ch.weights, ch.F, u))
                pair.append([objective, volume(ch, trial, H, Hs)])
            differences = (np.array(pair[0])-pair[1])/(2*h)
            for metric, a, fd in zip(("weighted_compliance_Nm", "mean_volume_fraction"), analytical, differences):
                rows.append(dict(direction=name, perturbed_cells=np.count_nonzero(v), step=h,
                                 metric=metric, analytical=a, central_fd=fd, abs_error=abs(fd-a),
                                 rel_error=abs(fd-a)/max(abs(a), abs(fd))))
    write_rows("derivative_check.csv", rows)
    # Require agreement across adjacent useful step sizes for each observable.
    for r in rows:
        if r["step"] in (1e-3, 1e-4):
            assert r["rel_error"] <= 1e-3, r


if __name__ == "__main__":
    tasks = {"history": history, "mesh": mesh, "derivatives": derivatives}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=tasks)
    tasks[parser.parse_args().study]()
