# Plate topology optimization code: plain-English walkthrough

This folder is the complete Python solver for the MAE 4700 drone chassis project.
Start with the [project overview](../README.md) and the [results index](results/README.md) to identify the configuration behind each figure.

## How to run it

```
pip install numpy scipy matplotlib pytest
python verify.py          # verification benchmarks  -> results/verification_summary.txt + plots (about 10 s)
python make_evolution.py  # current 15 mm fixture and symmetric frame -> results/symmetric_frame/
python run_chassis.py     # supplementary 10 mm fixture study -> results/chassis_summary.txt
python compare_supports.py # earlier fixture comparison from saved density fields
python -m pytest -q       # eight automated checks
```

All values are in SI units inside the code (m, N, Pa). Plots show mm and MPa.

---

## The files, one at a time

### `mesh.py` (report 2.6 Interpolation, 3.1 Geometry)
Cuts a rectangle into a grid of square Q4 elements.
- `coords`: the (x, y) position of every node.
- `conn`: the 4 node numbers of every element, in the Bathe and Dvorkin order
  (top-right, top-left, bottom-left, bottom-right), so the MITC4 tying points line up.

### `element.py` (report 2.1, 2.2, 2.6) — the heart of the code
Builds the 12 x 12 stiffness matrix of one plate element.
- `shape_functions`: the four Q4 functions N_i = 1/4 (1 + xi_i xi)(1 + eta_i eta) from Module 6.
- `jacobian`: converts parent-square derivatives into x and y derivatives (Module 6).
- `bending_D`: D_b = t^3/12 times the Module 7 plane-stress matrix (plate version of EI).
- `shear_D`: D_s = 5/6 G t (shear stiffness with the shear correction factor).
- `B_bending`: turns the 12 nodal DOFs into the 3 curvatures. The w columns are zero.
- `B_shear_mitc4`: the MITC4 fix. Measures shear only at the 4 edge midpoints,
  blends linearly between them, then converts to x and y with the Jacobian.
- `B_shear_plain`: the simple version that LOCKS. Only used to make the locking plot.
- `element_stiffness`: K_e = sum over 2 x 2 Gauss points of (B_b^T D_b B_b + B_s^T D_s B_s) det J.
- `element_pressure_load`: turns a pressure into nodal forces on the w DOFs.
- `element_moments`, `surface_von_mises`: stress recovery (report 2.8), sigma = 6M/t^2 then von Mises.

### `fea.py` (report 2.4, 2.6 Assembly and Solution)
The Module 2 workflow for the whole plate.
- `assemble_stiffness`: adds every K_e into the big K at the right rows/columns.
- `pressure_load`, `edge_line_load`: build the global load vector F.
- `solve`: removes the fixed DOFs, solves K_ff u_f = F_f with SciPy, and gets the
  reactions R = K u - F. Also reports the residual and checks C = F^T u = u^T K u.

### `verify.py` (report 3.6 and 4, verification)
Runs every check and makes the verification plots. See results below.

### `topopt.py` (report 2.7) — the optimizer
Follows the 88-line code of Andreassen et al. [5], with the plate element instead of plane stress.
- `SquareChassis`: the simplified chassis. Builds the mesh, marks the motor pads and
  100 × 35 mm center rectangle as fixed solid, clamps the nodes in the separate 10 × 10 mm central fixture, and builds the two load cases
  (each motor's thrust spread evenly over its pad).
- `density_filter`: the averaging weights H_ei = max(0, r_min - distance).
- `compliance_and_sensitivity`: one full pass of the loop:
  filter x -> rho, SIMP stiffness factor rho^3, solve, compliance, sensitivity
  dC/drho = -3 rho^2 u_e^T K_e0 u_e, then the filter chain rule.
- `optimize`: the OC loop. Bisection finds lambda so the material stays exactly at the
  target; each density moves at most 0.2 per step; stops when nothing changes by more than 0.01.
- `finite_difference_check`: nudges single densities, re-solves, and compares with the formula.
- `x_plate_mask`: builds the baseline X-plate with the same amount of material.

### `chassis_setup.py` (report 3.1 and 3.2)
The chassis values (size, thickness, material, pads, center, thrusts) used by every script.
**If you change any value here, use the same value in ANSYS.**

### `make_evolution.py` (presentation visual)
Starts from a completely solid plate and lowers the material target 2% per iteration
until it reaches 30%, then keeps optimizing until converged. Saves six snapshots
(`evolution_snapshots.png`) and an animation (`evolution.gif`). The final density field for this solid-start run is saved separately from the fixed-budget runs.

### `run_chassis.py` (report 3 and 4, results)
Uses the values in `chassis_setup.py`, runs 30%, 40%, 50% material,
compares against the X-plate and the full plate, and makes all the chassis plots.

### `test_solver.py`
Seven quick pass/fail checks (rigid modes, t^3 and t scaling, strip vs beam theory,
no locking, reactions balance, sensitivities). Run after any change.

---

## Results (what goes in Section 4)

### Verification (`results/verification_summary.txt`)

| Check | Result | Expected |
|---|---|---|
| Free element zero-energy modes | 3 (square and skewed element) | 3 (lift, two tilts) |
| Doubling t | K_b x 8.000, K_s x 2.000 | 8 and 2 |
| Strip vs PL^3/3EI (80 x 8 mesh) | 0.989 | close to 1 (clamp adds ~1% stiffness) |
| Reactions / applied load | 1.000000 | 1 |
| Clamped plate, t/L = 0.01, 64 x 64 | 0.001268 | 0.00126 (series value 0.001265) |
| Locking study, t/L = 0.0001 | MITC4 1.001, plain 0.000 | MITC4 near 1 |
| Sensitivity vs finite difference | max error 0.015% | small |

Plots:
- `C_shear_locking_study.png`: **the best plot for the presentation**. MITC4 stays at the
  thin-plate answer; the plain element's deflection collapses to zero as the plate thins.
- `C_clamped_plate_convergence.png`: the answer settles as the mesh is refined.
- `B_square_cantilever_deflection.png`: the square cantilever plate for the ANSYS comparison.

### Archived chassis example (previous 50 mm square center)

The examples below describe the original geometry. The earlier run with a 100 × 35 mm electronics region and a 10 × 10 mm fixture has a [chassis summary](results/chassis_summary.txt). Its iteration snapshots and animation are in the [Google Drive archive](https://drive.google.com/file/d/1Y0S8Olo2poAAYMmuhbpzqFyePQjDe_uo/view).
Setup: 200 x 200 x 3 mm plate, E = 60 GPa, nu = 0.3, 30 mm motor pads, 50 mm clamped
center, 80 x 80 mesh. Case 1: all motors 10 N. Case 2: one motor 10 N, three at 5 N.

| Design | Material | Mass* | Compliance C | Max pad deflection (case 1 / 2) | Peak von Mises (case 1 / 2) |
|---|---|---|---|---|---|
| Optimized (Python) | 29.2% | 56.1 g | 0.0215 N·m | 0.80 / 0.65 mm | 23.0 / 18.8 MPa |
| X-plate baseline | 29.5% | 56.6 g | 0.0234 N·m | 0.81 / 0.81 mm | 26.4 / 26.4 MPa |
| Full solid plate | 100% | 192 g | 0.0041 N·m | 0.14 / 0.15 mm | 5.9 / 6.1 MPa |

*Mass assumes a carbon fiber density of 1600 kg/m^3.

What it means:
- The optimizer removes about 70% of the plate and keeps four arms, **wide near the center
  and tapered toward the motors**. That matches beam intuition: the bending moment in a
  cantilever arm is largest at the root, so that is where material is needed most.
- At the same mass, the optimized layout is about **9% stiffer** than a straight X-plate and has
  **13 to 29% lower peak stress**. The X-plate is already a good design for this simple load,
  so a modest gain is the honest, expected result.
- The arm for motor 1 (bottom-left) is slightly wider because that motor carries 10 N in both
  load cases.
- Peak stresses skip the elements right next to the clamped center: the sharp inside corners
  there are stress concentrations whose value keeps growing with mesh refinement.
- Max deflection is about 0.27 to 0.36 times the thickness, so small-deflection theory is reasonable.

Plots: `chassis_all_layouts.png` (baseline and 30/40/50%), `chassis_convergence.png`,
`chassis_deflection_stress.png`. The `optimized_density_vf*.csv` files hold the density of
every element, for tracing the shape into CAD.

---

## What is left for you two

1. **ANSYS benchmark B**: 100 x 100 x 1 mm aluminum plate (E = 70 GPa, nu = 0.33), clamped on
   one edge, 1 N spread along the opposite edge. Use shell elements. Compare with
   `results/verification_summary.txt` section 3 (average tip deflection 0.530 mm).
2. **ANSYS chassis**: trace the 30% layout into CAD (use the PNG or CSV), make the X-plate,
   and run both at 3 mm thickness with the same loads and clamped center. Compare deflection
   and stress with the table above.
3. **ANSYS topology optimization**: same plate, same fixed regions, same loads, objective
   "minimize compliance", mass constraint 30%. Compare its layout with ours.
4. **Update Section 3** of the report: the thickness is now 3 mm (2 mm gave deflections
   larger than the plate thickness).
5. **AI disclosure** in the report: say the code was written with Claude (generative AI),
   and list the checks used to verify it (all of the table above).

## Known limitations (say these in the report)
- Equivalent isotropic carbon fiber, no laminate directions.
- Linear static, small deflection; no vibration, buckling, or fatigue.
- Stress is checked after optimizing, not limited during it.
- The final density field has ~15% gray elements at member edges (normal for a density
  filter); results in the table use the solid/empty (threshold 0.5) version.
