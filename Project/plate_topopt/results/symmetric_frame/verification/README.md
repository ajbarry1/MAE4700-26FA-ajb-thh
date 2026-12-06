# Symmetric chassis verification and slide handoff

Use these results for slides 11–13 and the corresponding speaker notes. The solid baseline is the full 200 × 200 × 3 mm square plate. Both meshes use the 15 × 15 mm centered fixture, 100 × 35 mm protected electronics region, four 30 × 30 mm protected motor pads, and the same five thrust cases. Upward transverse force is positive. The material model is equivalent isotropic with E = 60 GPa, ν = 0.3 and mass density 1600 kg/m³.

## Slide 11 · The optimizer reached the material budget at iteration 35 and stopped at 97

Figure file in the [Google Drive archive](https://drive.google.com/file/d/1Y0S8Olo2poAAYMmuhbpzqFyePQjDe_uo/view) — `11_optimizer_history.png`.

| Completed iteration | Filtered material | Weighted compliance (N·m) | Maximum design change |
|---:|---:|---:|---:|
| 0 | 100.00% | 0.006583 | — |
| 35 | 30.00% | 0.060118 | 0.20000 |
| 96 | 30.00% | 0.047281 | 0.01107 |
| 97 | 30.00% | 0.047280 | 0.00943 |

**Speaker note.** The target fell by two percentage points per update while the optimizer removed material. After the budget reached 30%, redistributing that material reduced weighted compliance by 21.35% between iterations 35 and 97. The last update crossed the 0.01 stopping threshold. Compliance is the weighted sum of load × displacement, so a smaller value means a stiffer response under the prescribed loads. The stopping criterion describes this run and supplies no proof of global optimality. The rerun reproduced every archived density value exactly.

The history pairs each physical density with its own compliance solve. The 0.047280 N·m endpoint uses continuous filtered densities and SIMP stiffness. Thresholding at density > 0.5 gives a separate binary model with 28.9375% retained material. Its 80 × 80 reanalysis gives 0.039438 N·m. Intermediate densities are stiffness-penalized in the optimizer, so the two results use different material distributions and stiffness assignments.

## Slide 12 · Mesh refinement changed pad deflection by about 2% and peak stress by about 15%

Figure file in the Drive archive — `12_mesh_sensitivity.png`.

| Thresholded frame metric | 80 × 80 | 160 × 160 | Change from coarse |
|---|---:|---:|---:|
| Mass (g) | 55.56 | 55.56 | 0% |
| Weighted compliance (N·m) | 0.039438 | 0.040233 | +2.02% |
| Largest mean pad deflection, equal thrust (mm) | 1.370 | 1.397 | +2.01% |
| Largest mean pad deflection, worst maneuver (mm) | 1.395 | 1.424 | +2.06% |
| Peak absolute electronics deflection, equal thrust (mm) | 0.2144 | 0.2167 | +1.08% |
| Peak absolute electronics deflection, worst maneuver (mm) | 0.1943 | 0.1965 | +1.18% |
| Peak equivalent stress, equal thrust (MPa) | 33.34 | 38.59 | +15.74% |
| Peak equivalent stress, worst maneuver (MPa) | 30.44 | 35.14 | +15.43% |

**Speaker note.** Subdivide each original cell into four of the same material. This holds the shape and its stair-stepped edges fixed. The thresholded frame has 1,852 coarse or 7,408 fine material cells in one edge-connected component. The fixture constrains 49 or 169 nodes. The loads were integrated over the pads on each mesh, totaling 40 N for equal thrust and 25 N for each maneuver. The maximum absolute imbalance between vertical thrust and fixture reaction was 6.22 × 10⁻⁸ N across the 20 solves. The corresponding solid starting plate weighs 192 g. On the fine mesh, the frame saves 71.06% mass and has 6.10 times the solid plate's weighted compliance. If presenting the existing 80 × 80 trade-off chart, use its 5.99 ratio and label its mesh.

“Pad deflection” uses the highest of the four pad means, each an arithmetic average of unique nodal transverse displacements. Electronics deflection uses the largest absolute nodal value in the protected rectangle. “Worst maneuver” means the largest result across the four one-high-motor cases for that metric. Stress is the surface von Mises stress recovered at retained element centers outside the fixture plus a fixed 5 mm square buffer. Even with this exclusion, the peak is sensitive to resolution. Two meshes measure the observed shift. A converged local strength claim would need further refinement, a physically justified local geometry and material failure data.

## Slide 13 · Five-case compliance and material derivatives agree with finite differences

Figure file in the Drive archive — `13_derivative_check.png`.

**Speaker note.** On the production 80 × 80 mesh, test a seeded symmetric interior design along three directions. The first perturbs four reflected cells beside the electronics, the second perturbs four reflected interior cells and the third perturbs all 5,264 designable cells. Each perturbation preserves symmetry and the protected regions. Solve all five load cases for both signs of every step. Compare the central difference with the analytical derivative projected along that direction. The compliance calculation applies the filter chain rule and the material derivative uses mean physical volume fraction.

The shaded band marks the two preselected steps, 10⁻³ and 10⁻⁴. Across the six comparisons in that band per quantity, the maximum relative errors were 4.41 × 10⁻⁶ for compliance and 6.96 × 10⁻¹⁰ for material fraction. Both are below the 10⁻³ criterion (0.1%). The plotted errors are fractions, on logarithmic axes. Show the full sweep. At step 10⁻⁶ the near-electronics compliance difference reached 1.47 × 10⁻³ (0.147%), above the criterion. Subtracting nearly equal objectives amplifies numerical error at very small steps. The evidence covers three directions at one interior design.

## Supporting edits for the main presentation

- **Slide 2.** Label the 15 × 15 mm fixture separately from the 100 × 35 mm electronics rectangle. Use two legible load rows. All four motors at 10 N carry 50% weight. Each maneuver has one motor at 10 N and the other three at 5 N, with 12.5% weight per permutation.
- **Slide 4.** Define filtered density as the material variable used to assign each cell its bending stiffness through SIMP. Point to iteration 35 as the start of fixed-budget optimization.
- **Slide 6.** Give the two plate benchmarks distinct captions. Cantilever edge deflection changed by 0.040% on its final refinement. The fully clamped plate's normalized center deflection was 0.61% above the classical reference. These percentages answer different questions.
- **Slides 8–9.** Label quantitative trade-offs by mesh and distinguish the 30% filtered budget from the 28.94% thresholded geometry. For peak stress use the mesh-sensitivity qualification from slide 12. The conclusion is specific to these static loads and this center-held fixture.

## Data and reproduction

Run from the solver directory containing `symmetric_studies.py`.

~~~sh
python symmetric_studies.py history
python symmetric_studies.py mesh
python symmetric_studies.py derivatives
python plot_symmetric_studies.py
python -m pytest -q -p no:cacheprovider
~~~

The recorded run used Python 3.12.15, NumPy 2.5.3, SciPy 1.18.1 and Matplotlib 3.11.2 with one BLAS thread. The existing regression suite passed all eight tests. The three study runs also executed their own checks.

| File | Contents |
|---|---|
| [optimizer_history.csv](optimizer_history.csv) | All 98 states, including the solid start |
| [mesh_by_case.csv](mesh_by_case.csv) | 20 solves, four pad displacements, reactions, compliance, stress and peak coordinates |
| [mesh_summary.csv](mesh_summary.csv) | Absolute values for each mesh and design |
| [mesh_change.csv](mesh_change.csv) | Signed percentage changes under refinement |
| [frame_to_solid.csv](frame_to_solid.csv) | Matched-mesh frame-to-solid ratios |
| [derivative_check.csv](derivative_check.csv) | 30 analytical and finite-difference pairs, steps, errors and directions |
