# Audit of the 160 × 160 mesh check (Table 5 and Figure 5)

Date: December 6, 2026. All numbers below come from independent reruns in this package, not from the earlier chat.

## 1. What the original run did

The original run was a **fresh optimization**, not a subdivided 80 × 80 frame. `original_run/run_fine.py` builds `SquareChassis(**dict(SYMMETRIC_SETUP, n=160))` and calls `optimize(ch, volfrac=0.3, rmin=0.0075, start_full=True, shrink=0.02, max_iter=1000, mirror_symmetry=True)`, so it updates design variables on the 160 × 160 mesh starting from a solid plate. Its log (`original_run/log160.txt`) shows the solid-start compliance 6.5927e-03 at iteration 1, the continuation down to 30%, and "iterations 328, final change 0.0099, C = 4.736423e-02".

## 2. Configuration check

Every setting matches the report: 200 × 200 × 3 mm plate; four 30 × 30 mm pads at the corners; centered 100 × 35 mm protected electronics rectangle; centered 15 × 15 mm fixture restraining w, θx, and θy (49 nodes on 80 × 80, 169 nodes on 160 × 160); E = 60 GPa, ν = 0.30, 1,600 kg/m³; five load cases with pad thrusts (10,10,10,10), (10,5,5,5), (5,10,5,5), (5,5,10,5), (5,5,5,10) N and weights 0.5, 0.125 × 4; mirror symmetry about both centerlines; solid start; target lowered 2 percentage points per iteration to 30%; p = 3; move limit 0.2; tolerance 0.01; threshold ρ̃ > 0.5; filter radius 7.5 mm on both meshes (3 coarse elements, 6 fine elements).

Differences from what the report states:
- The report never says that stresses on the fine mesh use a 5 mm physical exclusion (4 fine elements). Section 4.2 says "two-element buffer", which is 5 mm only on the 80 × 80 mesh. The peak does not depend on this choice: it is the same for 2.5, 5, and 7.5 mm.
- The original Figure 5 image shows filtered densities, but its mass and deflection labels come from the binary masks. The caption does not say this.

## 3. Reproduced Table 5

| Quantity | 80 × 80 reported | 80 × 80 reproduced | 160 × 160 reported | 160 × 160 reproduced | Change, unrounded |
| --- | --- | --- | --- | --- | --- |
| Iteration at stopping criterion | 97 | 97 | 328 | 328 | |
| Material kept | 28.9% | 28.9375% | 29.0% | 29.0469% | +0.38% |
| Mass | 55.6 g | 55.560 g | 55.8 g | 55.770 g | +0.38% |
| Compliance before thresholding | 0.04728 | 0.0472804 | 0.04736 | 0.0473642 N·m | +0.18% |
| Compliance after binary reanalysis | 0.03944 | 0.0394377 | 0.03876 | 0.0387580 N·m | −1.72% |
| Pad deflection, equal thrust | 1.370 | 1.36966 | 1.346 | 1.34590 mm | −1.73% |
| Pad deflection, worst maneuver | 1.395 | 1.39477 | 1.372 | 1.37181 mm | −1.65% |
| Peak von Mises, equal thrust | 33.3 | 33.337 | 35.7 | 35.651 MPa | +6.94% |
| 99th-percentile von Mises, equal thrust | 26.3 | 26.267 | 26.0 | 25.965 MPa | −1.15% |

Every reported value matches the reproduced value to the precision shown. The stopping iterations come from the full iteration histories (`outputs/n*/history.csv`). Both binary frames are one connected piece and exactly mirror-symmetric.

## 4. Peak stress location

The peak is at the inner corner where each arm joins the long edge of the electronics rectangle: element centers (118.75, 83.75) mm on 80 × 80 and (116.88, 83.12) mm on 160 × 160 (and their mirror images), 9 to 11 mm outside the fixture edge (`outputs/peak_stress_location.png`). The report's sentence "it sits at a sharp corner where an arm meets the electronics rectangle" is confirmed. The element just outside the rectangle edge at that spot has a filtered density of about 0.49 to 0.50, so the corner's exact shape is set by the 0.5 threshold.

## 5. Separate study: fixed-geometry refinement

The repository's fixed-geometry refinement (80 × 80 binary frame subdivided 2 × 2 and solved on 160 × 160, no re-optimization) was recomputed independently: 55.56 g, 0.040233 N·m, 1.3972 mm equal-thrust pad deflection, 38.59 MPa peak stress. All four match the repository. Relative to the 80 × 80 binary frame, that is +2.0% compliance, +2.0% deflection, and +15.7% peak stress. This study measures analysis error for a fixed design; Table 5 measures the full optimize-then-analyze result. They answer different questions and should stay labeled separately.

## 6. Recommendation

**Keep Table 5 as written, with the listed corrections.** No number in Table 5 changes. The corrections are wording only:

1. Caption of Figure 5 (the mesh check figure): say the images are filtered densities and the mass and deflection labels come from the binary reanalysis, or use `figure5_regenerated.png`, which shows both.
2. First sentence of the 4.3 mesh check: say the optimization was restarted from a solid plate on the fine mesh, so readers do not confuse it with a fixed-geometry refinement.
3. Add the stress exclusion: 5 mm around the fixture on both meshes (two coarse or four fine elements).
4. Optional: make the peak location specific ("the inner corner where each arm joins the long edge of the electronics rectangle, about 10 mm from the fixture").
