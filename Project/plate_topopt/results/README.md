# Simulation results by study

| Study | Configuration and purpose | Files |
| --- | --- | --- |
| **Current symmetric frame** | Solid-start optimization at 30% material, centered 15 × 15 mm fixture, five load cases, mirrored design updates. | [Density CSV](symmetric_frame/solid_start_final_density.csv), [verification studies](symmetric_frame/verification/README.md) |
| Earlier small-fixture study | 10 × 10 mm clamp, two load cases. The solid-start run has its own final density. Separate fixed-budget runs use the 30%, 40%, and 50% targets. | [Solid-start density](solid_start_final_density.csv), [fixed-budget run summary](chassis_summary.txt) |
| Fixture comparison | Reanalysis of solid/void frames under matched loads. Includes both fixture sizes and the solid starting plate. | [Comparison table](support_comparison.csv), [reanalysis script](../compare_supports.py) |
| Earlier full-clamp study | All nodes in the 100 × 35 mm electronics rectangle clamped. Two motor-load cases. | [Archived run](full_rectangle_clamp/), [summary](full_rectangle_clamp/chassis_summary.txt) |
| Solver benchmarks | Tests of the plate element, cantilever response, mesh convergence, and shear locking. | [Numerical results](verification_summary.txt), [benchmark script](../verify.py) |

Figures and animations are available in the [Google Drive archive](https://drive.google.com/file/d/1Y0S8Olo2poAAYMmuhbpzqFyePQjDe_uo/view).

In this directory, the unprefixed evolution files and the `chassis_*` and `optimized_density_vf*` files belong to the **10 mm** study. The X-plate is a constructed comparison geometry. The starting design for the current optimization is the full square plate.
