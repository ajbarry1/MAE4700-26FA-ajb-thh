# Simulation results by study

| Study | Configuration and purpose | Files |
| --- | --- | --- |
| **Current symmetric frame** | Solid-start optimization at 30% material, centered 15 × 15 mm fixture, five load cases, mirrored design updates. | [Snapshots](symmetric_frame/evolution_snapshots.png), [GIF](symmetric_frame/evolution.gif), [density CSV](symmetric_frame/solid_start_final_density.csv) |
| Earlier small-fixture study | 10 × 10 mm clamp, two load cases. The solid-start run has its own final density. Separate fixed-budget runs use the 30%, 40%, and 50% targets. | [Solid-start density](solid_start_final_density.csv), [evolution](evolution_snapshots.png), [fixed-budget run summary](chassis_summary.txt) |
| Fixture comparison | Reanalysis of solid/void frames under matched loads. Includes both fixture sizes and the solid starting plate. | [Comparison table](support_comparison.csv), [figure](support_comparison.png), [reanalysis script](../compare_supports.py) |
| Earlier full-clamp study | All nodes in the 100 × 35 mm electronics rectangle clamped. Two motor-load cases. | [Archived run](full_rectangle_clamp/), [summary](full_rectangle_clamp/chassis_summary.txt) |
| Solver benchmarks | Tests of the plate element, cantilever response, mesh convergence, and shear locking. | [Numerical results](verification_summary.txt), [locking comparison](C_shear_locking_study.png) |

In this directory, the unprefixed evolution files and the `chassis_*` and `optimized_density_vf*` files belong to the **10 mm** study. The X-plate is a constructed comparison geometry. The starting design for the current optimization is the full square plate.
