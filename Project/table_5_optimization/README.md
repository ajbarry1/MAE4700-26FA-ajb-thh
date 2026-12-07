# Mesh check reproduction package (Table 5 and Figure 5)

MAE 4700 final project, Alexander Barry and Toby Huynh. This package reproduces the mesh check in Section 4.3 of the report: the full topology optimization repeated from a solid plate on an 80 × 80 mesh and on a 160 × 160 mesh with the same 7.5 mm filter radius.

The scripts generate the PNG figures locally. The original figures are available in the [Drive archive](https://drive.google.com/file/d/1SVHfw6e3y1TBXt5zDco5fGxyiV_9-fFR/view).

## What is in the package

| Path | Contents |
| --- | --- |
| `code/` | Unmodified copy of the repository solver modules (`topopt.py`, `element.py`, `fea.py`, `mesh.py`, `chassis_setup.py`). SHA-256 prefixes match the repository: topopt 57772c48cc37, element 265088345e0e, fea f6fba9cacb38, mesh 7178657cd4dc, chassis_setup 0ad2c0345ba0. |
| `config.json` | Run settings (volume fraction, continuation step, SIMP exponent, filter radius, move limit, tolerance, threshold, stress exclusion). The geometry, material, and loads are read from `code/chassis_setup.py` (`SYMMETRIC_SETUP`), and `postprocess.py` prints them back from the built model. |
| `run_optimization.py` | Runs one fresh optimization: `python run_optimization.py 80` or `python run_optimization.py 160`. |
| `postprocess.py` | Builds the comparison table, the configuration check, the peak stress location, the fixed-geometry cross-check, and the figures. |
| `run_all.sh` | Runs everything in order. |
| `requirements.txt` | Library versions used (Python 3.13.18, numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2). |
| `outputs/n80/`, `outputs/n160/` | `history.csv` (every iteration), `density_filtered.csv` (final filtered densities, row 0 at y = 0), `mask_binary.csv` (density > 0.5), `run_info.json`. |
| `outputs/table5_comparison.csv` | Reported vs reproduced value for every Table 5 row, with unrounded percentage changes. |
| `outputs/audit_report.txt` | Full text output of `postprocess.py`. |
| `outputs/figure5_regenerated.png` | Figure 5, regenerated from the density files. Top: filtered densities. Bottom: binary masks. |
| `outputs/peak_stress_location.png` | Equal-thrust von Mises stress on both binary frames, peak marked. |
| `outputs/fixed_geometry_check.csv` | Separate study: the 80 × 80 binary frame subdivided onto the 160 × 160 mesh and solved again, no re-optimization. |
| `original_run/` | Read-only copies of the files from the original run (see below). |

## How to regenerate the table and figure

```
pip install -r requirements.txt
sh run_all.sh
```

This takes about 1 minute for 80 × 80 and about 25 minutes for 160 × 160 on one core. To rebuild only the table and figures from the saved densities, run `python postprocess.py` (about 1 minute).

## Definitions used for every reported quantity

- **Iteration at stopping criterion:** the first iteration in `history.csv` where the largest change in any design variable is below 0.01 and the continuation target has reached 30%. This is the same test that `topopt.optimize` uses to stop.
- **Filtered density:** ρ̃ = (H x)/Hs, with the protected pads and electronics rectangle set to 1.
- **Binary mask:** an element is solid if ρ̃ > 0.5. Material kept and mass come from the mask (mass = solid elements × element area × 3 mm × 1,600 kg/m³).
- **Compliance before thresholding:** C = Σ wₖ Fₖᵀuₖ with SIMP factors 10⁻⁹ + ρ̃³(1 − 10⁻⁹). This is the optimizer's own final value.
- **Compliance after binary reanalysis:** the same sum, with factor 1 for solid elements and 10⁻⁹ for void elements.
- **Pad deflection:** for each motor pad, the arithmetic mean of the transverse deflection w over every node of that pad's elements, each node counted once (unweighted nodal mean). The table gives the largest of the four pad means. "Worst maneuver" is the largest over load cases 2 to 5, which are mirror images of each other.
- **Stress:** equal-thrust case (case 1), surface von Mises stress at each element center (σ = ±6M/t², solid material), on the binary frame. Population: solid elements whose centers lie outside the fixture square grown by 5 mm on every side, on both meshes. That is 2 elements on the 80 × 80 mesh and 4 on the 160 × 160 mesh. The 99th percentile uses numpy's default linear interpolation over that population (1,752 and 7,036 elements). The peak is the same for exclusions of 2.5, 5, and 7.5 mm.

## Original run files (`original_run/`)

Found and preserved: `run_fine.py` (the original 160 × 160 script), `log160.txt` (its terminal output, printed every 10 iterations plus the final line), `density_n160.csv` (its final filtered density), `compare.py` (the original postprocessing), and `density_n80_repo.csv` (the repository's saved 80 × 80 density). Not saved by the original run: a full per-iteration history, the binary masks, and the library versions. These are produced by this package.

The fresh rerun here reproduced the original 160 × 160 density exactly (maximum difference 0.0), and the 80 × 80 rerun matched the repository density to 5 × 10⁻¹⁰.
