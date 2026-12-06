# Quadcopter chassis topology optimization

Cornell MAE 4700 project by Alexander Barry and Toby Huynh. A Python MITC4 plate-bending solver and SIMP optimizer turn a solid 200 × 200 × 3 mm plate into a four-arm frame under transverse motor thrust.

## Current design — symmetric frame, December 5, 2026

![Evolution from a solid plate to the current symmetric four-arm frame](plate_topopt/results/symmetric_frame/evolution_snapshots.png)

[Animation](plate_topopt/results/symmetric_frame/evolution.gif) · [Final density grid](plate_topopt/results/symmetric_frame/solid_start_final_density.csv) · [Python source](plate_topopt/) · [Results by study](plate_topopt/results/README.md)

The centered 15 × 15 mm clamp restrains 49 nodes. The 100 × 35 mm electronics region and four 30 × 30 mm motor pads remain solid. The optimization weights equal thrust at 50% and four single-high-motor maneuvers at 12.5% each. Design updates enforce reflection symmetry across both plate centerlines. On the 80 × 80 mesh, the solid-start run met its maximum-change criterion of 0.01 after 97 iterations at a 30% filtered material fraction. At a 0.5 cutoff, the retained elements form one connected frame with exact left–right and top–bottom symmetry.

## Reproduce the current result

Install NumPy, SciPy, Matplotlib, Pillow and pytest. From `Project/`, run:

```sh
cd plate_topopt
python -m pytest -q
python make_evolution.py
```

The script uses `SYMMETRIC_SETUP` in [chassis_setup.py](plate_topopt/chassis_setup.py) and writes to [results/symmetric_frame/](plate_topopt/results/symmetric_frame/). The eight tests cover the plate solver, sensitivities, protected material, and fixture and load definitions. The [code walkthrough](plate_topopt/WALKTHROUGH.md) explains the modules. Its archived numerical examples refer to earlier geometries.

## Project files

| Item | Where to look |
| --- | --- |
| Current simulation | [Solver and optimization scripts](plate_topopt/) and [symmetric outputs](plate_topopt/results/symmetric_frame/) |
| Verification data | [Benchmarks](plate_topopt/results/verification_summary.txt) and [symmetric-frame verification](plate_topopt/results/symmetric_frame/verification/README.md), including commands for reproducing the study data |
| Material budget study | [40 × 40 comparison with the full electronics rectangle retained](plate_topopt/results/symmetric_frame/40x40_rectangle_sweep/40x40_rectangle_sweep.png) and [results table](plate_topopt/results/symmetric_frame/40x40_rectangle_sweep/summary.csv) |
| Earlier experiments | [Results index](plate_topopt/results/README.md) identifies the 10 mm fixture, full-rectangle clamp, X-plate test, and plate benchmarks. |
| Modeling and verification | [Model assumptions](MODEL_ASSUMPTIONS.md), [verification record](VERIFICATION.md), and [original milestone plan](PROJECT_PLAN.md) |
| Report | [Word snapshot](MAE%204700%20Final%20Report.docx) and [live report](https://docs.google.com/document/d/1MYqL0jacPWdlYlPGrlUcpZ0_9YCf79qqNvk5ZRyt-eo/edit). The exported results section describes the earlier full-rectangle clamp. Use the current simulation links above for the symmetric study. |
| Presentation | [PowerPoint draft](MAE%204700%20Final%20Presentation.pptx) and [live presentation](https://docs.google.com/presentation/d/1ZpzxBK89RJB3YjdeHP4MXaa2GxS0P_KHJYXwj_F9ztM/edit). The current animation is linked above. |
| Presentation graphics | [Plots and diagrams](presentation_figures/) used in the slides |
| Reference materials | [Original solver ZIP and PDF walkthrough](reference_materials/). Use `plate_topopt/` for the maintained solver and current results. |
