# Quadcopter chassis topology optimization

Cornell MAE 4700 project by Alexander Barry and Toby Huynh. A Python MITC4 plate-bending solver and SIMP optimizer turn a solid 200 × 200 × 3 mm plate into a four-arm frame under transverse motor thrust.

## Current design — symmetric frame, December 5, 2026

![Evolution from a solid plate to the current symmetric four-arm frame](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/symmetric_frame/evolution_snapshots.png)

[Animation](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/symmetric_frame/evolution.gif) · [Final density grid](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/symmetric_frame/solid_start_final_density.csv) · [Python source](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/) · [Results by study](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/README.md)

The centered 15 × 15 mm clamp restrains 49 nodes. The 100 × 35 mm electronics region and four 30 × 30 mm motor pads remain solid. The optimization weights equal thrust at 50% and four single-high-motor maneuvers at 12.5% each. Design updates enforce reflection symmetry across both plate centerlines. On the 80 × 80 mesh, the solid-start run met its maximum-change criterion of 0.01 after 97 iterations at a 30% filtered material fraction. At a 0.5 cutoff, the retained elements form one connected frame with exact left–right and top–bottom symmetry.

## Reproduce the current result

From the [solver directory](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/), with NumPy, SciPy, Matplotlib, Pillow and pytest installed, run:

```sh
python -m pytest -q
python make_evolution.py
```

The script uses `SYMMETRIC_SETUP` in [chassis_setup.py](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/chassis_setup.py) and writes to [results/symmetric_frame/](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/symmetric_frame/). The eight tests cover the plate solver, sensitivities, protected material, and fixture and load definitions. The [code walkthrough](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/WALKTHROUGH.md) explains the modules. Its archived numerical examples refer to earlier geometries.

## Project files

| Item | Where to look |
| --- | --- |
| Current simulation | [Solver and optimization scripts](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/) and [symmetric outputs](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/symmetric_frame/) |
| Earlier experiments | [Results index](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/README.md) identifies the 10 mm fixture, full-rectangle clamp, X-plate test, and plate benchmarks. |
| Modeling and verification | [Model assumptions](MODEL_ASSUMPTIONS.md), [verification record](VERIFICATION.md), and [original milestone plan](PROJECT_PLAN.md) |
| Report | [Word snapshot](MAE%204700%20Final%20Report.docx) and [live report](https://docs.google.com/document/d/1MYqL0jacPWdlYlPGrlUcpZ0_9YCf79qqNvk5ZRyt-eo/edit). The exported results section describes the earlier full-rectangle clamp. Use the current simulation links above for the symmetric study. |
| Presentation | [PowerPoint draft](MAE%204700%20Final%20Presentation.pptx) and [live presentation](https://docs.google.com/presentation/d/1ZpzxBK89RJB3YjdeHP4MXaa2GxS0P_KHJYXwj_F9ztM/edit). The current animation is linked above. |
| Original Drive materials | [Claude Outputs](Claude%20Outputs/) contains the original ZIP and PDF walkthrough. The extracted solver has subsequent project changes. The two top-level evolution images are presentation copies of the current run. |
