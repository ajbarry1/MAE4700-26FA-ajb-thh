# MAE 4700 final report and presentation — partner implementation checklist

December 6, 2026 · Alexander Barry and Toby Huynh

Use this checklist to finish the live report and slides for the center-held quadcopter frame project. Start with the fine-mesh evidence decision. It determines which results belong in the report summary and what the presenters can say about stress.

[Edit the live report](https://docs.google.com/document/d/1MYqL0jacPWdlYlPGrlUcpZ0_9YCf79qqNvk5ZRyt-eo/edit) · [Edit the live slides](https://docs.google.com/presentation/d/1ZpzxBK89RJB3YjdeHP4MXaa2GxS0P_KHJYXwj_F9ztM/edit) · [Open the project Drive folder](https://drive.google.com/drive/folders/1yIml5hU_XQVdn5qLNDmVPMx_Vj3_q_sI)

## Implementation order

- [ ] Resolve whether the 328-iteration fine-grid optimization can be reproduced. Use the decision and numerical table in section 1.
- [ ] Package the code and data, insert the submission link, and add a team-confirmed AI disclosure. See section 2.
- [ ] Apply the report edits in section 3 and slide edits in section 4. Use section 5 to check the numbers.
- [ ] Export the final report and deck. Check subscripts, page breaks, table headers, and speaker notes. Open the code link and animation using the accounts that will need them.

## 1. Resolve the two mesh studies before submission

The report and slide 12 change different things when they refine the mesh. Both are legitimate engineering questions. The distinction explains how compliance can move in opposite directions.

| Quantity | 80 × 80 frame | 160 × 160, identical binary geometry | 160 × 160, independently optimized geometry |
|---|---:|---:|---:|
| Evidence | Archived density and reanalysis | Executable study and per-case CSVs | Figure and rounded table in report §4.4 |
| Mass | 55.56 g | 55.56 g | 55.8 g reported |
| Filtered optimizer compliance | 0.047280 N·m | No optimization in this column | 0.04736 N·m reported |
| Thresholded frame compliance | 0.039438 N·m | 0.040233 N·m (+2.02%) | 0.03876 N·m (−1.7% reported) |
| Highest mean pad deflection, equal thrust | 1.370 mm | 1.397 mm (+2.01%) | 1.346 mm (−1.7% reported) |
| Highest mean pad deflection, worst maneuver | 1.395 mm | 1.424 mm (+2.06%) | 1.372 mm (−1.6% reported) |
| Peak equivalent stress, equal thrust | 33.34 MPa | 38.59 MPa (+15.74%) | 35.7 MPa (+6.9% reported) |

**Change §§3.5, 4.4 and 5.** Give each study a descriptive heading. In the fixed-geometry study, every coarse solid or void cell becomes four matching fine cells. This isolates the effect of analysis resolution on the stair-stepped geometry. In the reoptimization, the finer grid can redistribute material and move the boundary. Its differences include changes in both shape and analysis resolution. Two mesh levels give an observed change for each quantity. They do not establish mesh independence or a converged peak stress.

**Evidence needed to retain the reoptimization result.** Collect the exact script and invocation, 160 × 160 final filtered density, iteration history and stopping change, threshold rule, fine solid-cell count, and per-case postprocessing output. Confirm the 7.5 mm physical filter and the same 5 mm physical stress exclusion on both meshes. The legacy comparison routine defines its exclusion as two elements, which becomes 2.5 mm on the fine mesh. The fixed-geometry study explicitly holds the exclusion at 5 mm. A missing detail in the report does not establish which rule the separate run used.

I found the figure and table in the live report, but no corresponding 328-iteration history or fine density in the inspected project files. If those files can be recovered, present both studies. If they cannot be supplied or reproduced before submission, use the verified fixed-geometry study for the main claim and remove the unsupported fine-optimization figures from the conclusion. Never use the 328 iterations as a description of slide 12.

## 2. Requirements and reproducibility

| Priority | Finding | Completion condition |
|---|---|---|
| Required | The report still says “Github link when finalized” at the beginning of §4. | Replace it with a working link to the submitted Project version. Pin the final commit or supply a self-contained archive. Check access from an account with the grader’s permissions. |
| Required | The handout asks for the materials needed to reproduce the main results. The linked repository README was retrievable, but GitHub main returned 404 for the exact local paths to both symmetric_studies.py and verification/mesh_summary.csv. The top-level README currently gives only the regression and frame-evolution commands. | Include the verification driver, plotting driver, final density, data and environment instructions. Link or package the separate fine optimizer run if retained. Confirm a fresh checkout/archive can reproduce the tables and charts. |
| Required | The live report ends with the summary and three references. It has no generative-AI disclosure. | Add a short, team-confirmed account of which tools assisted which tasks, one important correction or check, and how the students verified the output. The symmetric loads, benchmark comparisons and finite-difference checks are documented examples the team can explain. |
| For the presentation | The supplied course handout gives no presentation duration, slide-count rule or slide rubric. Its one-page rule, 12-point font, margins and cover instructions belong to the proposal. | Use any separate instructor announcement for talk logistics. The handout sets no final-report length limit. |
| Optional | ANSYS is an optional comparison under the selected code-development option. | Keep it in future work. The existing analytical references, locking study, refinement and derivative checks support the current numerical project. |

Suggested run order from the extracted solver directory, after installing the documented dependencies:

~~~sh
python -m pytest -q -p no:cacheprovider
python verify.py
python make_evolution.py
python symmetric_studies.py history
python symmetric_studies.py mesh
python symmetric_studies.py derivatives
python plot_symmetric_studies.py
~~~

The history command reruns the symmetric optimizer to record aligned results. The mesh command starts from the saved thresholded geometry. Include NumPy, SciPy, Matplotlib, Pillow and pytest, and the versions actually tested. These commands cover the checked numerical studies; any independent 160 × 160 optimization needs its own instructions. Label exported Word and PowerPoint snapshots clearly if the submission package also includes the live deliverables.

## 3. Implement the report edits

- [ ] **§§1.1–1.4** — The engineering question is clear. Shorten or source general claims about hobby frames, flight time and the capabilities of commercial packages. The project measures static structural response. It does not quantify endurance or payload. Expand SIMP consistently as *solid isotropic material with penalization*.

- [ ] **§§2.1–2.4** — Preserve the stated tilt convention. For the implemented variables, the transverse shear is ∇w − θ. Add a small node-order/DOF key if needed for a reader to reproduce the element: nodes (+1,+1), (−1,+1), (−1,−1), (+1,−1), each carrying [w, θx, θy]. Use the same notation in the element matrices and figure.

- [ ] **§2.5** — The generic clamped-edge derivation uses an essential boundary Γu. On the chassis, the solver constrains all nodes within an **interior square patch** on the intact mesh. Say this explicitly. The external plate edges are free, and the motor pads carry area pressure.

- [ ] **§2.6** — The displayed A/C and B/D interpolation and Jacobian layout agree with element.py. In the explanation, distinguish sampling each covariant component at its associated midsides from evaluating the resulting assumed shear at the 2 × 2 Gauss points. Identify the four tying points in a small diagram or refer to slide 3’s diagram.

- [ ] **§2.7, SIMP and filter** — Qualify “never becomes singular.” The small stiffness floor retains a stiffness contribution in nominal voids, while adequate constraints must also remove rigid modes. Explain the passive override after filtering. The 7.5 mm radius regularizes feature size and promotes smoothness. It does not guarantee a particular binary arm width or identical designs on different grids.

- [ ] **§2.7, sensitivities** — Correct “a single finite element solution.” Each design uses one stiffness factorization and **five load-case solutions**. The derivative sums five weighted contributions. Use one symbol for the element displacement vector throughout. The term qₑ,ₖᵀ Kₑ⁰ qₑ,ₖ is a quadratic form with the full-solid stiffness. Actual element strain energy is half that quantity times the current SIMP stiffness factor.

- [ ] **§2.7, filter chain rule** — State that fixed physical densities give zero derivative, other derivatives can be zero as well, and compliance sensitivities are nonpositive under the stated assumptions. The code applies the **transpose of the normalized filter** to derivatives. Its forward density filter and derivative mapping need different normalization placement. For symmetry-tied variables, the OC ratio uses contributions from the whole reflection group.

- [ ] **§§2.7 and 3.3, OC update** — Replace “volume constraint is met exactly” with “to the bisection tolerance.” At iteration 35 the saved fraction is 0.30000000296. State both stopping conditions: the final target has been reached and the largest change in a raw design variable is below 0.01. This is a numerical stopping criterion, not a proof of global optimality.

- [ ] **§§2.8, 3.1–3.2** — Label the material equivalent isotropic and the thrusts assumed static design loads. Drop “hover” from the table’s equal-thrust label unless a separate gravity/inertia-balanced flight model is supplied. Identify motors 1–4 as bottom-left, bottom-right, top-right, top-left. Report 49 constrained nodes on the coarse mesh and 169 on the fine mesh.

- [ ] **§§3.3–3.4** — Replace “buildable frame” with “connected binary frame used for reanalysis.” A density cutoff alone establishes neither machinability nor a minimum fillet radius. Define the 30% target as the mean physical density over the full plate, including protected areas. The binary frame retains 28.9375%.

- [ ] **§3.5** — State the uniform pressure for benchmark C, 1,000 Pa. Identify beam theory as a slender-strip reference and 0.00126 as the rounded classical plate coefficient. Describe the finite-difference check on the current five-load symmetric problem separately from the older component check.

- [ ] **§§3.5 and 5, linearity** — The fine-grid pad mean of 1.424 mm is about 0.47 times the 3 mm thickness. It is a pad mean, not necessarily the maximum displacement anywhere on the plate. Use it to motivate a small-deflection limitation. The magnitude or direction of a geometric-nonlinearity correction has not been established.

- [ ] **§4.2** — Add the history figure and a one-sentence interpretation. At iteration 35, filtered compliance is 0.060118 N·m. It falls to 0.047280 N·m by iteration 97 at the same material budget, a 21.35% decrease. The 0.039438 N·m value belongs to a separate binary-frame solve.

- [ ] **§4.3, Table 4** — Change “largest pad deflection” to “largest mean pad deflection.” The code takes the arithmetic mean over each pad’s unique nodes, then the maximum over pads. “Cases 2 to 5” means the worst of the four maneuvers for the named metric. Correct the maneuver frame/plate deflection ratio from **5.37 to 5.36** using full precision. Mark the table as 80 × 80.

- [ ] **§§4.3–4.4** — Define peak stress as the maximum recovered **surface von Mises stress sampled at retained element centers** beyond the square fixture plus its buffer. Name the load case whenever stating a peak. Equal thrust gives the highest frame stress here, while a one-high-motor maneuver gives the highest pad mean. These are different maxima.

- [ ] **§4.4** — Add the mesh results from section 1 of this audit, the five-case directional check, and an equilibrium check. Across 20 fixed-geometry solves the largest absolute vertical imbalance was 6.22 × 10⁻⁸ N, against total thrusts of 25 or 40 N. The existing eight tests passed again. Report the standalone derivative sweep separately from the pytest count.

- [ ] **§5** — Replace “within 1.1%” and “within 0.6%” with the measured differences, **1.14% below** the beam value and **0.61% above** the rounded plate reference. Attribute 0.015% to the earlier generic sensitivity check if retained. Give the current symmetric five-case results their own sentence. Bound the engineering conclusion to this fixture, material and set of forces.

- [ ] **§6 and exported PDF** — Tie references to specific methods and benchmarks in the text. Add figure/table numbers and captions where missing, including the baseline comparison and the mesh comparison. In the 14-page export the mesh table breaks across pp. 13–14 without its headings on p. 14. The §4.4 heading is stranded at the bottom of p. 12. On p. 6 some inline load-case subscripts render as empty squares. Use equation formatting or ordinary text subscripts and inspect the final PDF again.


## 4. Implement the presentation edits

- [ ] **1 and 9** — The opening asks how much stiffness remains. The conclusion gives mass and displacement. Answer the opening question directly: the thresholded frame uses 28.94% of the material and has **5.99× the solid plate’s weighted compliance** on the 80 × 80 mesh. If using a stiffness percentage, explicitly define a reciprocal weighted-compliance index. It is 16.69% of the original on the coarse mesh and 16.39% on the fine fixed-geometry mesh. This index is specific to the load weights and fixture.

- [ ] **2** — The geometry, fixture, load values and weights agree with the solver. Make “only the blue patch restrains deflection and both rotations” audible. Briefly identify the equivalent-isotropic material, since a listener could otherwise assume laminate properties and ply directions were modeled.

- [ ] **3** — The midside assignments and directions of interpolation match the code. Define MITC4 aloud, and explain that the two rotations describe how the normal tilts. The colored arrows in the diagram can be mistaken for applied forces. Label them as interpolation directions or make this clear in the narration.

- [ ] **4** — The three stages, final target and stopping iteration agree with the stored history. Explain the gray-to-solid transition and define SIMP once. Rehearse the Drive animation with the presenting account. The three static snapshots already cover its scientific content.

- [ ] **5** — The 5.649 mm FE tip mean and 5.7143 mm beam result support the 1.14% statement. The curve is analytical; the FE result is the measured tip comparison. The 2% pytest criterion is applied to a 40 × 4 strip. The plotted 80 × 8 result comes from the benchmark sweep. Clarify that distinction in the speaker note.

- [ ] **6–7** — The final cantilever refinement change (+0.040%), clamped-plate reference difference (+0.61%) and thin-limit MITC4 ratio (1.0014) agree with the log. Slide 6’s rounded theory reference belongs to the thin-plate solution, and t/L = 0.01 describes the FE comparison. Slide 7’s plain-Q4 ratio rounds to zero at the thinnest case. Keep the zero-based response axes and the explicit logarithmic thickness axis.

- [ ] **8** — The coarse-mesh three-bar comparisons agree with the data. Define weighted compliance as the sum of each case’s load-vector/displacement-vector dot product times its weight. Label the displacement as the **highest pad mean under equal thrust**. Use the 5.99× ratio as the spoken answer to slide 1.

- [ ] **10** — **Correct the speaker note.** It calls the five-case derivative slide “pending,” although slide 13 is complete. Say “The five-case symmetric directional derivative check is on slide 13.” Distinguish the eight pytest cases from additional benchmark and study scripts.

- [ ] **11** — Endpoints, stopping threshold and 21% fixed-budget decrease are supported. Explain that compliance initially rises as material is removed and then falls once the 30% budget is held. This history shows termination under the stated rule.

- [ ] **12** — Retitle “Mesh sensitivity of the same thresholded frame” or put “fixed binary geometry” in the subtitle. The +2.06% maneuver pad result and +15.74% equal-thrust stress result are correct. Bring the stress limitation onto the main conclusion if the talk makes any strength claim.

- [ ] **13** — The two derivatives meet the criterion in the designated step window. The footnote values are **relative errors expressed as fractions**. Label those units and label the band 10⁻³ to 10⁻⁴ if space permits. Near the electronics, the compliance error at the smallest step, 10⁻⁶, is 0.147%, above the 0.1% criterion. Avoid a spoken claim that every trial passed.


The live deck has 13 slides and speaker notes on every slide. Slides 1–9 form the main talk, followed by four backup slides. The current plots already use the appropriate full-scale or explicitly labeled error views. Adding another broad chart redesign has lower priority than fixing the evidence and labels above.

## 5. Verified figures for use in either deliverable

| Check | Reconciled value |
|---|---|
| Design geometry | 200 × 200 × 3 mm, centered 15 × 15 mm fixture, 100 × 35 mm protected electronics, four 30 × 30 mm pads |
| Material and load assumptions | E = 60 GPa, ν = 0.30, mass density 1,600 kg/m³. Equal thrust has weight 0.5. Each of four one-high permutations has weight 0.125. |
| Shape | 1,852 of 6,400 coarse cells survive the >0.5 physical-density threshold. One edge-connected component. Largest continuous mirror discrepancy 1.67 × 10⁻¹⁵. |
| Coarse reference | 192.00 → 55.56 g, mass saving 71.06%. Weighted compliance 0.006583 → 0.039438 N·m. Equal-thrust maximum pad mean 0.226 → 1.370 mm. |
| Electronics under equal thrust | Maximum absolute displacement on the protected rectangle rises from 0.0513 mm to 0.2144 mm on the 80 × 80 mesh. The fixed-geometry fine frame gives 0.2167 mm. This answers a project-specific question about how the solid electronics area bends outside the small fixture. |
| Directional derivatives | Three symmetric directions at one seeded interior design. Maximum relative errors over both designated steps are 4.41 × 10⁻⁶ for weighted compliance and 6.96 × 10⁻¹⁰ for mean filtered volume. These are 0.000441% and 0.0000000696%. |

## 6. What additional analysis is actually necessary?

For the present Option A question, the completed studies support a bounded mass, compliance and deflection conclusion. The essential remaining numerical task is to substantiate or withdraw the separately reported fine-grid reoptimization. The remaining submission tasks are evidence packaging, disclosure and editorial reconciliation.

- **If claiming superior performance against another frame**, compare against a justified same-material-budget design under the same fixture and loads. The solid square answers the stated mass–stiffness question. The random X-plate need not be promoted to the baseline.
- **If claiming a strength margin or a flight-ready part**, the current center-held equivalent-isotropic calculation is insufficient. This would need a physical attachment and load model, appropriate laminate failure data, and locally resolved stresses. These are beyond the present numerical verification objective.
- **If making a quantitative claim about nonlinear deflection or manufacture**, supply the corresponding nonlinear or reconstructed-geometry reanalysis. Otherwise retain them as limitations. A commercial-solver comparison remains an optional extension.


## Where to find the evidence

The solver directory in the Project package is `plate_topopt/`. From there, open `results/verification_summary.txt` for the benchmarks and `results/symmetric_frame/verification/README.md` for the current five-load studies. Use `mesh_summary.csv` for absolute values, `mesh_change.csv` for refinement percentages, `optimizer_history.csv` for iterations, and `derivative_check.csv` for gradient errors. These four CSVs belong in that verification directory. If your checkout lacks them, obtain the current Project package from your teammate before finalizing the submission link.

[GitHub Project directory](https://github.com/ajbarry1/MAE4700-26FA-ajb-thh/tree/main/Project) · Course handout: *MAE 4700/5700 Fall 2026 — Final Project Information*, “Project work and final deliverable.”
