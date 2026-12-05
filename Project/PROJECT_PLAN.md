# Project Plan

## 1. Objective and approved direction

Develop a verified Python Reissner–Mindlin plate-bending solver using MITC4
shear interpolation, then implement SIMP compliance minimization for a flat,
constant-thickness quadcopter chassis.

The three-DOF plate formulation and Bathe–Dvorkin primary reference are approved.

Primary formulation reference:

Bathe, K.-J., and Dvorkin, E. N. (1985).
DOI: 10.1002/nme.1620210213.

The exact source-to-code convention mapping remains to be documented in Step 1.

The initial implementation is a plate-bending solver. A membrane-plus-plate
flat-shell extension is optional future work and is not required by this plan.

## 2. Milestone status

- **NOT STARTED**: Milestone work has not begun.
- **IN PROGRESS**: Definition, implementation, or verification is underway.
- **READY FOR REVIEW**: Required evidence has been recorded for user review.
- **ACCEPTED**: The user explicitly accepted the milestone and its evidence.
- **BLOCKED**: A specific unresolved dependency prevents progress.

Approval of the element choice does not mean that the complete model,
implementation, or any verification test has been accepted.

### Implementation and evidence as of December 3, 2026

For the current December 5 symmetric design and its five load cases, see the [project overview](README.md). The following entry records the earlier two-load-case study.

The [Python implementation](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/WALKTHROUGH.md) covers local element stiffness, global FEA, stress recovery, density filtering, sensitivities, Optimality Criteria updates, and chassis runs for two load cases. The archive includes three optimized density grids and comparisons with an X-plate and a full solid plate.

The current primary study starts from the solid square plate and follows its optimization into a four-arm frame while preserving the central electronics region and corner motor pads. Compare the final frame with that starting plate under the same loads and supports. Use the iteration images and animation from the solid-start run. The straight-arm X-plate is a supplementary test geometry.

The gates and per-step labels below preserve the original milestone plan. For the current deliverables, ANSYS is an optional extension after the Python analysis, report, and presentation. Track Python verification against [the verification evidence](VERIFICATION.md).

## 3. Development and regression rules

Every milestone follows:

Define → Plan → Design tests → Implement → Review → Execute → Verify →
Correct if needed → Explicit user acceptance.

All previously accepted verification tests must be rerun as regression tests
after every later milestone. Record the tested code state and results.
A milestone cannot be accepted with required regressions failing or pending.

This requirement includes accepted manual or external checks. If a required
check cannot be rerun, identify the missing evidence rather than silently
treating the old result as a new regression pass.

## 4. Verification sequence and gates

### Gate A: Local element readiness, after Step 8

Required:

- mesh, interpolation, mapping, quadrature, and constitutive checks;
- single-element rigid motions and stiffness nullspace;
- local strain/energy checks;
- MITC4 tying-point and transformation checks; and
- material and thickness scaling.

These checks use element arrays directly. They do not require global assembly,
boundary-condition machinery, or a displacement solver.

Passing Gate A permits work on global FEA. It does not establish global
patch-test performance, freedom from locking, or benchmark accuracy.

### Early global checks, after Step 11

Once assembly, loads, boundary conditions, and the solver exist:

- execute connected-patch and assembled-nullspace tests;
- begin the aluminum cantilever strip and square cantilever plate checks; and
- check residuals, reactions, and energy identities.

These are early executions of Step 14 tests. Step 14 is not accepted until its
full evidence, including result recovery, locking, convergence, and independent
comparison, is complete.

### Gate B: Verified FEA, after Step 14

Require connected-patch verification, the two aluminum cantilevers, an
established plate benchmark, thickness/locking studies, mesh convergence,
equilibrium, energy checks, and independent ANSYS comparison.

Do not begin topology optimization before Gate B is accepted.

### Gate C: Verified optimization, after Step 21

Require interpolation, objective, sensitivity, filter, update, and integrated
plate-optimization checks.

### Gate D: Chassis studies, after Step 26

Require approved geometry, loads, support definitions, passive regions,
multiple-case handling, and reproducible results.

### Gate E: Final comparison, after Step 31

Require traceable reconstructed geometry, comparable analyses, documented
parameter studies, and supported engineering conclusions.

## 5. Acceptance-criterion policy

The detailed verification matrix is in `VERIFICATION.md`.

Use:

- exact comparisons for integer indexing and Boolean masks;
- scaled floating-point bounds for algebraic identities;
- dimensionally scaled eigenanalysis for nullspaces;
- backward-error and conditioning checks for linear solves;
- step-size sweeps for finite-difference sensitivities;
- mesh sequences and reference-error budgets for solution comparisons; and
- explicit feasibility and stopping criteria for optimization.

Numerical thresholds remain TBD until justified for the corresponding test.
They must be recorded before the implementation result is judged.

Do not demand strict monotonic convergence for every quantity or mesh family.
Require an explained convergent trend and investigate oscillation or stagnation.

## 6. Phase 1 — Project setup and plate-element foundations

### Step 1 — Define the physical and mathematical model

- **Purpose:** Finalize theory, conventions, physical assumptions, and scope.
- **Dependencies:** Project brief, approved formulation, primary reference.
- **Deliverable:** Updated `MODEL_ASSUMPTIONS.md` with a source-to-code mapping
  for coordinates, nodes, rotations, strains, resultants, and integration.
- **Verification:** Dimensional and sign review; identify the three plate rigid
  motions; check representation of intended transverse loads.
- **Acceptance:** No unresolved convention needed by Steps 3–8. Unknown chassis
  dimensions, material values, loads, and center-support details remain
  explicitly TBD with documented later dependencies.
- **Original review status:** IN PROGRESS — element choice and primary reference approved.

### Step 2 — Initialize the repository

- **Purpose:** Establish a small, reproducible Python package and test layout.
- **Dependencies:** Agreed scope and conventions from Step 1.
- **Deliverable:** Proposed directories, dependency declaration, test setup,
  and environment instructions, inserted manually by the user.
- **Verification:** Package import and test discovery in the documented
  environment.
- **Acceptance:** Reproducible setup and a passing infrastructure smoke test;
  no numerical capability claimed.
- **Original review status:** NOT STARTED.

### Step 3 — Implement the structured surface mesh generator

- **Purpose:** Generate rectangular Q4 meshes with predictable numbering.
- **Dependencies:** Approved node-order, coordinate, indexing, and unit rules.
- **Deliverable:** Coordinates of shape `(n_nodes, 2)` and connectivity of shape
  `(n_elements, 4)`, with a documented interface.
- **Verification:** MESH-01–03.
- **Acceptance:** Exact counts/connectivity; correct coordinates, boundaries,
  shared edges, and orientation; invalid inputs rejected.
- **Original review status:** NOT STARTED.

### Step 4 — Implement Q4 shape functions

- **Purpose:** Supply the interpolation basis for geometry and nodal fields.
- **Dependencies:** Source-consistent natural-node convention.
- **Deliverable:** Shape values and natural derivatives.
- **Verification:** SHAPE-01–02.
- **Acceptance:** Nodal interpolation, partition of unity, derivative sums,
  and affine-field reproduction meet justified algebraic error bounds.
- **Original review status:** NOT STARTED.

### Step 5 — Implement mappings and numerical integration

- **Purpose:** Transform derivatives and integrate element quantities.
- **Dependencies:** Steps 3–4.
- **Deliverable:** Jacobians, physical derivatives, quadrature, and geometry
  validation.
- **Verification:** MAP-01–03 and QUAD-01.
- **Acceptance:** Independent affine mappings and polynomial integrals agree;
  invalid mappings are rejected under the documented geometric criterion.
- **Original review status:** NOT STARTED.

### Step 6 — Implement plate constitutive matrices

- **Purpose:** Represent isotropic bending and transverse shear.
- **Dependencies:** Approved material and strain conventions.
- **Deliverable:** Bending and shear matrices with property validation.
- **Verification:** MAT-01–03.
- **Acceptance:** Correct entries, symmetry, positive definiteness, units,
  and separate E, t^3, and t scaling.
- **Original review status:** NOT STARTED.

### Step 7 — Implement element stiffness

- **Purpose:** Construct the 12 × 12 plate stiffness using source-consistent
  bending and MITC4 assumed shear.
- **Dependencies:** Steps 4–6 and the completed convention mapping.
- **Deliverable:** Bending and shear strain-displacement operators and
  element stiffness, retaining separate bending/shear contributions.
- **Verification:** Direct intermediate-value checks against independently
  calculated regular and skew-element cases.
- **Acceptance:** Traceable derivation, correct dimensions, and successful
  implementation checks; no undocumented stabilization or mixed conventions.
- **Original review status:** NOT STARTED.

### Step 8 — Verify the single element and local operators

- **Purpose:** Establish local element correctness before global assembly.
- **Dependencies:** Step 7.
- **Deliverable:** Executed local verification suite and evidence.
- **Verification:** LOCAL-01–06.
- **Acceptance:** Three physical zero-energy modes and no additional modes on
  supported nondegenerate elements; stiffness symmetry and nonnegative energy;
  correct local strain fields, tying interpolation, transformations, and
  separate bending/shear scaling.
- **Scope limit:** No assembled patches, BC application, global solves,
  locking benchmarks, or solution-convergence studies are required here.
- **Original review status:** NOT STARTED.

## 7. Phase 2 — Complete finite element solver

### Step 9 — Implement global stiffness assembly

- **Purpose:** Map element DOFs into a sparse global system.
- **Dependencies:** Accepted Step 8.
- **Deliverable:** DOF mapping and sparse assembly.
- **Verification:** ASM-01.
- **Acceptance:** Small systems agree with independent dense assembly,
  including shared-node accumulation and global symmetry.
- **Original review status:** NOT STARTED.

### Step 10 — Implement loads and boundary conditions

- **Purpose:** Apply nodal forces, consistent edge/area loads, and prescribed
  displacement/rotation DOFs.
- **Dependencies:** Step 9 and work-conjugate DOF definitions.
- **Deliverable:** Load integration and constraint-partitioning utilities.
- **Verification:** LOAD-01 and BC-01.
- **Acceptance:** Correct total force and moment, valid constraint sets, and
  correct reduced-system construction, including a nonzero-prescription
  algebraic test if that capability is implemented.
- **Original review status:** NOT STARTED.

### Step 11 — Implement the displacement solver

- **Purpose:** Solve the constrained system and recover support reactions.
- **Dependencies:** Steps 9–10.
- **Deliverable:** Displacements, rotations, reactions, and diagnostics.
- **Verification:** SOLVE-01–03 and ENERGY-01.
- **Acceptance:** Prescribed values satisfied; scaled free residual and
  equilibrium meet justified bounds; singular systems are diagnosed.
- **Next checks enabled:** Connected patches and both early cantilever cases.
- **Original review status:** NOT STARTED.

### Step 12 — Implement result recovery

- **Purpose:** Recover curvatures, moments, shear resultants, and supported
  through-thickness stress measures.
- **Dependencies:** Local operators and Step 11.
- **Deliverable:** Gauss-point recovery with explicit units, signs, and
  evaluation locations.
- **Verification:** REC-01–02.
- **Acceptance:** Independent known-field results agree; bending stress
  integration reproduces resultants; shear resultants are not misrepresented
  as exact through-thickness shear stresses.
- **Original review status:** NOT STARTED.

### Step 13 — Implement FEA visualization

- **Purpose:** Inspect mesh, displacement, rotations, and recovered fields.
- **Dependencies:** Steps 3 and 11–12.
- **Deliverable:** Diagnostic plots with units, field locations, and deformation
  scale.
- **Verification:** VIS-01.
- **Acceptance:** Plotted data match numerical arrays; smoothing and
  extrapolation are disclosed; visualization does not modify analysis data.
- **Original review status:** NOT STARTED.

### Step 14 — Verify assembled plate behavior and convergence

- **Purpose:** Establish solver accuracy and fitness for plate optimization.
- **Dependencies:** Steps 9–13; some tests may execute immediately after Step 11.
- **Deliverable:** Connected-patch, cantilever, plate-benchmark, locking,
  convergence, and ANSYS comparison evidence.
- **Verification:** PATCH-01–02, BEND-01–02, PLATE-01, LOCK-01, CONV-01,
  ANSYS-01, plus solver/energy regressions.
- **Acceptance:** Correct assembled nullspace and patch behavior; justified
  beam-strip agreement; convergent square-plate response; established plate
  benchmark accuracy within its error budget; no locking trend within the
  tested range; consistent independent ANSYS comparison.
- **Original review status:** NOT STARTED.

## 8. Phase 3 — SIMP topology optimization

### Step 15 — Implement SIMP interpolation

- **Purpose:** Scale element stiffness with physical material density.
- **Dependencies:** Accepted Step 14.
- **Deliverable:** Interpolation and derivatives with fixed physical thickness.
- **Verification:** SIMP-01.
- **Acceptance:** Correct endpoints, derivatives, positivity, and monotonicity;
  one documented factor scales both bending and shear stiffness.
- **Original review status:** NOT STARTED.

### Step 16 — Implement compliance calculation

- **Purpose:** Calculate the force-controlled stiffness objective.
- **Dependencies:** Steps 11 and 15.
- **Deliverable:** External-work and element-energy calculations.
- **Verification:** COMP-01 and ENERGY-01.
- **Acceptance:** C = F^T u = 2U for linear, force-controlled cases with zero
  prescribed displacement, within residual/roundoff bounds.
- **Original review status:** NOT STARTED.

### Step 17 — Implement compliance sensitivities

- **Purpose:** Differentiate the objective with respect to density.
- **Dependencies:** Steps 15–16; fixed density-independent loads and zero
  prescribed displacements for the initial derivation.
- **Deliverable:** Analytical derivative and documented assumptions.
- **Verification:** SENS-01.
- **Acceptance:** Directional and selected component derivatives agree with
  independent finite differences over a justified step-size range.
- **Original review status:** NOT STARTED.

### Step 18 — Implement density filtering

- **Purpose:** Control mesh-scale density variation.
- **Dependencies:** Steps 15–17 and a defined design-to-physical-density map.
- **Deliverable:** Filter, normalization, objective chain rule, and volume
  chain rule.
- **Verification:** FILT-01–02 and VOL-01.
- **Acceptance:** Constant preservation, valid weights, and correct derivatives
  of both filtered compliance and physical material area/volume.
- **Original review status:** NOT STARTED.

### Step 19 — Implement the Optimality Criteria update

- **Purpose:** Update densities within bounds, move limits, and volume budget.
- **Dependencies:** Steps 17–18; a documented future passive-region policy,
  without requiring Step 22 implementation.
- **Deliverable:** Standalone OC routine with feasibility diagnostics.
- **Verification:** OC-01–02.
- **Acceptance:** Bounds and move limits hold; feasible updates meet the
  declared volume criterion; infeasible requests or move-restricted targets
  are identified; independent synthetic optima are reproduced.
- **Original review status:** NOT STARTED.

### Step 20 — Integrate the optimization loop

- **Purpose:** Connect design density, filtering, SIMP, FEA, derivatives, and OC.
- **Dependencies:** Steps 15–19.
- **Deliverable:** Repeatable optimizer with iteration records.
- **Verification:** OPT-01.
- **Acceptance:** Consistent objective/volume bookkeeping, feasible updates,
  solver diagnostics, reproducible histories, and satisfied stopping rules.
- **Original review status:** NOT STARTED.

### Step 21 — Verify plate topology optimization

- **Purpose:** Establish optimizer behavior before chassis-specific studies.
- **Dependencies:** Step 20 and a documented plate-bending optimization reference.
- **Deliverable:** Plate benchmark and mesh/filter studies.
- **Verification:** OPT-02 and sensitivity/volume regressions.
- **Acceptance:** Reproducible feasible solutions and explained convergence;
  comparison accounts for element, filter, load, and stopping-rule differences.
  Plane-stress benchmarks do not establish plate-bending correctness.
- **Original review status:** NOT STARTED.

## 9. Phase 4 — Drone chassis optimization

### Step 22 — Implement passive material regions

- **Purpose:** Preserve mounts and exclude holes or other fixed void regions.
- **Dependencies:** Verified filter and optimizer; approved volume convention.
- **Deliverable:** Solid, void, and designable masks with consistent derivatives.
- **Verification:** PASS-01.
- **Acceptance:** Masks remain exact; filtering cannot overwrite them;
  physical volume and its derivative match the documented policy;
  infeasible budgets are detected.
- **Original review status:** NOT STARTED.

### Step 23 — Implement multiple load cases

- **Purpose:** Minimize a weighted sum of compliances.
- **Dependencies:** Verified single-case FEA, compliance, and sensitivities.
- **Deliverable:** Load-case solves, weighted objective, and weighted gradient.
- **Verification:** MULTI-01.
- **Acceptance:** Separate-case sums and finite differences agree; the one-case
  limit reproduces the original result.
- **Original review status:** NOT STARTED.

### Step 24 — Define chassis geometry

- **Purpose:** Represent the approved domain, mounting regions, and holes.
- **Dependencies:** Supplied dimensions and Step 22.
- **Deliverable:** Reproducible geometry and mask specification.
- **Verification:** CHAS-01.
- **Acceptance:** Every dimension and feature traces to approved input;
  mesh area and feature representation are audited.
- **Original review status:** NOT STARTED.

### Step 25 — Define chassis loads and constraints

- **Purpose:** Finalize physically motivated static design cases.
- **Dependencies:** Supplied load/attachment data and Steps 23–24.
- **Deliverable:** Load-case table, central attachment dimensions, constrained
  DOFs, and distributed motor-load definitions.
- **Verification:** CHAS-02.
- **Acceptance:** Correct resultant forces/moments and adequate constraint of
  rigid motions; no unresolved center-support dimensions or constrained DOFs
  remain for the cases being analyzed.
- **Original review status:** NOT STARTED.

### Step 26 — Run chassis optimizations

- **Purpose:** Evaluate approved material fractions and design settings.
- **Dependencies:** Steps 22–25.
- **Deliverable:** Density fields, histories, compliance, displacements,
  area/volume fractions, and qualified stress results.
- **Verification:** CHAS-03 and all accepted regressions.
- **Acceptance:** Reproducible feasible runs with satisfied convergence
  criteria; singular or unverified peak stresses are not used as strength
  evidence.
- **Original review status:** NOT STARTED.

## 10. Phase 5 — Validation, comparison, and presentation

### Step 27 — Reconstruct manufacturable geometry

- **Purpose:** Convert density output into a usable planar outline.
- **Dependencies:** Selected design and approved manufacturing constraints.
- **Deliverable:** Traceable reconstructed geometry.
- **Verification:** GEOM-01.
- **Acceptance:** Connected members, retained attachment features, documented
  area/mass changes, and reanalysis of the reconstructed design.
- **Original review status:** NOT STARTED.

### Step 28 — Perform ANSYS structural comparison

- **Purpose:** Compare baseline and Python-optimized geometries independently.
- **Dependencies:** Step 27 and equivalent analysis definitions.
- **Deliverable:** Mesh studies and comparison report.
- **Verification:** ANSYS-02.
- **Acceptance:** Differences in geometry, thickness, material, loads,
  constraints, and discretization are reconciled or explicitly quantified.
  Equivalent-isotropic solver verification is separated from later
  orthotropic design evaluation.
- **Original review status:** NOT STARTED.

### Step 29 — Compare ANSYS topology optimization

- **Purpose:** Compare layouts and performance under comparable objectives.
- **Dependencies:** Comparable ANSYS optimization setup and Python results.
- **Deliverable:** Compliance, area/volume, geometry, and algorithm comparison.
- **Verification:** ANSYS-03.
- **Acceptance:** Reference domain, passive masks, objectives, load cases, and
  material budgets are comparable; algorithm differences are disclosed.
- **Original review status:** NOT STARTED.

### Step 30 — Perform parameter and convergence studies

- **Purpose:** Quantify sensitivity to mesh, volume fraction, filter radius,
  penalization, and optimizer settings.
- **Dependencies:** Stable FEA and optimization workflows.
- **Deliverable:** Reproducible studies with declared comparison quantities.
- **Verification:** STUDY-01.
- **Acceptance:** Physical and numerical parameter effects are distinguished;
  trends and unresolved convergence issues are supported by recorded data.
- **Original review status:** NOT STARTED.

### Step 31 — Prepare final report and presentation

- **Purpose:** Explain the formulation, implementation, verification, and design.
- **Dependencies:** Recorded results from the preceding phases.
- **Deliverable:** Technical report, presentation, reproducibility records,
  and oral-defense preparation.
- **Verification:** DOC-01.
- **Acceptance:** Claims trace to equations or evidence; limitations remain
  visible; both students can explain the major algorithms and decisions.
- **Original review status:** NOT STARTED.

## 11. Required early bending problems

Detailed specifications are in `VERIFICATION.md`.

1. **Aluminum cantilever strip:** proposed 100 mm × 10 mm × 1 mm,
   clamped at one short edge, uniformly distributed transverse line load on
   the opposite short edge. Euler–Bernoulli theory is an approximate
   independent reference, not an exact plate solution.
2. **Aluminum square cantilever plate:** 100 mm × 100 mm × 1 mm,
   clamped at one edge, distributed transverse line load on the opposite
   edge. Evaluate plate response, mesh convergence, and ANSYS agreement.
3. **Established plate benchmark:** uniformly loaded, fully clamped thin
   square plate, including the published case in Bathe–Dvorkin (1985),
   Figure 8(b), with an independently evaluated classical plate reference.

The aluminum elastic constants and applied load magnitudes remain TBD.
These verification geometries do not define the chassis geometry.

## 12. Proposed organization

Approve the exact layout during Step 2.

- `src/`: mesh, interpolation/mapping, materials, plate element, assembly,
  loads/constraints, solver, recovery, SIMP, filtering, OC, optimization,
  and visualization.
- `tests/`: infrastructure, local, assembled FEA, and optimization tests.
- `examples/`: reproducible verification and later chassis cases.
- `docs/`: derivations, benchmark definitions, and evidence records.
- Root Markdown files: project instructions, assumptions, roadmap,
  verification matrix, and repository overview.

Do not create a separate module for every trivial function.
