# Finite Element Topology Optimization of a Quadcopter Chassis

## Overview

This Cornell MAE 4700 project will develop and verify a Python finite element
topology optimization program for a flat, constant-thickness quadcopter chassis.

The intended objective is to reduce material use while retaining stiffness
under prescribed transverse structural loads. The project will compare the
original chassis, a Python-optimized design, and an ANSYS topology-optimized
design.

Mathematical correctness, incremental development, independent verification,
and student understanding guide the work.

## Approved numerical approach

The initial Python solver will be a three-DOF Reissner–Mindlin plate-bending
solver using four-node quadrilateral elements and MITC4 shear interpolation.

The primary formulation reference is:

Bathe, K.-J., and Dvorkin, E. N. (1985).
DOI: https://doi.org/10.1002/nme.1620210213

The implementation will use a single documented convention from that source.

The plate model includes transverse displacement, two section rotations,
bending, and transverse shear. A membrane-plus-plate flat-shell extension is
optional future work.

The initial material model will use equivalent-isotropic linear elasticity.

## Planned topology optimization

The optimizer will use:

- SIMP stiffness interpolation;
- compliance minimization;
- a prescribed material volume fraction;
- density filtering;
- analytical sensitivities;
- Optimality Criteria updates;
- passive solid and void regions; and
- multiple weighted static load cases.

Physical thickness remains constant. Therefore,

\[
\frac{V}{V_0}
=
\frac{\sum_e\rho_eA_et}{\sum_eA_et}
=
\frac{\sum_e\rho_eA_e}{\sum_eA_e}.
\]

The material volume fraction is the density-weighted in-plane material-area
fraction. Here rho_e is physical optimization density after filtering and
passive-region treatment.

Maximum stress will initially be evaluated after optimization rather than
imposed as an optimization constraint.

For the initial force-controlled linear problems with zero prescribed
displacement, compliance satisfies C = F^T u = 2U.

## Planned organization

The exact package layout will be approved during setup.

- `src/`: numerical implementation.
- `tests/`: infrastructure, local-element, global-FEA, and optimization tests.
- `examples/`: reproducible verification and chassis analyses.
- `docs/`: derivations, benchmark specifications, and evidence.
- `AGENTS.md`: persistent collaboration instructions.
- `PROJECT_PLAN.md`: all 31 milestones, dependencies, gates, and status.
- `MODEL_ASSUMPTIONS.md`: approved decisions and unresolved inputs.
- `VERIFICATION.md`: test matrix and actual verification evidence.

## Development and verification

Each milestone is defined and its tests are designed before implementation.
The students manually add proposed code, execute tests, review evidence, and
explicitly accept the milestone before continuing.

Local element verification comes first. Connected-patch tests, global
benchmarks, locking studies, and solution convergence follow the implementation
of global assembly, loads, boundary conditions, and the solver.

Early bending problems include:

- a proposed 100 mm × 10 mm × 1 mm aluminum cantilever strip, compared with
  Euler–Bernoulli beam theory as an approximate reference;
- a 100 mm × 100 mm × 1 mm aluminum cantilever plate for plate behavior,
  mesh convergence, and ANSYS comparison; and
- an established uniformly loaded, clamped thin-square-plate benchmark.

All previously accepted verification tests must continue to run as regression
tests after every later milestone.

Plausible plots and visually convincing topologies do not establish correctness.

## Current status — December 3, 2026

The Python MITC4 plate solver and SIMP optimizer have produced benchmark results and chassis designs at 30%, 40%, and 50% material targets. At the 30% target, the reanalyzed solid/void design weighed 56.1 g and had 8.2% lower weighted compliance than the 56.6 g X-plate baseline.

- [Python source and run instructions](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/WALKTHROUGH.md)
- [Saved benchmark results](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/verification_summary.txt) and [chassis comparison](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/chassis_summary.txt)
- [Final report draft](MAE%204700%20Final%20Report.docx) and [presentation draft](MAE%204700%20Final%20Presentation.pptx), exported from [Google Drive](https://drive.google.com/drive/folders/1yIml5hU_XQVdn5qLNDmVPMx_Vj3_q_sI)

Outstanding work includes documenting a reproducible test run, reconciling the milestone evidence, confirming the original chassis geometry, completing the ANSYS benchmark and chassis comparisons, and finishing the report and slides. The report currently ends at Section 2.8 and the slide deck has one empty title slide.

## Modeling limitations

The initial model assumes flat geometry, constant thickness, static loading,
linear elasticity, small deformation, and equivalent-isotropic carbon fiber.

An idealized constrained central attachment region is part of the intended
structural model, but its extent and constrained DOFs are not yet finalized.

Upward motor loads combined with central constraints represent a component
design case, not unconstrained flight.

The initial model excludes laminate anisotropy and damage, geometric
nonlinearity, dynamics, fatigue, buckling, contact, detailed fasteners, and
three-dimensional local stress states.

Loads, supports, corners, holes, and material boundaries can produce
mesh-sensitive stresses. Compliance optimization alone does not guarantee
strength, fatigue life, buckling resistance, or acceptable vibration behavior.

Equivalent-isotropic ANSYS verification and later higher-fidelity material
evaluation will be reported separately.