# Verification Matrix and Test Plan

## 1. Purpose

**Current symmetric run, December 5, 2026.** Eight automated tests passed. The centered 15 mm fixture fixes 49 nodes, and the maneuver cases treat all four corners equally. At the 0.5 density cutoff the final frame is one connected component with zero mismatches across either centerline. The earlier fixture and benchmark records are identified below.

Verify the numerical implementation with complementary tests and record the
evidence supporting milestone acceptance.

A plausible displacement plot, smooth contour, or convincing topology is not
a substitute for numerical verification.

Primary element reference: Bathe and Dvorkin (1985),
DOI: 10.1002/nme.1620210213.

Use this source consistently for the implemented formulation. Independent
checks may use hand calculations, analytical solutions, finite differences,
and separately constructed ANSYS models.

## 2. Status and evidence

Test statuses:

- **PLANNED:** Procedure identified; implementation and execution pending.
- **IMPLEMENTED:** Test exists but has not been executed.
- **EXECUTED:** Results exist but have not been evaluated.
- **PASSED:** Results meet the predefined criterion.
- **ACCEPTED:** The user explicitly accepted the evidence.
- **FAILED:** Results do not meet the criterion.
- **BLOCKED:** A documented prerequisite prevents execution.

### Saved execution evidence as of December 3, 2026

| Check | Recorded result |
| --- | --- |
| Local element | Three rigid modes on square and skewed elements. Doubling thickness multiplied bending stiffness by eight and shear stiffness by two. |
| Cantilever strip | 5.6490 mm tip displacement on the 80 × 8 mesh versus 5.7143 mm from beam theory. |
| Square cantilever | 0.53039 mm edge-average tip displacement on the 64 × 64 mesh. Independent ANSYS comparison remains open. |
| Clamped square plate | Normalized center deflection of 0.001268 on the 64 × 64 mesh at t/L = 0.01. The saved thickness sweep also compares MITC4 with plain Q4 shear. |
| Sensitivities | The 16 × 16 generic derivative check in the chassis summary uses the legacy full-center fixture. A separate 40 × 40 check used the 10 × 10 mm patch, the two chassis load cases, a 7.5 mm filter, and six sampled design variables. Maximum relative differences from centered finite differences were 1.94e-7, 6.31e-6, and 9.78e-5 at steps 1e-3, 1e-4, and 1e-5, respectively. |

Sources are the [benchmark run summary](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/verification_summary.txt) and [chassis run summary](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/results/chassis_summary.txt). The automated tests are present in [test_solver.py](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/test_solver.py). Seven tests passed after adding a support-footprint check (NumPy 2.5.3, SciPy 1.18.1). The protected center covers 560 elements and 615 nodes on the 80 × 80 mesh. The new fixture clamps 25 nodes (75 DOFs). Formal milestone acceptance remains open. The detailed matrices below retain the original planned checks and acceptance criteria.

A prior pass is evidence for the tested code state, not proof about every
later version.

After every later milestone, rerun all previously accepted verification tests.
Record regression results against the new code state. Required manual and
external comparisons must also remain part of the regression record.
A required test that has not been rerun remains pending.

## 3. Acceptance-criterion classes

Numerical thresholds are TBD until justified and recorded before judging
implementation results. No universal numerical tolerance is assumed.

### Exact checks

Use exact equality for integer connectivity, counts, masks, and declared
indexing behavior.

### Algebraic checks

Use normalized error with a stated scale. Bound roundoff using floating-point
precision, operation count, cancellation, and any conditioning involved.
Record the chosen bound and its rationale.

A single absolute tolerance is unsuitable for quantities with different units
or magnitudes.

### Spectral checks

Scale displacement and rotational DOFs using a documented characteristic
length before interpreting stiffness eigenvalues.

Compare near-zero eigenvalues with eigenproblem backward error and analytical
rigid modes. Also inspect mode vectors.

Do not mistake small physical bending eigenvalues in a thin plate for
spurious zero-energy modes.

### Linear-system checks

For the reduced free system, use a normalized backward residual such as

\[
\eta=
\frac{\|K_{ff}u_f-f_f^\ast\|}
{\|K_{ff}\|\|u_f\|+\|f_f^\ast\|},
\qquad
f_f^\ast=F_f-K_{fc}u_c.
\]

Handle the zero-denominator case explicitly.

Choose a criterion consistent with arithmetic and solver behavior.
Assess conditioning separately because small backward error need not imply
small forward displacement error.

### Finite-difference checks

Use several perturbation sizes and both selected components and directional
derivatives. Seek a range with consistent agreement before cancellation
dominates.

Define absolute criteria near zero derivatives and scaled relative criteria
elsewhere. Keep perturbations within admissible density bounds.

### Solution comparisons

Use a declared mesh sequence, fixed comparison locations or averages, and an
error budget covering:

- discretization error;
- analytical-series truncation or published-data precision;
- differences between plate and beam theories or thin and shear-deformable
  theories; and
- independent numerical reference uncertainty.

Do not require exact agreement between different theories.

Do not infer convergence from one mesh or require universal monotonicity.

### Optimization checks

Declare volume, bound, move-limit, and convergence criteria before a run.
Tie volume accuracy to the multiplier solve and optimization stopping
requirements. Detect infeasible targets.

## 4. Verification stages

### Stage A: Before global assembly

Run mesh, interpolation, mapping, quadrature, constitutive, and local-element
checks.

Step 8 accepts only this local evidence.

### Stage B: After Steps 9–11

Run assembled nullspace, patch tests, residual/reaction/energy checks, and the
first aluminum cantilever solutions.

Tests requiring recovered fields additionally depend on Step 12.

### Stage C: Complete FEA gate at Step 14

Complete the two aluminum problems, established plate benchmark, locking and
mesh-convergence studies, recovery checks, and independent ANSYS comparison.

### Stage D: Optimization and chassis work

Verify SIMP, objective, derivatives, filtering, physical area/volume, OC,
integrated optimization, passive regions, multiple cases, and chassis models.

## 5. Local verification matrix

| ID | Component / earliest step | Property and procedure | Expected result and acceptance criterion | Independence and limits | Status | Actual results |
|---|---|---|---|---|---|---|
| MESH-01 | Mesh / 3 | Compare counts, coordinates, and connectivity on hand-written small meshes. | Exact counts and indices; coordinates agree within justified arithmetic bounds. | Independent expected arrays; does not test large-mesh performance. | PLANNED | |
| MESH-02 | Mesh / 3 | Audit signed areas, boundary edges, shared edges, and source node order. | Positive areas; interior edges shared correctly; boundaries and ordering exact. | Polygon/edge identities; does not establish element stiffness accuracy. | PLANNED | |
| MESH-03 | Mesh / 3 | Exercise invalid dimensions, subdivision counts, and input types. | Declared invalid inputs rejected with specified errors. | Interface specification; only tested invalid classes are covered. | PLANNED | |
| SHAPE-01 | Q4 interpolation / 4 | Evaluate shape values at nodes, center, and independently selected points; sum values and derivatives. | Kronecker interpolation, partition of unity, and zero derivative sums within algebraic bounds. | Analytical identities; does not test physical mappings. | PLANNED | |
| SHAPE-02 | Q4 interpolation / 4 | Reproduce independent affine fields and compare derivatives with finite differences. | Exact representable-field reproduction within arithmetic error; derivative agreement over a step-size range. | Independent field and numerical differentiation; does not prove plate behavior. | PLANNED | |
| MAP-01 | Mapping / 5 | Compare rectangular and skew-parallelogram Jacobians and gradients with hand calculations. | Correct determinants, inverse mappings, and physical gradients within algebraic bounds. | Independent geometry calculation; general distorted cases need additional coverage. | PLANNED | |
| MAP-02 | Mapping / 5 | Check a valid non-affine quadrilateral using independently evaluated coordinates and finite differences. | Consistent coordinate and derivative transformations at required locations. | Separate numerical differentiation; does not establish solution accuracy on distorted meshes. | PLANNED | |
| MAP-03 | Geometry validation / 5 | Supply reversed, collapsed, self-intersecting, and near-degenerate elements. | Invalid mappings rejected; near-degeneracy decision follows a documented scale-aware rule. | Geometry definitions; permissible distortion still needs accuracy studies. | PLANNED | |
| QUAD-01 | Quadrature / 5 | Integrate monomials within each rule's exactness degree. | Agreement with exact integrals within arithmetic bounds. | Closed-form integrals; general distorted stiffness integrands need not be integrated exactly. | PLANNED | |
| MAT-01 | Constitutive matrices / 6 | Compare independent scalar entries, units, and symmetry. | Correct bending/shear matrices within algebraic bounds. | Hand formulas; not an element interpolation test. | PLANNED | |
| MAT-02 | Constitutive matrices / 6 | Check admissible properties and invalid inputs. | Positive-definite constitutive matrices for accepted isotropic parameters; invalid parameters rejected. | Material-energy conditions; does not detect element mechanisms. | PLANNED | |
| MAT-03 | Constitutive matrices / 6 | Change E and t independently. | Linear E scaling; t³ bending and t shear scaling within arithmetic bounds. | Dimensional formulas; total stiffness need not scale purely as t³. | PLANNED | |
| LOCAL-01 | Element stiffness / 8 | Inspect dimensions, symmetry, eigenvalues, and randomized displacement energies. | 12 × 12 symmetric positive-semidefinite stiffness within arithmetic/spectral uncertainty. | Energy principle and eigensolver; symmetry alone cannot establish correct stiffness. | PLANNED | |
| LOCAL-02 | Element rigid modes / 8 | Construct three rigid fields from the approved source convention; evaluate local strains and K times each vector; classify the scaled nullspace. | Zero curvature/shear and exactly three independent zero-energy modes on valid nondegenerate cases. | Analytical rigid kinematics; does not establish assembled behavior or locking resistance. | PLANNED | |
| LOCAL-03 | MITC4 shear / 8 | Independently calculate tying-point strains, covariant interpolation, and transformations on regular and skew elements. | Agreement of intermediate quantities within algebraic bounds; tensor/engineering factors consistent. | Hand calculations from the primary formulation; source agreement is not independent continuum validation. | PLANNED | |
| LOCAL-04 | Local field operators / 8 | Prescribe source-consistent nodal fields for representable constant-curvature and constant-shear cases; evaluate operators directly. | Correct local fields/resultants and energy for the selected representable cases. | Analytical kinematics; this is not a connected-patch equilibrium test. | PLANNED | |
| LOCAL-05 | Element scaling / 8 | Change E and t, comparing K_b and K_s separately. | K_b scales as Et³ and K_s as Et at fixed nu and geometry. | Dimensional relation; does not establish global convergence. | PLANNED | |
| LOCAL-06 | Coordinate/order consistency / 8 | Rotate geometry and physical nodal fields consistently; test any documented node permutation. | Invariant energy and correctly transformed matrices/fields within arithmetic bounds. | Coordinate invariance; consistently wrong formulations can still pass. | PLANNED | |

## 6. Assembled FEA verification matrix

| ID | Component / earliest step | Property and procedure | Expected result and acceptance criterion | Independence and limits | Status | Actual results |
|---|---|---|---|---|---|---|
| ASM-01 | Assembly / 9 | Compare one- and two-element sparse systems with separately constructed dense sums. | Exact DOF map and shared-node accumulation; entry agreement and symmetry within arithmetic bounds. | Independent assembly path; both paths may share an incorrect element matrix. | PLANNED | |
| LOAD-01 | Loads / 10 | Integrate edge and area loads; compare force and moment resultants with analytical integrals. | Correct generalized load entries and resultants within quadrature/arithmetic bounds. | Continuous-load integrals; does not prove displacement accuracy. | PLANNED | |
| BC-01 | Constraints / 10 | Hand-partition small systems with zero and, if supported, nonzero prescriptions. | Correct free RHS, prescribed values, and constraint validation. | Manual algebra; physical appropriateness of chassis constraints remains separate. | PLANNED | |
| SOLVE-01 | Solver / 11 | Evaluate normalized free residual and prescribed-value error; assess conditioning. | Backward residual and prescription errors meet declared bounds; conditioning limitations reported. | Direct residual calculation; a small residual does not validate the model. | PLANNED | |
| SOLVE-02 | Reactions / 11 | Compute R = Ku − F; sum applied and reaction forces and physical moments. | Force and moment equilibrium within residual/arithmetic bounds. | Global statics; a wrongly modeled but equilibrated system may pass. | PLANNED | |
| SOLVE-03 | Diagnostics / 11 | Intentionally remove necessary constraints or introduce an unsupported disconnected component. | Singular/underconstrained cases produce diagnostics and are not accepted as valid solutions. | Known mechanisms; does not cover every poorly conditioned case. | PLANNED | |
| ENERGY-01 | Global energy / 11 | For force-controlled linear cases with zero prescriptions, compare Fᵀu, uᵀKu, and separate element-energy sums. | C = Fᵀu = 2U within residual and accumulation bounds. | Independent work/energy sums; shared stiffness errors may remain. | PLANNED | |
| ENERGY-02 | Nonzero prescribed displacement / 11, if supported | Compare 2U with Fᵀu + R_cᵀu_c on an independently solved system. | General work identity holds; test does not incorrectly demand Fᵀu = 2U. | Hand solution; does not validate a nonzero-prescription optimization derivative. | PLANNED | |
| PATCH-01 | Free assembled patch / after 11 | Eigenanalyze connected free patches, including valid distorted meshes, using scaled DOFs. | Exactly three plate rigid modes; no extra mechanisms beyond spectral uncertainty. | Analytical rigid motions; does not alone establish accuracy or locking resistance. | PLANNED | |
| PATCH-02 | Connected patch solves / after 11; recovery after 12 | Reproduce source-compatible bending, shearing, and twisting patch cases with analytically defined loads/BCs. | Interior equilibrium and expected fields meet the documented patch criterion. | Analytical fields and published patch definitions; patch success alone does not imply convergence on every mesh. | PLANNED | |
| REC-01 | Recovery / 12 | Recover curvatures, moments, and assumed shear resultants from independent known nodal fields. | Correct values, signs, units, and locations within algebraic bounds. | Direct analytical fields; cannot validate stresses at singularities. | PLANNED | |
| REC-02 | Bending stress recovery / 12 | Reconstruct top/bottom stresses for known bending fields; integrate stresses through thickness. | Correct sign reversal and recovery of specified bending resultants. | Independent thickness integration; no claim about laminate failure or exact shear profiles. | PLANNED | |
| VIS-01 | Visualization / 13 | Compare plotting inputs with source arrays and inspect a known small mesh. | Correct connectivity, field location, units, and deformation scale; unchanged analysis arrays. | Numerical cross-check plus visual audit; appearance is not physical verification. | PLANNED | |
| BEND-01 | Aluminum cantilever strip / after 11 | Execute specification A over length/width mesh refinements and compare with beam theory. | Correct force/moment balance and a stable plate response; beam discrepancy fits a justified theory/discretization budget. | Euler–Bernoulli theory is independent but approximate; exact agreement is not required. | PLANNED | |
| BEND-02 | Aluminum cantilever plate / after 11 | Execute specification B; study deflection field, edge-average deflection, energy, and reactions. | Symmetry where applicable, equilibrium, and convergent plate response. | Refinement and later ANSYS comparison; beam theory is not its acceptance standard. | PLANNED | |
| PLATE-01 | Established plate benchmark / 14 | Execute specification C with an independently evaluated reference. | Normalized deflection and selected nonsingular resultants meet the predeclared reference/error budget. | Classical plate reference and published benchmark; finite-thickness differences must be accounted for. | PLANNED | |
| LOCK-01 | Thin-plate behavior / 14 | On an approved plate benchmark, vary t/L and refine the mesh; track normalized displacement, energy split, and conditioning. | No artificial stiffness growth or collapse of normalized displacement as thickness decreases within the declared test range. | Thin-plate asymptotics/reference; does not prove all-thickness or all-distortion performance. | PLANNED | |
| CONV-01 | Global convergence / 14 | Refine both in-plane directions and track declared displacement, energy, and nonsingular resultant measures. | Stable limiting trends with explained error estimates; satisfy the declared accuracy target. | Refinement plus independent reference; self-convergence alone can approach a wrong solution. | PLANNED | |
| ANSYS-01 | Independent early comparison / 14 | Independently build the square aluminum cantilever in ANSYS; refine both models. | Matched units, thickness, loads, BCs, and material; comparison quantities agree within combined uncertainty. | Separate model and solver; shared plate assumptions remain a common limitation. | PLANNED | |

## 7. Optimization and design verification matrix

| ID | Component / earliest step | Property and procedure | Expected result and acceptance criterion | Independence and limits | Status | Actual results |
|---|---|---|---|---|---|---|
| SIMP-01 | Interpolation / 15 | Check endpoint values, monotonicity, derivatives, and common bending/shear scaling. | Correct scalar limits and finite-difference agreement over a step-size range. | Hand formulas and scalar differences; does not validate FEA. | PLANNED | |
| COMP-01 | Compliance / 16 | Compare external work and element-energy objective for zero prescribed displacement. | Consistency under the stated force-controlled linear assumptions. | Separate calculations; not a general nonzero-prescription identity. | PLANNED | |
| SENS-01 | Compliance gradient / 17 | Perturb physical densities; use component and directional central differences with full re-solves. | Analytical derivatives agree within the predeclared step-sweep criterion. | End-to-end numerical differentiation; covers fixed density-independent loads only initially. | PLANNED | |
| FILT-01 | Filter / 18 | Check constant input, distance weights, boundary normalization, and locality on small meshes. | Constants preserved; nonnegative normalized weights and exact neighborhood definition. | Independent distance calculations; does not guarantee mesh-independent optimized geometry. | PLANNED | |
| FILT-02 | Filter chain rule / 18 | Differentiate the complete design-to-filtered-objective map using finite differences. | Correct analytical objective gradient through the filter. | End-to-end differences; near-bound perturbations require care. | PLANNED | |
| VOL-01 | Area/volume map / 18 | Use unequal-area elements and filtered densities; compare V/V0, material area fraction, and their design gradients. | Exact constant-thickness area/volume equivalence within arithmetic bounds; gradient matches finite differences. | Hand weighted sums and differences; denominator/passive policy must already be explicit. | PLANNED | |
| OC-01 | OC bounds and budget / 19 | Exercise synthetic densities, gradients, bounds, move limits, and reachable/unreachable budgets. | All bounds respected; feasible volume target met to declared multiplier tolerance; infeasibility diagnosed. | Direct inequalities and independent volume evaluation; not a global-optimum guarantee. | PLANNED | |
| OC-02 | OC known solution / 19 | Solve a small separable constrained problem with an analytical KKT solution or independent method. | Objective and stationarity agree within the reference solution's accuracy. | Independent optimum; a synthetic pass does not establish general optimizer convergence. | PLANNED | |
| OPT-01 | Integrated loop / 20 | Recompute recorded compliance/volume from saved iterates; repeat runs. | Consistent iteration state, feasible updates, reproducible histories, and satisfied stopping rules. | Independent recomputation; stopping does not prove a global optimum. | PLANNED | |
| OPT-02 | Plate optimization / 21 | Compare an approved plate-bending benchmark and refine mesh at fixed physical filter radius. | Explained objective, volume, and load-path trends within the declared comparison criteria. | Published/independent plate optimization; nonuniqueness limits pixel-level topology comparisons. | PLANNED | |
| PASS-01 | Passive regions / 22 | Run filter/updates with fixed solid and void masks; check volume and derivatives by hand and finite differences. | Masks exact at every stage; correct total/designable budget accounting and derivatives. | Independent masks/sums/differences; manufacturing suitability remains separate. | PLANNED | |
| MULTI-01 | Multiple cases / 23 | Compare weighted results with separate single-case solves and finite-difference the combined objective. | Correct weighted compliance/gradient; exact one-case limit within numerical error. | Independent summation and differences; load-case adequacy is an engineering decision. | PLANNED | |
| CHAS-01 | Geometry / 24 | Audit dimensions, masks, areas, symmetry, holes, and mount locations. | Complete traceability to approved geometry and documented discretization error. | Approved drawing/input comparison; does not validate loads. | PLANNED | |
| CHAS-02 | Chassis loading/support / 25 | Audit applied resultants, support dimensions, constrained DOFs, and rigid-mode suppression. | Physical cases and discrete model agree; all support details are finalized. | Static calculations and model review; remains an idealized structural case. | PLANNED | |
| CHAS-03 | Chassis runs / 26 | Repeat archived configurations and independently recompute reported metrics. | Reproducible feasible results and traceable stress evaluation locations. | Separate rerun; no guarantee of strength from compliance alone. | PLANNED | |
| GEOM-01 | Reconstruction / 27 | Measure reconstructed area/features/connectivity and reanalyze the geometry. | Preserved interfaces, documented mass change, and acceptable reanalyzed performance under declared criteria. | Geometry audit and new FEA; density-field performance cannot be transferred automatically. | PLANNED | |
| ANSYS-02 | Chassis comparison / 28 | Mesh-refine independently built baseline and reconstructed models. | Comparable setups and agreement within declared uncertainty, or explicitly unresolved discrepancies. | Separate solver/model; higher-fidelity material changes require separate interpretation. | PLANNED | |
| ANSYS-03 | Optimization comparison / 29 | Reconcile domain, masks, area/volume budget, objectives, loads, and numerical settings. | Defensible comparison of reanalyzed performance and material use. | Independent workflow; algorithm differences may produce different local optima. | PLANNED | |
| STUDY-01 | Parameter studies / 30 | Execute declared mesh, filter, penalty, volume, and optimizer sweeps. | Reproducible trends and documented uncertainty/nonconvergence. | Controlled variation; sampled ranges do not establish universal behavior. | PLANNED | |
| DOC-01 | Final documentation / 31 | Trace claims to equations, implementation, and evidence; conduct oral-defense review. | Supported claims, visible limitations, and explainable algorithms. | Evidence audit; presentation quality does not replace numerical tests. | PLANNED | |

## 8. Specification A — Aluminum cantilever strip

### Geometry and loading

Proposed dimensions:

- length L = 100 mm = 0.100 m;
- width b = 10 mm = 0.010 m;
- thickness t = 1 mm = 0.001 m.

Use x along the length.

Clamp the edge x = 0 by imposing zero transverse displacement and both
section rotations.

Apply a uniform transverse line load q_l across the width at x = L.
The total transverse force is

\[
P=q_l b.
\]

Leave the long edges free. Do not replace the distributed edge load with a
single corner or center-node force.

Aluminum E, nu, and load magnitude remain TBD. Select a load consistent with
small-deformation assumptions before physical displacement comparisons.

### Approximate independent reference

For an Euler–Bernoulli cantilever with end resultant P,

\[
I=\frac{bt^3}{12},
\]

\[
w_{\mathrm{EB}}(x)=\frac{Px^2(3L-x)}{6EI},
\qquad
w_{\mathrm{EB}}(L)=\frac{PL^3}{3EI}.
\]

Signs follow the approved force convention; compare magnitudes where necessary.

Use the edge-average plate deflection

\[
\overline w_{\mathrm{tip}}
=
\frac1b\int_{\Gamma_{\mathrm{tip}}}w\,ds
\]

as a primary comparison quantity. Also inspect the centerline response and
widthwise variation.

For this sole uniform edge load and zero prescribed displacement,

\[
C=P\overline w_{\mathrm{tip}}.
\]

### Procedure and acceptance

- Refine the length and width discretizations separately and together.
- Verify force and support-moment resultants.
- Verify residuals and the qualified energy identity.
- Compare plate compliance and deflection with the beam prediction.
- Document clamp effects, anticlastic/Poisson behavior, shear deformation,
  and finite width.

The beam value is approximate. Do not require machine-precision agreement or
use an unexplained percentage threshold.

Before judging results, define an error budget for theory mismatch,
discretization, and reference evaluation. A refinement plateau outside that
budget requires investigation.

This problem tests load transfer and beam-like bending. It does not establish
general two-dimensional plate accuracy or freedom from locking.

## 9. Specification B — Aluminum square cantilever plate

### Geometry and loading

- length L = 100 mm = 0.100 m;
- width b = 100 mm = 0.100 m;
- thickness t = 1 mm = 0.001 m.

Clamp x = 0 with zero transverse displacement and both rotations.

Apply a uniform transverse line load at x = L with total resultant
P = q_l b. Leave the other edges free.

Aluminum E, nu, and P remain TBD.

### Comparison quantities

Record:

- transverse displacement field;
- centerline and edge-average tip deflection;
- widthwise variation across the loaded edge;
- compliance and strain energy;
- total reactions and reaction moment;
- bending moments at fixed nonsingular locations after recovery exists; and
- separate bending and shear energies.

### Procedure and acceptance

Use a documented two-direction mesh-refinement sequence.

Construct an independent ANSYS model with the same isotropic material,
thickness, load distribution, and physical boundary conditions.
If the ANSYS element includes additional membrane DOFs, document how they are
restrained or treated without changing the intended transverse response.

Require equilibrium, energy consistency, convergent comparison quantities,
and ANSYS agreement within combined discretization/reference uncertainty.

Do not use Euler–Bernoulli beam theory as the quantitative acceptance
standard for this square plate.

Exclude clamp-corner peak stresses from convergence claims unless a separately
justified regularization and evaluation procedure is established.

## 10. Specification C — Established plate benchmark

Use a uniformly loaded, fully clamped thin square plate.

The published comparison includes Bathe–Dvorkin (1985), Figure 8(b).
Use a separately evaluated classical Kirchhoff plate reference for quantitative
checks; a low-resolution plotted curve alone is not a high-precision reference.

Before execution, record:

- full-square or symmetry-reduced domain and its side-length definition;
- thickness ratio, E, and nu;
- uniform pressure;
- all essential and natural boundary conditions;
- mesh sequence and any distortion;
- reference derivation or published numerical values;
- reference precision and truncation error; and
- the normalized displacement definition.

A suitable normalization is

\[
\widehat w=\frac{D\,w_{\mathrm{center}}}{p_0L^4},
\qquad
D=\frac{Et^3}{12(1-\nu^2)},
\]

where L is explicitly the full side length and p_0 is pressure.

For locking checks, vary thickness ratio and mesh resolution while controlling
conditioning. Use load normalization or appropriate load scaling to keep the
interpretation consistent with linear theory.

Compare finite-thickness Reissner–Mindlin results with the Kirchhoff limit
using an explicit theory-error allowance. Do not demand exact equality at
finite thickness.

## 11. Result record template

For each execution, record:

- Test ID:
- Code state or user-managed commit:
- Date:
- Python and relevant package versions:
- Input parameters and units:
- Mesh and DOF count:
- Reference source or independent calculation:
- Measured quantity:
- Error normalization:
- Acceptance threshold and prior justification:
- Actual result:
- Interpretation:
- Remaining undetected errors or limitations:
- Status:
- User acceptance:
- Regression execution history:

Do not populate actual results or acceptance fields before evidence exists.
