# Model Assumptions and Decisions

## Inputs used for the saved chassis runs

For the symmetric solid-start study, `SYMMETRIC_SETUP` uses a 15 × 15 mm fixture centered at (100, 100) mm. The 100 × 35 mm electronics area is protected throughout. The equal-thrust case has weight 0.5 and each of the four single-high-motor permutations has weight 0.125. The two in-plane midlines are design symmetry axes. The following 10 mm configuration belongs to the earlier support comparison and supplementary fixed-budget runs.

The [run configuration](Claude%20Outputs/plate_topopt%20%281%29/plate_topopt/chassis_setup.py) uses a 200 × 200 × 3 mm plate with 80 × 80 elements, 30 mm square corner motor pads, and a 100 × 35 mm centered electronics attachment (long side along x). Only the centered 10 × 10 mm fixture imposes zero deflection and rotations. The rest of the electronics rectangle is solid and flexible. The fixture is a component-test idealization. The equivalent-isotropic material uses E = 60 GPa and ν = 0.3. Mass estimates assume 1600 kg/m³. The two motor thrust vectors are (10, 10, 10, 10) N and (10, 5, 5, 5) N, each weighted 0.5.

These are the inputs for reproducing the saved results. The decision register below retains the original approval status. Traceability to the physical chassis and formal approval of those values remain open.

## 1. Purpose and decision labels

This document defines the physical model, mathematical scope, conventions,
and unresolved inputs.

- **DECIDED:** Specified or explicitly approved by the user.
- **PROPOSED:** Recommended but not yet finalized.
- **TBD:** Required information or detail remains unresolved.
- **FUTURE OPTION:** Outside the initial implementation.

Approval of the plate formulation does not finalize every sign convention,
physical parameter, or boundary condition.

## 2. Approved initial formulation

**DECIDED:** The initial Python implementation is a linear
Reissner–Mindlin plate-bending solver using a four-node quadrilateral element
with MITC4 shear interpolation and three DOFs per node.

It represents transverse deflection, bending, and transverse shear.

It does not initially contain in-plane membrane displacement DOFs.
A membrane-plus-plate flat-shell extension is a FUTURE OPTION if later loads
or modeling requirements justify it.

### Primary formulation reference

Bathe, K.-J., and Dvorkin, E. N. (1985).
“A Four-Node Plate Bending Element Based on Mindlin/Reissner Plate Theory
and a Mixed Interpolation.”
International Journal for Numerical Methods in Engineering, 21, 367–383.

DOI: https://doi.org/10.1002/nme.1620210213

Author-hosted copy:
https://web.mit.edu/kjb/www/Publications_Prior_to_1998/A_Four-Node_Plate_Bending_Element_Based_on_Mindlin_Reissner_Plate_Theory_and_a_Mixed_Interpolation.pdf

**DECIDED:** The implementation must follow one consistent convention from
this source. Other references may provide independent checks and explanations,
but must not supply incompatible pieces of the implemented formulation.

## 3. Convention mapping required before implementation

Step 1 must record:

- global axes and positive transverse displacement;
- the source's section-rotation definitions and their physical signs;
- correspondence between source nodal symbols and project variables;
- natural coordinates, node ordering, and tying-point labels;
- engineering versus tensor shear components and factors of two;
- Jacobian orientation and derivative-transformation rules;
- curvature, moment, shear-resultant, and nodal-moment signs; and
- element and global DOF ordering.

The earlier independently proposed slope-variable convention is not finalized.

The paper's natural-node order is:

1. (+1, +1)
2. (-1, +1)
3. (-1, -1)
4. (+1, -1)

The planned implementation will preserve this order. Any different internal
ordering would require an explicit, tested permutation throughout the element,
including tying points and DOFs.

There are 12 element DOFs: at each node, transverse displacement followed by the
two source-defined section rotations. The exact project rotation names and
signed physical-axis mapping remain TBD until the convention table is complete.

## 4. Physical chassis assumptions

| Item | Definition | Status |
|---|---|---|
| Geometry | Flat chassis midsurface | DECIDED |
| Mesh | Two-dimensional quadrilateral surface mesh | DECIDED |
| Thickness | Uniform physical thickness for retained material | DECIDED |
| Design freedom | In-plane material distribution | DECIDED |
| Initial analysis | Static, linear elastic, small deformation | DECIDED |
| Initial material | Equivalent isotropic approximation to carbon fiber | DECIDED |
| Primary forces | Transverse motor thrust | DECIDED |
| Central attachment | Idealized constrained central attachment region | DECIDED |
| Central region dimensions | TBD | TBD |
| Exactly constrained central DOFs | TBD | TBD |
| Chassis planform dimensions | TBD | TBD |
| Physical thickness | TBD | TBD |
| Motor mounting dimensions and positions | TBD | TBD |
| Holes and other interfaces | TBD | TBD |
| Load magnitudes and combinations | TBD | TBD |
| Elastic modulus E | TBD | TBD |
| Poisson ratio nu | TBD | TBD |
| Physical mass density | TBD | TBD |
| Strength or failure allowables | TBD | TBD |

“Constrained central attachment region” does not yet mean that all three
DOFs at every central-region node are fixed. The selected DOFs and attachment
dimensions must be justified and documented before chassis analysis.

The upward motor loads and idealized central attachment define a component
structural design case. They do not describe unconstrained steady flight.

## 5. Plate energy and constitutive relationships

Let:

- q_e be the 12-component element generalized displacement vector;
- kappa be the three-component engineering curvature vector;
- gamma be the two-component engineering transverse-shear vector;
- B_b be the 3 × 12 curvature operator; and
- B_s be the 2 × 12 MITC4 assumed-shear operator.

Their signed definitions will be obtained consistently from the primary source:

\[
\boldsymbol{\kappa}=\mathbf B_b\mathbf q_e,\qquad
\boldsymbol{\gamma}=\mathbf B_s\mathbf q_e.
\]

For isotropic material,

\[
\mathbf D_b=
\frac{Et^3}{12(1-\nu^2)}
\begin{bmatrix}
1&\nu&0\\
\nu&1&0\\
0&0&(1-\nu)/2
\end{bmatrix},
\]

\[
\mathbf D_s=k_sGt\mathbf I_2,\qquad
G=\frac{E}{2(1+\nu)}.
\]

The source uses the isotropic shear-correction factor \(k_s=5/6\).
Record this explicitly in the Step 1 convention and parameter specification.

Element energy and stiffness are

\[
U_e=\frac12\int_{A_e}
\left(
\boldsymbol{\kappa}^{T}\mathbf D_b\boldsymbol{\kappa}
+
\boldsymbol{\gamma}^{T}\mathbf D_s\boldsymbol{\gamma}
\right)dA,
\]

\[
\mathbf K_e=
\int_{A_e}\mathbf B_b^T\mathbf D_b\mathbf B_b\,dA+
\int_{A_e}\mathbf B_s^T\mathbf D_s\mathbf B_s\,dA.
\]

Define separate contributions K_b and K_s for verification.

At fixed geometry, nu, and nodal field:

- both contributions scale linearly with E;
- K_b scales with t^3; and
- K_s scales with t.

The complete stiffness generally does not scale purely with t^3.

## 6. Interpolation and integration

Use Q4 isoparametric geometry and nodal-field interpolation.

Use the primary source's MITC4 covariant shear construction, tying locations,
and transformations to obtain B_s.

Use standard 2 × 2 Gauss integration for both the bending and assumed-shear
stiffness contributions, consistent with the selected formulation.

MITC4 assumed-shear interpolation is not interchangeable with simply
under-integrating an ordinary Q4 shear matrix.

Do not add empirical stabilization without a documented formulation change
and renewed verification.

## 7. Numerical scope and risks

### Shear locking

Thin-plate accuracy must be established using assembled solutions over both
mesh-refinement and thickness-to-span sequences.

A successful local element test cannot establish freedom from locking.

### Zero-energy modes

A nondegenerate free plate element should have three physical rigid motions:
one transverse translation and two rigid tilts.

Verify the corresponding local strain fields and stiffness nullspace.
After assembly exists, repeat the nullspace check on connected free patches.

Use dimensionally consistent displacement/rotation scaling when classifying
eigenvalues. Small eigenvalues caused by thin-plate stiffness scales must not
automatically be classified as spurious mechanisms.

### Distortion and invalid mappings

The first mesh generator produces rectangular elements. Local verification
also includes valid skew elements.

Reject inverted or degenerate mappings. Document any distortion restrictions
on the tested element family.

### Conditioning

Thin plates, high stiffness contrasts, and insufficient constraints may
produce ill-conditioned systems. A small residual establishes backward
accuracy but does not alone establish small displacement error.

### Stress interpretation

Distinguish:

- curvatures and bending moments;
- shear strains and shear resultants;
- reconstructed bending stresses; and
- any assumed through-thickness shear-stress distribution.

Reissner–Mindlin shear resultants do not uniquely establish the true
through-thickness shear-stress profile.

Loads, supports, sharp corners, holes, and reconstructed topology boundaries
can produce singular or mesh-sensitive stresses. Report evaluation locations
and avoid treating unconverged peaks as strength evidence.

## 8. Loads, constraints, and units

### Chassis loads

Apply transverse forces over motor attachment regions once dimensions and
resultants are supplied.

Record for every load case:

- load magnitude, direction, distribution, and units;
- total force and moment;
- whether loads include inertia or safety factors;
- central attachment dimensions and constrained DOFs; and
- assumptions connecting the case to the physical vehicle.

Self-weight and other density-dependent loads are not part of the initial
compliance-sensitivity derivation. Adding them requires the corresponding
load derivative.

### Units

**PROPOSED:** SI units internally:

- coordinates, thickness, and displacement: m;
- forces: N;
- elastic moduli and stresses: Pa;
- rotations: rad;
- moments conjugate to nodal rotations: N·m;
- plate bending moment resultants: N·m/m;
- transverse shear resultants: N/m;
- area: m²;
- volume: m³; and
- mass density: kg/m³.

Millimeter dimensions in benchmark descriptions must be converted explicitly.

Positive axes and source-consistent rotation signs remain part of Step 1.

## 9. Compliance and energy

Let F be the assembled external generalized load vector, u the displacement/
rotation vector, and K the assembled stiffness.

\[
U=\frac12\mathbf u^T\mathbf K\mathbf u.
\]

For force-controlled linear problems with zero prescribed displacement,

\[
C=\mathbf F^T\mathbf u=2U.
\]

This is the initial optimization setting.

For nonzero prescribed displacement, support work must be included.
With reactions defined by

\[
\mathbf R=\mathbf K\mathbf u-\mathbf F,
\]

equilibrium implies

\[
2U=\mathbf F^T\mathbf u+\mathbf R_c^T\mathbf u_c.
\]

Therefore F^T u need not equal 2U when prescribed displacements are nonzero.

The initial self-adjoint compliance sensitivity assumes fixed,
density-independent loads and homogeneous prescribed displacements.
Other cases require a separately derived objective and sensitivity.

## 10. SIMP and constant-thickness area/volume equivalence

Use x_e for a design variable and rho_e for physical material density after
any filtering and passive-region enforcement.

Use a different symbol for physical mass density to avoid confusing it with
the dimensionless optimization density.

A proposed SIMP interpolation is

\[
E_e=E_{\min}+\rho_e^p(E_0-E_{\min}),
\qquad
\mathbf K_e=\frac{E_e}{E_0}\mathbf K_{e,0}.
\]

Keep nu, the shear correction, and physical thickness fixed initially.
The same modulus multiplier scales bending and shear contributions.

Intermediate density represents the optimization material interpolation.
It does not mean that physical thickness is reduced.

For a fixed reference domain with element areas A_e and common thickness t,

\[
V_0=\sum_e A_et,\qquad
V=\sum_e\rho_e A_et,
\]

and therefore

\[
\frac{V}{V_0}
=
\frac{\sum_e\rho_e A_et}{\sum_e A_et}
=
\frac{\sum_e\rho_e A_e}{\sum_e A_e}.
\]

Thus the topology optimization volume fraction equals the density-weighted
in-plane material-area fraction.

For equal-area elements this is the average physical density. For unequal
areas, use the area weights explicitly.

The reference-domain denominator is fixed during an optimization run.

Still TBD:

- whether the requested budget describes total-domain material or only
  designable-region material;
- whether specified pre-existing holes are excluded from the reference domain;
- how fixed solid and void regions enter the filter and volume map;
- p, E_min, density bounds, filter radius, and move limits; and
- optimization and volume-solver stopping criteria.

Once the convention is chosen, account for fixed solid material explicitly
and use the derivative of the actual physical volume/area map.

## 11. Early verification geometries

These are test specimens, not chassis dimensions.

### Aluminum cantilever strip

- Proposed dimensions: 100 mm long × 10 mm wide × 1 mm thick.
- Clamp one short edge: zero transverse displacement and both rotations.
- Apply a distributed transverse line load across the opposite short edge.
- Keep the remaining edges free.
- Aluminum E and nu: TBD.
- Total load and its finalized distribution: TBD; uniform distribution is
  the proposed first case.

Compare with Euler–Bernoulli beam theory as an approximate independent
reference. Account for plate/beam differences, transverse shear, Poisson
effects, and clamp/end effects.

### Aluminum square cantilever plate

- Dimensions: 100 mm × 100 mm × 1 mm.
- Clamp one edge: zero transverse displacement and both rotations.
- Apply a distributed transverse line load across the opposite edge.
- Keep the other two edges free.
- Aluminum E and nu: TBD.
- Load magnitude: TBD; uniform distribution is proposed.

Use this case for plate response, mesh convergence, and independently built
ANSYS comparison. Do not use beam theory as its quantitative acceptance
standard.

### Established plate benchmark

Retain a uniformly loaded, fully clamped thin square plate benchmark,
including Bathe–Dvorkin Figure 8(b).

Define the complete benchmark and an independently evaluated classical plate
reference before execution. Account for finite-thickness differences when
comparing Reissner–Mindlin results with Kirchhoff theory.

## 12. Material and physical limitations

Equivalent isotropy does not capture carbon-fiber anisotropy, laminate
stacking sequence, membrane–bending coupling, ply failure, delamination, or
joint and cut-edge failure.

The initial model also excludes:

- geometric and material nonlinearity;
- dynamics, vibration, fatigue, and impact;
- buckling;
- contact and fastener preload;
- three-dimensional local stress states;
- variable thickness; and
- curved geometry.

Compliance minimization alone does not guarantee acceptable strength,
buckling resistance, fatigue life, or vibration behavior.

Equivalent-isotropic ANSYS comparisons support numerical verification.
Later orthotropic ANSYS studies address different modeling assumptions and
must be reported separately.

## 13. Remaining decisions before Step 3

The formulation and primary reference are already approved.

Before numerical implementation, complete:

1. The source-to-code rotation, sign, node, and DOF mapping.
2. The internal unit convention.
3. The mesh interface, global numbering, and index types.
4. The initial supported geometry and invalid-input rules.
5. Definitions of synthetic verification inputs and test-specific tolerance
   procedures.

Chassis dimensions, material values, forces, and center-support details may
remain TBD while generic mesh and local-element work proceeds.

Aluminum properties, benchmark loads, and benchmark error budgets must be
finalized before those global verification problems are executed.
