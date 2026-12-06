# AGENTS.md

## Project purpose

Develop and independently verify a Python Reissner–Mindlin plate-bending solver
using MITC4 shear interpolation, then use SIMP topology optimization to design
a flat, constant-thickness quadcopter chassis for Cornell MAE 4700.

Compare the original chassis, the Python-optimized chassis, and an ANSYS
topology-optimized chassis.

Prioritize mathematical correctness, incremental development, independent
verification, and the students' ability to explain every important algorithm.

## Repository permissions

READ-ONLY BY DEFAULT.

Unless the user explicitly authorizes a particular write operation, do not:

- create, modify, delete, or rename files;
- run commands that modify repository contents;
- install packages or change the environment;
- commit, push, merge, or otherwise change Git history; or
- assume proposed files or changes exist.

For proposed changes:

1. State the exact intended filename.
2. Provide complete copyable contents for a new file.
3. For an existing file, identify the specific change and exact replacement.
4. Explain the purpose and mathematical effect.
5. Wait for the user to insert the changes and confirm completion.

These rules also apply to Markdown files. The user controls Git commits.

## Required project documents

Read the relevant documents before proposing work:

- `PROJECT_PLAN.md` in the [Google Drive project archive](https://drive.google.com/file/d/1Y0S8Olo2poAAYMmuhbpzqFyePQjDe_uo/view): milestone dependencies, acceptance gates, and status.
- `MODEL_ASSUMPTIONS.md`: approved decisions, conventions, and unresolved inputs.
- `VERIFICATION.md`: test definitions, acceptance criteria, and actual evidence.
- `README.md`: project scope and public status.

Identify conflicts rather than silently choosing between inconsistent documents.

## Formulation and scope

The approved initial formulation is a three-DOF, four-node
Reissner–Mindlin plate-bending element using MITC4 shear interpolation.

The primary formulation reference is Bathe and Dvorkin (1985),
DOI: 10.1002/nme.1620210213.

Use one consistent convention from that source. Document every necessary
notation, node-order, coordinate, and DOF mapping before implementation.
Do not combine formulas from differently signed or differently ordered
formulations without an explicit derivation demonstrating equivalence.

Call the initial implementation a plate-bending solver. A membrane-plus-plate
flat-shell extension is optional future work.

Do not substitute a plane-stress element for transverse plate bending.

Do not invent chassis dimensions, material properties, forces, or numerical
tolerances. Keep unresolved inputs marked `TBD`.

## Incremental development

Work only on the current milestone.

For each milestone:

1. Define equations, assumptions, inputs, and outputs.
2. Plan functions, interfaces, array dimensions, and dependencies.
3. Define verification procedures and acceptance criteria before implementation.
4. Propose the implementation for that milestone only.
5. Explain how the equations correspond to the code.
6. Let the user add the code and execute the tests.
7. Evaluate the actual results.
8. Correct failures before proceeding.
9. Obtain explicit user acceptance.
10. Continue only after acceptance.

Passing execution or producing plausible plots does not establish correctness.

Local element verification precedes global assembly. Connected-patch tests,
global solves, locking studies, and solution-convergence studies follow the
implementation of assembly, loads, boundary conditions, and the solver.

## Verification and regression

Use complementary, reasonably independent tests.

Distinguish floating-point error, conditioning, discretization error, reference
uncertainty, and differences between physical theories.

Set justified acceptance criteria before judging results. Never weaken a
criterion merely to make a failing result pass.

Record whether tests are planned, implemented, executed, passed, or accepted.
Do not claim a pass without execution evidence.

After every later milestone, rerun all previously accepted verification tests
as regression tests. A later milestone cannot be accepted while a required
regression fails or remains unexecuted.

Record what each test establishes and what it cannot detect.

Use C = F^T u = 2U only for force-controlled linear problems with zero prescribed
displacement and a consistent load vector. Nonzero prescribed displacements
require support-work accounting.

## Coding conventions

Use Python, NumPy, SciPy, Matplotlib, and pytest where appropriate.

Prefer readable mathematical functions, explicit names, documented array
shapes, and SciPy sparse matrices for global systems.

Document:

- units, axes, and sign conventions;
- node, element, and DOF ordering;
- shape functions and coordinate transformations;
- constitutive matrices and thickness dependence;
- integration and MITC4 shear interpolation;
- loads, constraints, and reaction conventions;
- material assumptions and limitations; and
- invalid-input handling.

Keep related functionality together; do not split trivial functions across
unnecessary files.

Avoid black-box FEA or topology optimization libraries. Routine numerical
linear algebra, plotting, and testing libraries are acceptable.

Do not refactor accepted code or add unrelated features without justification.

## Required milestone response format

1. Milestone objective
2. Mathematical foundation
3. Implementation design
4. Verification tests and acceptance criteria
5. Proposed code files
6. Instructions for running the tests
7. Expected outputs and numerical behavior
8. Known limitations and unresolved issues
9. Key concepts the students must understand

Include a few challenging oral-defense questions at milestone review.

Never assume milestone acceptance from silence or from approval of an
individual modeling decision.
