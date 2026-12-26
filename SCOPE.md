# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 2 of the suite: it imports no other tool.

`laminate-constitutive-model` is the constitutive behaviour of composite plies
and laminates, on its own.

## In scope

- Ply materials: orthotropic (2D and 3D) and general anisotropic 3D stiffness,
  the material card and material library
  types with a small handbook library for examples and verification,
  temperature-dependent and hygrothermal properties, and loss factors (material
  damping) with the loss stiffness they give.
- Plies and laminates: Q, Q̄, stiffness invariants, ABD and offsets.
- Section stiffness of the through-thickness theories (CLPT, FSDT, refined
  zig-zag, layerwise) as generalised section matrices.
- Ply stress and strain recovery, failure criteria and array exposures.
- Exact elasticity solutions used as benchmarks (Pagano's plate).

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Which plies exist, their order and angle rule (the ply book) | plybook |
| Shell and solid finite elements, meshing | [shell-fem](https://github.com/samhughes-fea/shell-fem) |
| Measured, fitted or published material cards of record | a materials or blade database, converted and passed in by the caller |
| Cross-section stiffness of a whole section | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Beam solvers | [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Cohesive elements and crack growth simulation | [shell-fem](https://github.com/samhughes-fea/shell-fem), once its own record allows them; the interface laws they would use are planned here ([decision 0006](docs/decisions/0006-interface-laws.md)) |
| Ply fatigue, constant-life diagrams, load spectra and damage sums | Not in the suite ([decision 0002](docs/decisions/0002-no-fatigue.md)) |
| Progressive damage and stiffness degradation of plies | Not in the suite ([decision 0003](docs/decisions/0003-no-progressive-damage.md)) |

A feature that needs geometry, a mesh or a solver belongs downstream.
