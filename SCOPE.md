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
- Ply stress and strain recovery, interlaminar stress from equilibrium, failure criteria and array exposures.
- Stress fields near a laminate's edge that depend only on the laminates, the
  distance and the loads: a straight free edge and the energy release rate
  there, and later holes and ply drops ([decision 0005](docs/decisions/0005-edge-stress-fields.md)).
- The cohesive law of the interface between two plies, at a point: traction, damage and
  tangent for a separation and a damage the caller stores ([decision 0006](docs/decisions/0006-cohesive-law.md)).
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
| Cohesive elements and crack growth simulation | [shell-fem](https://github.com/samhughes-fea/shell-fem), once its own record allows them; the cohesive law they would use is here ([decision 0006](docs/decisions/0006-cohesive-law.md)) |
| Delamination fatigue: onset and crack growth rate | a separate fatigue repository, which takes the energy release rates and toughness from here ([decision 0006](docs/decisions/0006-cohesive-law.md)) |
| Ply fatigue and constant-life diagrams | Not in the suite ([decision 0002](docs/decisions/0002-no-fatigue.md)) |
| Progressive damage and stiffness degradation of plies | Not in the suite ([decision 0003](docs/decisions/0003-no-progressive-damage.md)) |

A feature that needs the geometry of a part, a mesh of it or its solver belongs
downstream.
