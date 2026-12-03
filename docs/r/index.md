# R · Reference theory

The R manual derives what the package computes. Every formula the code evaluates is
derived here, equation by equation, from a stated definition or a cited result; the
other manuals cite these documents by key, [R2], and their equations by number,
(R2.4), rather than restating them.

## Documents

| Key | Title | Implemented in | Status |
|---|---|---|---|
| R0 | Notation and bibliography | all modules | Planned |
| R1 | Orthotropic materials in 3D: stiffness, compliance and rotations | `laminate_materials_3d` | Planned |
| R2 | Ply stiffness: Q, Q̄, the Reuter matrix and the stiffness invariants | `laminate_mechanics` | Planned |
| R3 | Classical laminate theory and the ABD matrix, with offsets | `integrate_abd`, `CLPTModel` | Planned |
| R4 | Generalised section matrices and first-order shear deformation | `FSDTModel` | Planned |
| R5 | Refined zig-zag theory | `RefinedZigZagModel` | Planned |
| R6 | Layerwise theory and condensation | `LayerwiseModel` | Planned |
| R7 | Hygrothermal strains and resultants; temperature-dependent properties | `HygrothermalEngine`, `TemperatureDependentMaterial` | Planned |
| R8 | Ply stress and strain recovery | `ply_stress_strain` | Planned |
| R9 | Failure criteria, strength ratio and exposure | `laminate_failure_criteria`, `laminate_ply_exposure` | Planned |
| R10 | Pagano's exact solution for a cross-ply plate | `PaganoPlate` | Planned |

Until a document is written, the [README's theory notes](../../README.md#theory-notes)
and the docstrings in the [API reference](../api/index.md) are the reference.

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references. The rules for derivations, equations and citations are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents).
