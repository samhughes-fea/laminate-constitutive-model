# R · Reference theory

The R manual derives what the package computes. Every formula the code evaluates is
derived here, equation by equation, from a stated definition or a cited result; the
other manuals cite these documents by key, [R2], and their equations by number,
(R2.4), rather than restating them.

## Documents

| Key | Title | Implemented in | Status |
|---|---|---|---|
| [R0](R0_notation.md) | Notation and bibliography | all modules | Written |
| [R1](R1_materials.md) | Orthotropic materials in 3D: stiffness, compliance and rotations | `laminate_materials_3d` | Written |
| [R2](R2_ply_stiffness.md) | Ply stiffness: Q, Q̄, the Reuter matrix and the stiffness invariants | `laminate_mechanics` | Written |
| [R3](R3_clpt_abd.md) | Classical laminate theory and the ABD matrix, with offsets | `integrate_abd`, `CLPTModel` | Written |
| [R4](R4_generalised_fsdt.md) | Generalised section matrices and first-order shear deformation | `FSDTModel` | Written |
| [R5](R5_refined_zigzag.md) | Refined zig-zag theory | `RefinedZigZagModel` | Written |
| [R6](R6_layerwise.md) | Layerwise theory and condensation | `LayerwiseModel` | Written |
| R7 | Hygrothermal strains and resultants; temperature-dependent properties | `HygrothermalEngine`, `TemperatureDependentMaterial` | Planned |
| R8 | Ply stress and strain recovery | `ply_stress_strain` | Planned |
| R9 | Failure criteria, strength ratio and exposure | `laminate_failure_criteria`, `laminate_ply_exposure` | Planned |
| R10 | Pagano's exact solution for a cross-ply plate | `PaganoPlate` | Planned |

Until a document is written, the [README's theory notes](../../README.md#theory-notes)
and the docstrings in the [API reference](../api/index.md) are the reference.

```{toctree}
:maxdepth: 1
:caption: R documents

R0_notation
R1_materials
R2_ply_stiffness
R3_clpt_abd
R4_generalised_fsdt
R5_refined_zigzag
R6_layerwise
```

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references. The rules for derivations, equations and citations are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents).
