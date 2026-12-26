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
| [R7](R7_hygrothermal.md) | Hygrothermal strains and resultants; temperature-dependent properties | `HygrothermalEngine`, `TemperatureDependentMaterial` | Written |
| [R8](R8_ply_recovery.md) | Ply stress and strain recovery, interlaminar stress | `ply_stress_strain`, `interlaminar_stress` | Written |
| [R9](R9_failure.md) | Failure criteria, strength ratio and exposure | `laminate_failure_criteria`, `laminate_ply_exposure` | Written |
| [R10](R10_pagano.md) | Pagano's exact solution for a cross-ply plate | `PaganoPlate`, `NavierPlate` | Written |
| [R11](R11_theory_hierarchy.md) | The theory hierarchy and the section interface for shell elements | `SectionModel`, `laminate_theories` | Written |
| [R12](R12_layup_derivatives.md) | Layup derivatives: ply angle and ply thickness | `laminate_derivatives` | Written |
| [R13](R13_free_edge.md) | Interlaminar stresses at a straight free edge | `FreeEdge` | Written |
| [R14](R14_edge_delamination.md) | Energy release rate of an edge delamination, mixed-mode toughness | `DelaminatedEdge`, `benzeggagh_kenane` | Written |
| [R15](R15_coupled_onset.md) | Onset of an edge delamination by strength and energy | `coupled_delamination_onset` | Written |
| [R16](R16_hole.md) | Stresses round a circular hole | `CircularHole` | Written |
| [R17](R17_ply_drop.md) | Stresses at a square ply drop | `PlyDrop` | Written |
| [R18](R18_cohesive_law.md) | Cohesive law of a ply interface | `CohesiveLaw` | Written |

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
R7_hygrothermal
R8_ply_recovery
R9_failure
R10_pagano
R11_theory_hierarchy
R12_layup_derivatives
R13_free_edge
R14_edge_delamination
R15_coupled_onset
R16_hole
R17_ply_drop
R18_cohesive_law
```

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references. The rules for derivations, equations and citations are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents).
