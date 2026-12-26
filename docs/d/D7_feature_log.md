# D7 · Feature log

**Audience: internal.** The curated record of features since the split (0.2.0),
under the shared
[feature log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs).
Each entry names what was added, the theory and validation pages that cover it, and
the pull request.

| ID | Feature | Theory | Validation | PR | Release |
|---|---|---|---|---|---|
| FD-001 | Array exposures: maximum stress, Tsai–Wu, Hashin, Puck and the envelope, vectorised over `(..., 6)` | [R9](../r/R9_failure.md) | [V5](../v/V5_exposures.md) | – | 0.3.0 |
| FD-002 | Puck's criterion, `PuckCriterion` and `PuckParameters`, registered as `"puck"` | [R9](../r/R9_failure.md) | [V4](../v/V4_failure_criteria.md) | – | 0.3.0 |
| FD-003 | `ply_stress_strain`: ply stress and strain at sample heights, in laminate and material axes, with a hygrothermal state | [R8](../r/R8_ply_recovery.md) | [V6](../v/V6_pagano_recovery.md) | – | 0.4.0 |
| FD-004 | Stress gradients of the Tsai–Wu and maximum stress exposures, with the mode gap | [R9](../r/R9_failure.md) | [V5](../v/V5_exposures.md) | #21 | 0.4.0 |
| FD-005 | Documentation site: the U, R, V and D manuals, NumPy docstrings, doctests and the measured V tables | – | – | #18, #19, #22, #24, #27, #28, #30 | 0.4.0, 0.5.0 |
| FD-006 | Stress gradients of the Hashin and Puck exposures, with Newton refinement of the fracture angle | [R9](../r/R9_failure.md) | [V5](../v/V5_exposures.md) | #25 | 0.5.0 |
| FD-007 | The theory hierarchy: `TheoryKinematics` per theory, `dofs_per_node`, and `create_section_model` / `available_section_models` / `register_section_model` | [R11](../r/R11_theory_hierarchy.md) | `tests/test_theories.py` | #51 | 0.6.0 |
| FD-008 | Laminate analysis: compliance, membrane and bending engineering constants, `solve_strains`, and `first_ply_failure` with the hygrothermal part held fixed | [R3](../r/R3_clpt_abd.md), [R9](../r/R9_failure.md) | [V1](../v/V1_ply_laminate.md), [V4](../v/V4_failure_criteria.md) | #53 | 0.6.0 |
| FD-010 | `MaterialStrength` (a material's strengths with its Tsai–Wu interaction and Puck parameters), `ElasticProperties3D.from_ply_constants`, and the general 3D rotation `ply_axes_3d`, `bond_matrix_3d`, `rotate_stiffness_to_axes` | [R1](../r/R1_materials.md), [R9](../r/R9_failure.md) | `tests/test_rotation_3d.py`, `tests/test_ply_exposure.py` | #73 | 0.7.0 |
| FD-011 | Material cards without published strengths: `MaterialCard.strength` may be `None`, `require_strength()` and `has_strength`; failure analysis refuses such a card | [R1](../r/R1_materials.md) | `tests/test_materials.py`, `tests/test_temperature.py` | #100 | 0.8.0 |
| FD-012 | The energy-consistent transverse shear stiffness of any stack from cylindrical bending: `equilibrium_shear_correction`, `FSDTModel(shear_correction="equilibrium")` | [R4](../r/R4_generalised_fsdt.md) | [V2](../v/V2_through_thickness.md), [V7](../v/V7_theories_vs_pagano.md) | #110 | 0.9.0 |
| FD-013 | General anisotropic ply stiffness: `AnisotropicProperties3D`, the `ElasticMaterial3D` protocol, `is_monoclinic_z` and `is_orthotropic` | [R1](../r/R1_materials.md) | [V1](../v/V1_ply_laminate.md) | #118 | 0.10.0 |
| FD-014 | Full expansion tensor: `HygrothermalProperties` takes 6-component thermal and moisture expansion (shear terms `alpha23`, `alpha13`, `alpha12`, `beta23`, `beta13`, `beta12`), `HygrothermalProperties.from_vectors` and `is_monoclinic_about_z`; a `Ply` refuses the transverse shear terms | [R7](../r/R7_hygrothermal.md) | [V3](../v/V3_hygrothermal.md) | #114 | 0.10.0 |
| FD-009 | `NavierPlate`: Navier solution of a cross-ply plate under any section model, with equilibrium shear recovery; every theory measured against Pagano's solution | [R10](../r/R10_pagano.md) | [V7](../v/V7_theories_vs_pagano.md) | #52 | 0.6.0 |
| FD-015 | Per-ply polynomial through-thickness states with an eigenstrain: `ThroughThicknessProfile`, `PlyProfile` and the `ThroughThicknessState` protocol that `HygrothermalState` also meets; exact N and M, generalised-section quadrature tied to the profile degree (#115) | [R7](../r/R7_hygrothermal.md) | [V3](../v/V3_hygrothermal.md) | #119 | 0.10.0 |
| FD-016 | Layup derivatives: rotated 6×6 C, Q̄, Q̄_s and free strain per degree of ply angle; ABD and free resultants per ply angle and thickness, with a stated fixed surface | [R12](../r/R12_layup_derivatives.md) | [V8](../v/V8_layup_derivatives.md) | #120 | 0.10.0 |
| FD-017 | Material damping: `DampingProperties` (loss factors per Voigt component, complex compliance and stiffness, loss stiffness `C''`, `Q''`, `Q_s''`), `MaterialCard.damping` and `loss_stiffness()`, interpolated with temperature | [R1](../r/R1_materials.md) | [V1](../v/V1_ply_laminate.md) | #127 | 0.11.0 |
| FD-018 | Layup derivatives of the transverse shear stiffness: `transverse_shear_derivatives` for FSDT (fixed and equilibrium factor) and the CLPT penalty, per ply angle and thickness | [R12](../r/R12_layup_derivatives.md) | [V8](../v/V8_layup_derivatives.md) | #131 | 0.12.0 |
| FD-019 | Array exposures per failure mode, `max_stress_mode_exposures` and `hashin_mode_exposures`, and the Tsai–Hill array exposure `tsai_hill_exposure` | [R9](../r/R9_failure.md) | `tests/test_ply_exposure.py` | #141 | 0.13.0 |
| FD-020 | Enrichment strains in the ply recovery: `ply_stress_strain` takes the full RZT or layerwise `section` and its amplitude gradients `grad_a` (#39) | [R8](../r/R8_ply_recovery.md) | [V6](../v/V6_pagano_recovery.md) | #137 | 0.13.0 |
| FD-021 | Interlaminar stresses from 3D equilibrium: `interlaminar_stress` and `interlaminar_stress_from_resultants` give τyz, τxz and σz through any laminate from strain or resultant gradients (#38) | [R8](../r/R8_ply_recovery.md) | [V6](../v/V6_pagano_recovery.md) | #143 | 0.13.0 |
| FD-022 | Maximum strain criterion: `MaximumStrainCriterion`, registered as `"max_strain"`, `max_strain_exposure` and its gradient, and `FailureCriterion.for_material`, which gives a criterion each ply's material | [R9](../r/R9_failure.md) | [V4](../v/V4_failure_criteria.md), [V5](../v/V5_exposures.md) | #145 | 0.13.0 |
| FD-023 | `FreeEdge`: interlaminar stresses next to a straight free edge for in-plane, bending, twist and hygrothermal loads, their averages, and delamination onset at every interface | [R13](../r/R13_free_edge.md) | [V9](../v/V9_free_edge.md) | #150 | 0.14.0 |
| FD-024 | Interlaminar shear strength that rises under through-thickness compression: `shear_enhancement` on `DelaminationOnsetCriterion`, off by default (#153) | [R9](../r/R9_failure.md) | [V4](../v/V4_failure_criteria.md) | #154 | 0.14.0 |
| FD-025 | `DelaminatedEdge`: energy release rate of an edge delamination, long or of a given length, by mode; `InterlaminarToughness` and `benzeggagh_kenane`: toughness under mixed modes | [R14](../r/R14_edge_delamination.md) | [V10](../v/V10_edge_delamination.md) | #159 | 0.14.0 |
| FD-026 | `coupled_delamination_onset`: load and first length of an edge delamination by strength and energy together (Leguillon) | [R15](../r/R15_coupled_onset.md) | [V11](../v/V11_coupled_onset.md) | #163 | 0.14.0 |
| FD-027 | `CircularHole`: in-plane resultants, edge strain, interlaminar stresses and delamination onset round a circular hole in a symmetric laminate | [R16](../r/R16_hole.md) | [V12](../v/V12_hole.md) | #165 | 0.14.0 |
| FD-028 | `PlyDrop`: stresses on both sides of a square ply drop, with free ends or a filler, their averages and onset, and the energy release rate of a long delamination from it | [R17](../r/R17_ply_drop.md) | [V13](../v/V13_ply_drop.md) | #166 | 0.14.0 |
| FD-029 | `CohesiveLaw`: bilinear cohesive law of a ply interface with a mixed-mode toughness; traction, damage and tangent (#162) | [R18](../r/R18_cohesive_law.md) | [V14](../v/V14_cohesive_law.md) | #164 | 0.14.0 |

Earlier features, from before the split, are in the
[changelog](https://github.com/samhughes-fea/laminate-constitutive-model/blob/main/CHANGELOG.md)
under 0.1.0 and 0.2.0.
