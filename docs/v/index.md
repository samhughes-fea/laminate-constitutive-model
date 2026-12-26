# V · Validation

The V manual is the evidence that the package computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a
closed form, an independent computation or a published solution, states the error
measured and the tolerance asserted, and names the test that keeps the check in CI.
Each R document links to the V document that checks it, and each V document links
back.

## Documents

| Key | Title | Checks | R | Tests |
|---|---|---|---|---|
| [V1](V1_ply_laminate.md) | Ply and laminate closed forms | Q, Q̄ by two routes, 3D rotations, general anisotropic stiffness, damping, ABD of one ply, cross-ply coupling, offsets, compliance, engineering constants, Kaw's thermal strains | R1–R3 | `test_materials.py`, `test_mechanics.py`, `test_kinematics.py`, `test_laminate_analysis.py`, `test_anisotropic_material.py`, `test_damping.py` |
| [V2](V2_through_thickness.md) | Through-thickness theories | Parabolic shear, k = 5/6, equilibrium shear correction, generalised section blocks, zig-zag function, layerwise = RZT | R3–R6 | `test_kinematics.py` |
| [V3](V3_hygrothermal.md) | Hygrothermal resultants and temperature tables | Coefficients, resultants against integration, per-ply profiles and eigenstrain, free ply, Hyer's curvature after cure, temperature interpolation | R7 | `test_hygrothermal.py`, `test_hygrothermal_profile.py`, `test_temperature.py` |
| [V4](V4_failure_criteria.md) | Failure criteria | Uniaxial strengths, strength ratio, interaction terms, Hashin, delamination, Puck modes B and C, published cases for every criterion, Kaw's first-ply failure | R9 | `test_failure_criteria.py`, `test_ply_exposure.py`, `test_tsai_wu_default.py`, `test_laminate_analysis.py` |
| [V5](V5_exposures.md) | Array exposures and their gradients | Against the scalar criteria and a stored reference, homogeneity, gradients against finite differences | R9 | `test_ply_exposure.py`, `test_exposure_gradients.py` |
| [V6](V6_pagano_recovery.md) | Pagano's plate and ply recovery | Published exact values, boundary and interface conditions, thin-plate limit, recovery, interlaminar stress | R8, R10 | `test_pagano.py`, `test_ply_stress_strain.py`, `test_interlaminar.py` |
| [V7](V7_theories_vs_pagano.md) | Plate theories against Pagano | Navier solutions of CLPT and FSDT, error of each theory against the exact solution over a/h | R3–R6, R10 | `test_navier.py` |
| [V8](V8_layup_derivatives.md) | Layup derivatives | Q̄ against its invariant form; ABD, free resultants and transverse shear against central differences; a thickness scaling law | R12 | `test_layup_derivatives.py` |
| [V9](V9_free_edge.md) | Stresses at a straight free edge | A section mesh in tension, bending, torsion and cooling, a published fit, equilibrium, convergence | R13 | `test_free_edge.py` |
| [V10](V10_edge_delamination.md) | Energy release rate of an edge delamination | Published mode splits, laminate-theory energy, the energy at a finite length | R14 | `test_edge_delamination.py` |
| [V11](V11_coupled_onset.md) | Onset of an edge delamination by strength and energy | Energy balance, thin-ply limit, the published singularity | R15 | `test_edge_onset.py` |
| [V12](V12_hole.md) | Stresses round a circular hole | Published plate solution and three-dimensional finite elements | R16 | `test_hole.py` |
| [V13](V13_ply_drop.md) | Stresses at a square ply drop | A section mesh, a published solution for a cracked layer | R17 | `test_ply_drop.py` |
| [V14](V14_cohesive_law.md) | Cohesive law of a ply interface | Enclosed energy against the mixed-mode toughness, pure modes, onset, tangent, change of mode | R18 | `test_cohesive.py` |

Each page states its method and shows a table of checks: the reference, the error
measured, the tolerance and the test. The tables are written by
`scripts/validation.py`, which the docs workflow runs before every build and which
fails the build if an error exceeds its tolerance, so the published errors are
those of the code the site documents. Run it locally with
`python scripts/validation.py` (rewrite the tables) or `--check` (compare only).

```{toctree}
:maxdepth: 1
:caption: V documents

V1_ply_laminate
V2_through_thickness
V3_hygrothermal
V4_failure_criteria
V5_exposures
V6_pagano_recovery
V7_theories_vs_pagano
V8_layup_derivatives
V9_free_edge
V10_edge_delamination
V11_coupled_onset
V12_hole
V13_ply_drop
V14_cohesive_law
```

The finite-element checks of these laws (Navier, Pagano,
free thermal warping, first-ply failure) are in
[shell-fem](https://github.com/samhughes-fea/shell-fem).
