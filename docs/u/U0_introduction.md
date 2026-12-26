# U0 · Introduction

laminate-constitutive-model is the constitutive behaviour of composite plies and
laminates, on its own. Given ply materials, thicknesses and angles, it returns the
stiffness of the ply and of the laminate, the section stiffness of four
through-thickness theories, the resultants of temperature and moisture changes, the
stress and strain in each ply, and the failure index of each ply under seven criteria.
It has no mesh, solver or geometry of a structure, and it needs NumPy alone.

## What it computes

| Capability | Main names | Theory |
|---|---|---|
| Orthotropic and general anisotropic materials in 3D and a library of material cards | `ElasticProperties3D`, `AnisotropicProperties3D`, `StrengthProperties3D`, `MaterialCard`, `create_default_library` | R1 |
| Ply stiffness Q, Q̄ and the stiffness invariants | `Ply`, `transform_reduced_stiffness`, `stiffness_invariants` | R2 |
| Laminates and the ABD matrix, with a reference-surface offset | `Laminate`, `integrate_abd` | R3 |
| Section stiffness of CLPT, FSDT, refined zig-zag and layerwise theories | `CLPTModel`, `FSDTModel`, `RefinedZigZagModel`, `LayerwiseModel` | R4 to R6 |
| Thermal and moisture expansion, resultants, temperature-dependent properties | `HygrothermalEngine`, `HygrothermalState`, `TemperatureDependentMaterial` | R7 |
| Ply stress and strain from mid-plane strain and curvature | `ply_stress_strain` | R8 |
| Interlaminar shear and normal stress from 3D equilibrium | `interlaminar_stress`, `interlaminar_stress_from_resultants` | R8 |
| Failure criteria and array exposures | `create_criterion`, `ply_exposures` | R9 |
| Interlaminar stresses and delamination onset at a straight free edge | `FreeEdge` | R13 |
| Energy release rate of an edge delamination and mixed-mode toughness | `DelaminatedEdge`, `InterlaminarToughness`, `benzeggagh_kenane` | R14 |
| Onset of an edge delamination by strength and energy together | `coupled_delamination_onset` | R15 |
| Stresses and delamination onset round a circular hole | `CircularHole` | R16 |
| Stresses at a square ply drop, and the energy of a delamination from it | `PlyDrop` | R17 |
| Cohesive law of a ply interface: traction, damage and tangent | `CohesiveLaw` | R18 |
| Pagano's exact 3D solution of a cross-ply plate, as a benchmark | `PaganoPlate` | R10 |

## What it does not do

A feature that needs the geometry of a part, a mesh of it or its solver belongs downstream
([scope](../../SCOPE.md)).

| Package | Holds | Depends on |
|---|---|---|
| **laminate-constitutive-model** (this one) | materials, plies, laminates, ABD, section stiffness, hygrothermal resultants, failure criteria | NumPy |
| [implicit-geometry-kernel](https://samhughes-fea.github.io/implicit-geometry-kernel/) | blade and section geometry | NumPy, Shapely, Numba |
| [shell-fem](https://github.com/samhughes-fea/shell-fem) | shell and solid elements, solver, meshing, blade shell models | this package and the geometry kernel |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | thin-walled beam-section theory | this package |

This package imports none of them; they build on it.

## How to cite

Cite the release you used. The repository's
[`CITATION.cff`](../../CITATION.cff)
holds the details, and GitHub's **Cite this repository** button formats them.

## Licence

MIT.
