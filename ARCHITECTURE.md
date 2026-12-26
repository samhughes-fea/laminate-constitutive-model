# Architecture

How the package is put together: its modules and their layers, the rules that
keep them apart and where it can be extended. The reasons behind the big choices
are in [docs/decisions/](docs/decisions/README.md); the theory behind each module
is in the R manual.

## What the package is

`laminate_constitutive_model` holds the constitutive behaviour of composite plies
and laminates at a point: materials, plies, laminates and their ABD matrix, the
section stiffness of the through-thickness theories, hygrothermal loads, ply stress
recovery, failure criteria and Pagano's exact plate solution. [SCOPE.md](https://github.com/samhughes-fea/laminate-constitutive-model/blob/main/SCOPE.md)
lists what belongs here and where everything else lives.

## Modules

Each module is a layer: it imports only from the layers below it. `__init__.py`
re-exports every public name, so users import from the package, never from a
module.

```mermaid
graph TD
    M3[laminate_materials_3d<br/>constants, strengths, 3D rotations]
    HT[laminate_hygrothermal<br/>expansion, free strain, resultants]
    HTP[laminate_hygrothermal_profile<br/>per-ply profiles, eigenstrain]
    DAMP[laminate_damping<br/>loss factors, loss stiffness]
    MAT[laminate_materials<br/>material cards, library]
    MECH[laminate_mechanics<br/>Ply, Laminate, Q̄, invariants]
    KIN[laminate_kinematics<br/>ABD, CLPT, FSDT, RZT, layerwise, recovery]
    THY[laminate_theories<br/>theory registry, hierarchy]
    DER[laminate_derivatives<br/>layup derivatives]
    AN[laminate_analysis<br/>compliance, load solve, first-ply failure]
    TEMP[laminate_temperature<br/>temperature tables]
    E3D[laminate_elasticity_3d<br/>Pagano's plate]
    IL[laminate_interlaminar<br/>interlaminar stress from equilibrium]
    NAV[laminate_navier<br/>the theories on Pagano's plate]
    EDGE[laminate_free_edge<br/>stresses at a free edge]
    DEL[laminate_edge_delamination<br/>energy release rate at a free edge]
    ONS[laminate_edge_onset<br/>coupled strength and energy onset]
    HOLE[laminate_hole<br/>stresses round a circular hole]
    DROP[laminate_ply_drop<br/>stresses at a square ply drop]
    FRAC[laminate_fracture<br/>mixed-mode toughness]
    COH[laminate_cohesive<br/>cohesive law of an interface]
    TW[_tsai_wu<br/>Tsai–Wu tensors]
    MS[_max_strain<br/>maximum strain equivalent stress]
    EXP[laminate_ply_exposure<br/>array exposures, gradients, Puck]
    FC[laminate_failure_criteria<br/>single-state criteria, registry]
    LOG[stage_log<br/>stage timing]
    HT --> M3
    HTP --> HT
    DAMP --> M3
    MAT --> DAMP
    MAT --> HT
    MAT --> M3
    MECH --> MAT
    KIN --> MECH
    KIN --> HT
    KIN --> LOG
    THY --> KIN
    TEMP --> MECH
    DER --> MECH
    DER -. shear stiffness, at call time .-> KIN
    AN --> KIN
    AN --> FC
    E3D --> MECH
    NAV --> KIN
    IL --> KIN
    EDGE --> KIN
    EDGE --> FC
    DEL --> EDGE
    DEL --> FRAC
    ONS --> DEL
    HOLE --> EDGE
    DROP --> DEL
    COH --> FRAC
    TW --> M3
    EXP --> TW
    FC --> TW
    MS --> M3
    EXP --> MS
    FC --> MS
    FC --> MAT
    FC -. Puck, at call time .-> EXP
```

| Module | Holds | Theory |
|---|---|---|
| `laminate_materials_3d` | `ElasticProperties3D`, `StrengthProperties3D`, 3D stress and strain rotations | [R1](docs/r/R1_materials.md) |
| `laminate_hygrothermal` | `HygrothermalProperties`, `HygrothermalState`, `HygrothermalEngine`, the `ThroughThicknessState` protocol | [R7](docs/r/R7_hygrothermal.md) |
| `laminate_hygrothermal_profile` | `ThroughThicknessProfile`, `PlyProfile`: per-ply polynomial temperature, moisture and eigenstrain | [R7](docs/r/R7_hygrothermal.md) Section 3.6 |
| `laminate_materials` | `MaterialCard`, the repository interface and `MaterialLibrary`, the default library | [R1](docs/r/R1_materials.md) |
| `laminate_mechanics` | `Ply`, `Laminate`, $\bar{\mathbf{Q}}$ by the Reuter matrix and by the invariants | [R2](docs/r/R2_ply_stiffness.md) |
| `laminate_theories` | the registry that creates a theory by name and lists the theories in hierarchy order | [R11](docs/r/R11_theory_hierarchy.md) |
| `laminate_kinematics` | `integrate_abd`, the kinematic models and their generalised sections, `ply_stress_strain` | [R3](docs/r/R3_clpt_abd.md)–[R6](docs/r/R6_layerwise.md), [R8](docs/r/R8_ply_recovery.md) |
| `laminate_interlaminar` | `interlaminar_stress`, `interlaminar_stress_from_resultants`: transverse shear and σz from 3D equilibrium | [R8](docs/r/R8_ply_recovery.md) |
| `laminate_temperature` | `TemperatureDependentMaterial`, `laminate_at_temperature` | [R7](docs/r/R7_hygrothermal.md) |
| `laminate_elasticity_3d` | `PaganoPlate`, `PaganoProfile` | [R10](docs/r/R10_pagano.md) |
| `laminate_navier` | `NavierPlate`, the Navier solution of any section model | [R10](docs/r/R10_pagano.md) Section 3.6 |
| `laminate_free_edge` | `FreeEdge`, `FreeEdgeField`: stresses next to a straight free edge | [R13](docs/r/R13_free_edge.md) |
| `laminate_edge_delamination` | `DelaminatedEdge`, `DelaminatedEdgeField`, `EnergyReleaseRate`: a delamination at that edge | [R14](docs/r/R14_edge_delamination.md) |
| `laminate_edge_onset` | `coupled_delamination_onset`, `CoupledOnset` | [R15](docs/r/R15_coupled_onset.md) |
| `laminate_hole` | `CircularHole`, `HoleDelamination`: stresses round a circular hole | [R16](docs/r/R16_hole.md) |
| `laminate_ply_drop` | `PlyDrop`, `PlyDropField`: stresses on both sides of a square ply drop | [R17](docs/r/R17_ply_drop.md) |
| `laminate_fracture` | `InterlaminarToughness`, `benzeggagh_kenane` | [R14](docs/r/R14_edge_delamination.md) |
| `laminate_cohesive` | `CohesiveLaw`, `CohesiveResponse`: traction against separation of a ply interface | [R18](docs/r/R18_cohesive_law.md) |
| `_tsai_wu` | the Tsai–Wu strength tensors, shared by the two failure modules (private) | [R9](docs/r/R9_failure.md) |
| `_max_strain` | the equivalent stress of the maximum strain criterion, shared likewise (private) | [R9](docs/r/R9_failure.md) |
| `laminate_ply_exposure` | array exposures, their gradients, Puck's action-plane search | [R9](docs/r/R9_failure.md) |
| `laminate_failure_criteria` | `FailureCriterion` and its subclasses, the criteria registry | [R9](docs/r/R9_failure.md) |
| `stage_log` | wall-clock stage reports on one shared logger | – |

Two imports point upwards only for type checking or at call time:
`laminate_hygrothermal` and `laminate_hygrothermal_profile` name `Ply` and `Laminate` under `TYPE_CHECKING`, and
`PuckCriterion` imports `puck_exposure` inside its methods. The Tsai–Wu tensors sit
in `_tsai_wu` so that the two failure modules do not import each other at load time
(#25).

## Rules that keep it this way

These are hard rules 16 and 17 in [AGENTS.md](https://github.com/samhughes-fea/laminate-constitutive-model/blob/main/AGENTS.md):

- **NumPy only.** `src/` needs NumPy and the standard library and nothing else.
  `tests/test_import_boundary.py` walks every import in the source tree, including
  imports inside functions, and fails on any other package. The one exception is
  optional: `PaganoPlate` uses SciPy's matrix exponential when SciPy is installed
  and a NumPy Taylor series with scaling and squaring when it is not.
- **Imports point down the suite.** implicit-geometry-kernel, plybook, shell-fem,
  anisotropic-section-model and 1d-fem build on this package; it imports none of
  them. The same test fails on any import of theirs.

## Consumers and the hand-off

Four packages of the suite build plies, laminates or sections on this one. Each
takes what it needs through the public API and keeps no law of its own:

| Consumer | Takes from this package | Never has its own |
|---|---|---|
| plybook | `MaterialCard` (including an `AnisotropicProperties3D` law and the full expansion tensor) to build `Ply` and `Laminate` | stiffness or ply law |
| anisotropic-section-model | 3D ply stiffness and its rotation, free strains, failure criteria, shear correction, through a thin adapter | material, laminate theory or strength types |
| 1d-fem | laminates and ply failure for spanwise checks | ply law |
| shell-fem | laminates and properties for its shell sections | ply law |

This package never takes where a ply is (the geometry kernel), which plies exist or
their angle rule (plybook), or anything about a whole section
(anisotropic-section-model).

- **General material.** plybook passes a general material in as a `MaterialCard`
  whose `elastic` is an `AnisotropicProperties3D`. To become a `Ply` it must be
  monoclinic about z: `Ply` refuses any other stiffness, and `PaganoPlate` and
  `NavierPlate` refuse one that is not orthotropic.
- **Expansion.** The full expansion tensor travels on `MaterialCard.hygrothermal`,
  so plybook passes it on with the card and keeps no second map.
- **Eigenstrain and the through-thickness state.** anisotropic-section-model builds
  the `ThroughThicknessProfile` (temperature, moisture and eigenstrain per ply).
  plybook supplies only the layup and the cards.
- **Derivatives.** Layup derivatives ([R12](docs/r/R12_layup_derivatives.md)) are
  with respect to a ply's angle (per degree) and thickness, with the mid-plane held
  fixed by default (`fixed_surface="mid-plane"`). plybook's design map uses the same
  variables and convention.

## Extension points

- **Failure criteria** register by name with
  `register_criterion` and are built with
  `create_criterion`. A new criterion
  subclasses `FailureCriterion`, gets an R9
  section and comes with a published reference case in `tests/`.
- **Kinematic theories** subclass
  `KinematicModel`, which asks for the
  section stiffness (`abd_matrix`, `transverse_shear_matrix`) and the shear recovery
  (`shear_strain_operator`); a theory with enrichment functions also builds its
  generalised section (R4).
- **Material sources** implement the
  `MaterialRepository` interface;
  `MaterialLibrary` is the in-memory one.
