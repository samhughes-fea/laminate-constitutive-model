# Examples

Worked examples of the package on its own: no mesh and no solver. Each one is a
script in [examples/](../../examples) that draws its figure, prints one number
against a closed form or a published value, and fails if that number is out of
tolerance. The same check runs in `scripts/validation.py`, so it appears in the
[V manual](../v/index.md) tables too.

| # | Example | What it shows |
|---|---|---|
| 01 | [Failure envelopes](01_failure_envelopes.md) | Maximum stress, Tsai-Hill, Tsai-Wu, Hashin and Puck envelopes for a T300/5208 ply |
| 02 | [Stiffness polars](02_stiffness_polars.md) | Ex, Gxy and νxy against direction for four stacks; Q̄ from the invariants; flexural modulus |
| 03 | [Theories against Pagano](03_theories_vs_pagano.md) | CLPT, FSDT, RZT and layerwise against the exact 3D solution of a thick plate |
| 04 | [Ply stress through the thickness](04_ply_stress_through_thickness.md) | Strain, stress and material-axis stress in every ply under tension and bending |
| 05 | [Thermal warping](05_thermal_warping.md) | The saddle of a cooled unsymmetric cross-ply, and how moisture cancels it |
| 06 | [Laminate failure envelopes](06_laminate_failure_envelopes.md) | First-ply failure envelopes in force resultants for five criteria |
| 07 | [Hot/wet knockdown](07_hot_wet_knockdown.md) | First-ply failure across the operating temperature, with the cure residual stress and moisture |
| 08 | [Exposures at scale](08_exposures_at_scale.md) | Every criterion on 40 000 stress states in one call, and exact gradients |
| 09 | [Building a material card](09_material_card_3d.md) | A card from ply constants, and its 3D stiffness turned about the normal and onto an inclined wall |
| 10 | [Plug in your own criterion or theory](10_plug_in_your_own.md) | A design strain limit and a CLPT written from scratch, registered and used by name |
| 11 | [Through-thickness profiles](11_through_thickness_profiles.md) | Moisture soaking into one face, with cure shrinkage: a symmetric plate warps, then recovers |
| 12 | [Layup tolerances](12_layup_tolerances.md) | The warp each ply's angle or thickness error causes, from the layup derivatives and by Monte Carlo |
| 13 | [Ply damping](13_ply_damping.md) | The flexural loss factor of a laminate from the loss factors of its ply |
| 14 | [Sandwich shear](14_sandwich_shear.md) | 5/6 against the equilibrium shear correction for a foam core, with Pagano's exact solution |
| 15 | [General stiffness](15_general_stiffness.md) | A repeating block of plies smeared into one material with a monoclinic 6 × 6 stiffness |
| 16 | [Circular hole](16_circular_hole.md) | Interlaminar stresses round a hole against 3D finite elements, and where it delaminates first |
| 17 | [Ply drop](17_ply_drop.md) | Shear and peel on both sides of a square ply drop, and the price of dropping plies in blocks |
| 18 | [Cohesive law](18_cohesive_law.md) | Traction as two plies open and slide apart, the energy it takes, and sliding after damage in opening |

Run them all from the repository root:

```bash
pip install -e ".[examples]"     # the package plus matplotlib
python examples/run_all.py       # every example, figures into each folder
```

Examples that solve plates, shells and blades are in
[shell-fem](https://github.com/samhughes-fea/shell-fem/tree/main/examples); the
beam-section examples are in
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples).

```{toctree}
:hidden:
:maxdepth: 1

01_failure_envelopes
02_stiffness_polars
03_theories_vs_pagano
04_ply_stress_through_thickness
05_thermal_warping
06_laminate_failure_envelopes
07_hot_wet_knockdown
08_exposures_at_scale
09_material_card_3d
10_plug_in_your_own
11_through_thickness_profiles
12_layup_tolerances
13_ply_damping
14_sandwich_shear
15_general_stiffness
16_circular_hole
17_ply_drop
18_cohesive_law
```
