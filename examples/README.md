# Examples

Worked examples of the laminate model on its own: no mesh and no solver. Each one
lives in its own folder with its script, the figures it produces and a README that
walks through the model and how to read the results.

| # | Example | What it shows | Main API |
|---|---|---|---|
| 01 | [Failure envelopes](01_failure_envelopes/) | Maximum stress, Tsai-Hill, Tsai-Wu, Hashin and Puck envelopes for a T300/5208 ply | failure criteria |
| 02 | [Stiffness polars](02_stiffness_polars/) | Ex, Gxy and νxy against direction for four stacks; Q̄ from the invariants; flexural modulus | `membrane_constants`, `bending_constants`, `stiffness_invariants` |
| 03 | [Theories against Pagano](03_theories_vs_pagano/) | CLPT, FSDT, RZT and layerwise against the exact 3D solution of a thick plate; delamination onset | `PaganoPlate`, `NavierPlate`, `create_section_model`, `DelaminationOnsetCriterion` |
| 04 | [Ply stress through the thickness](04_ply_stress_through_thickness/) | Strain, stress and material-axis stress in every ply under tension and bending | `solve_strains`, `ply_stress_strain` |
| 05 | [Thermal warping](05_thermal_warping/) | The saddle of a cooled unsymmetric cross-ply, and how moisture cancels it | `HygrothermalState`, `solve_strains` |
| 06 | [Laminate failure envelopes](06_laminate_failure_envelopes/) | First-ply failure envelopes in force resultants for five criteria | `first_ply_failure` |
| 07 | [Hot/wet knockdown](07_hot_wet_knockdown/) | First-ply failure across the operating temperature, with the cure residual stress and moisture | `TemperatureDependentMaterial`, `laminate_at_temperature` |
| 08 | [Exposures at scale](08_exposures_at_scale/) | Every criterion on 40 000 stress states in one call, and exact gradients | `ply_exposures`, `ply_exposure_gradients` |
| 09 | [Building a material card](09_material_card_3d/) | A card from ply constants, and its 3D stiffness turned about the normal and onto an inclined wall | `MaterialCard`, `from_ply_constants`, `ply_axes_3d`, `rotate_stiffness_to_axes` |
| 10 | [Plug in your own criterion or theory](10_plug_in_your_own/) | A design strain limit and a CLPT written from scratch, registered and used by name | `register_criterion`, `register_section_model`, `FailureCriterion`, `SectionModel` |
| 11 | [Through-thickness profiles](11_through_thickness_profiles/) | Moisture soaking into one face, with cure shrinkage: a symmetric plate warps, then recovers | `ThroughThicknessProfile`, `solve_strains`, `ply_stress_strain` |
| 12 | [Layup tolerances](12_layup_tolerances/) | The warp each ply's angle or thickness error causes, from the layup derivatives and by Monte Carlo | `abd_derivatives`, `free_resultant_derivatives` |
| 13 | [Ply damping](13_ply_damping/) | The flexural loss factor of a laminate from the loss factors of its ply | `DampingProperties` |
| 14 | [Sandwich shear](14_sandwich_shear/) | 5/6 against the equilibrium shear correction for a foam core, with Pagano's exact solution | `FSDTModel("equilibrium")`, `equilibrium_shear_correction`, `NavierPlate`, `PaganoPlate` |
| 15 | [General stiffness](15_general_stiffness/) | A repeating block of plies smeared into one material with a monoclinic 6 × 6 stiffness | `AnisotropicProperties3D`, `is_monoclinic_z` |
| 16 | [Circular hole](16_circular_hole/) | Interlaminar stresses round a hole against 3D finite elements, and where it delaminates first | `CircularHole` |
| 17 | [Ply drop](17_ply_drop/) | Shear and peel on both sides of a square ply drop, and the price of dropping plies in blocks | `PlyDrop`, `InterlaminarToughness` |
| 18 | [Cohesive law](18_cohesive_law/) | Traction as two plies open and slide apart, the energy it takes, and sliding after damage in opening | `CohesiveLaw`, `InterlaminarToughness` |

Examples that solve plates, shells and blades (kinematic models against Navier,
through-thickness stresses, progressive damage, blade beam properties and more)
are in [shell-fem](https://github.com/samhughes-fea/shell-fem/tree/main/examples).
The beam-section examples are in
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples).

## Running

From the repository root:

```bash
pip install -e ".[examples]"     # the package plus matplotlib
python examples/run_all.py       # every example, figures into each folder
```

Figures are committed so the READMEs render on GitHub. The same pages, with their
figures, are the [Examples section](https://samhughes-fea.github.io/laminate-constitutive-model/examples/index.html)
of the documentation site.

## Conventions

Every example follows the same pattern, so a new one can be added from the last:

- **Folder.** `NN_slug/` holds `slug.py`, `figures/slug.png` and a `README.md` with
  the sections *The model*, *Walkthrough* and *Reading the figure*. `run_all.py`
  picks it up by its number; add a page for it in `docs/examples/` and a row to the
  tables here and in `docs/examples/index.md`.
- **Public API only.** NumPy, matplotlib through `_shared/plotting.py`, and the
  package's public names. No other suite package and no private names.
- **Reference check.** The script ends with `_shared.checks.reference_check`: one
  number against a closed form or a published value, asserted within a tolerance,
  so a broken example fails CI. The same check is added to `scripts/validation.py`,
  so it appears in the V manual tables with the example named as its test.
- **Handbook data.** Cards come from `create_default_library()` or are built from
  constants in the script; no measured or private data.
