# Changelog

All notable changes to this project are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Changed

- The public API check runs the current shared version: a parameter whose type hint alone changes is listed for the reviewer, and no longer needs the `breaking` label (#176, #178).
- Every public property states its return type, so the API check sees a change of one. 39 had none. No result changes (#177, #179).

### Fixed

- `ElasticProperties3D` always refuses an isotropic Poisson's ratio of exactly 0.5, with the existing "not thermodynamically admissible" `ValueError`. Rounding used to decide, so on some processors the material was accepted and `stiffness_matrix` then raised `LinAlgError: Singular matrix`. Ratios below 0.5 - 5e-13 are accepted as before, and the check no longer depends on how far apart the moduli are (R1.4, D6 MT-001). `ElasticProperties3D.from_ply_constants` now always falls back to `v23 = 0` for `E1 = E2`, `v12 = 0.5` and `G23 = E / 3`, where rounding used to choose; the laminate stiffness is the same either way, and the 3D stiffness is usable (#172, #174).
- `AnisotropicProperties3D.from_compliance` always refuses a singular compliance, such as that of an isotropic material with a Poisson's ratio of 0.5, with a "not thermodynamically admissible" `ValueError`. It used to raise `LinAlgError` or `ValueError`, or return a meaningless material, depending on rounding. A compliance that is positive definite gives the same material as before (D6 MT-002) (#173, #175).
- U3 and example 14 no longer say that `FSDTModel("equilibrium")` gives 5/6 for every solid section or is safe for any stack. They state when it gives 5/6, and that no exact solution checks it for angled plies (D6 LM-002). No result changes (#181, #182).
- A laminate made without a name is labelled by its current stacking sequence after `replace_ply` or `with_plies`, not by the first one (D6 LM-003). `Laminate.is_symmetric` applies its thickness tolerance as a fraction of the ply thickness, as documented; it was 1e-9 m for every ply thinner than 1 m (D6 LM-004). U7 no longer runs two limitations together (D6 LM-005). No stiffness, stress or failure result changes (#186, #187).
- R9 and `TsaiWuCriterion` state that `"hoffman"` can give an open failure surface when Zt and Zc differ from Yt and Yc, and that the strength ratio is then conservative. No result changes (D6 FC-005) (#185, #187).
- `first_ply_failure` with Hashin and a hygrothermal state no longer steps over the first failure when a ply's fibre stress changes sign along the load path. It returned a load factor that was too high, by up to 1.5 times in the cases found. Every other load factor is unchanged (R9 Section 3.10, D6 FC-003) (#183, #188).
- `HashinCriterion("3d")` divides τ13 by S13, as `hashin_exposure` and `ply_exposures` do; it used S12. Its results change only where S13 differs from S12 and τ13 is not zero. The array functions, `hashin_2d` and `first_ply_failure` give the same results as before (R9.9, D6 FC-004) (#184, #189).
- R15 and R13 state the measured accuracy of the coupled onset load (the step between trial lengths adds up to 0.8 %, or 1.3 % for very thin plies, not 0.4 %) and of a point stress inside a ply (D6 LM-008), and `CircularHole.edge_field` says which sign t23 and t13 have in ply axes (D6 LM-009). D6 logs two open faults in `coupled_delamination_onset` with unlike interfaces (LM-006) and `PlyDrop` with a filler (LM-007). No result changes (#192, #193).
- `DampingProperties.transversely_isotropic` and R1 say that the loss stiffness is isotropic in the 2-3 plane only when G23 has the loss factor of E2 (D6 MT-004). D6 logs three open faults: `PaganoPlate` for a load wavelength shorter than the thickness (LM-010) and at the mid-plane of some unequal plies (LM-011), and an indefinite plane-stress loss stiffness that is not refused (MT-003). No result changes (#198, #199).
- `PaganoPlate` is exact to round-off for any load wavelength. When the half-wave of the load is below about half the thickness (a / (m h) < 0.5) it returned wrong values without a warning, and more `sublayers` did not help (R10, D6 LM-010). `nondimensional()` takes the mid-plane shear stresses on the mid-plane, not at the nearest sample, which moves them by up to 2 % for some stacks of unequal plies (D6 LM-011). Other results move by round-off only (#195, #196, #200).
- `ElasticProperties3D.from_ply_constants` and R1 say where the fallback `v23 = 0` starts and how large the 3D stiffness is just before it (D6 MT-006), and `ply_axes_3d` states its tolerance on the length of the directions (D6 MT-007). D6 logs an open fault: `laminate_at_temperature` keeps the first temperature on a second evaluation when the table's name is not its key (MT-005). No result changes (#202, #203).
- `laminate_at_temperature` evaluates a laminate again at a new temperature when the table's name is not its key in `tables`. It kept the first temperature without an error. The replaced card is now named by the key. Properties change only for such a second evaluation (R7 Section 3.5, D6 MT-005) (#201, #204).
- U4 and `create_default_library` say where each value of the default material library comes from and which have no known source (D6 MT-009). No result changes (#205, #206, #207).
- `coupled_delamination_onset` charges each of several unlike interfaces the toughness at its own mode ratio, not at the ratio of their summed energy. The onset load it gave was up to 12 % too high in the laminates tried, which is unsafe. One interface, and the mirror-image pair of a symmetric laminate, give the same result as before (R15 Section 3.2, D6 LM-006) (#190, #194).
- **Results change** for the AS4/3501-6 card of `create_default_library`: E1 is 147 GPa (was 142), G12 7.0 GPa (was 7.2), the density 1580 kg/m³ (was 1600) and the moisture expansion along the fibre 0.01 (was 0). The old card mixed two published sets of values. The modulus of a [0/90] rises by 3 % and its moisture expansion by half; the strengths and the other cards do not change (D6 MT-008) (#205, #208).

## [0.14.0] - 2026-12-26

### Added

- `NULL_STATE`, `generalized_hygrothermal` and `strain_operators_at` are public top-level names: shell-fem takes them, and could reach them only by module path (#168).
- `FreeEdge`: the interlaminar stresses next to a straight free edge of any laminate, under in-plane, bending, twist and hygrothermal loads (R13, V9). `FreeEdgeField` gives the stress at a point, at every ply interface and averaged over a distance, and `delamination` checks onset at each interface with that average; the distance has no default. It matches an independent two-dimensional section model to 0.5 % in tension and cooling and about 1 % in bending and torsion, and the published singular field of a [45/-45]s laminate to 1 %. Decision 0005 puts stress fields at edges, holes and square ply drops in scope. The API snapshot records `FreeEdge`, `FreeEdgeField`, `InterfaceStress` and `EdgeDelamination` (#149, #150).
- `DelaminatedEdge`: the energy release rate of a delamination that runs in from a straight free edge, at one or more interfaces, long or of a given length, split into opening, shear and tearing over a closure length the caller states (R14, V10). The total equals the energy of laminate theory to rounding, and the split matches Raju, Crews and Aminpour (1987) to 1 percentage point in a carbon/epoxy laminate and 0.2 in two isotropic ones. `InterlaminarToughness` and `benzeggagh_kenane` give the mixed-mode toughness, with mode III counted as shear, and `EnergyReleaseRate.index` compares the two. The API snapshot records `DelaminatedEdge`, `DelaminatedEdgeField`, `EnergyReleaseRate`, `InterlaminarToughness` and `benzeggagh_kenane` (#155, #159).
- `coupled_delamination_onset`: the load at which a delamination starts at a sound free edge, and its first length, by Leguillon's coupled criterion (R15, V11): the stress must exceed the strength all along a length whose delamination releases enough energy to pay for its faces. It needs the interlaminar strengths and an `InterlaminarToughness`, and no averaging distance. The API snapshot records `coupled_delamination_onset` and `CoupledOnset` (#158, #163).
- `CohesiveLaw`: the traction between two plies as they open and slide apart, with softening after the strength is reached, damage that never heals, and the tangent for implicit solvers, on arrays of points (R18, V14, example 18). The energy it takes equals the Benzeggagh-Kenane toughness at every fixed mode ratio. Toughness, strengths and stiffness are inputs with no defaults, and the caller stores the damage. When the mode ratio changes during softening, the energy can depart from the weighted mean of the toughnesses; R18 Section 6 gives by how much. Decision 0006 puts the law in scope. The API snapshot gains `CohesiveLaw` and `CohesiveResponse` (#162, #164).
- `CircularHole`: stresses round a circular hole in a symmetric laminate under in-plane load (R16, V12). It gives the exact in-plane resultants of the thin plate, the strain and direction of the hole edge at each angle for the free-edge classes, the interlaminar stresses there and an onset check round the hole. Example 16 shows it. The largest interlaminar shear is within 13 % of the three-dimensional finite elements of Raju and Crews (1982) at a radius of 5 laminate thicknesses; small peel stresses beside the hole are not reliable at that size. The API snapshot records `CircularHole` and `HoleDelamination` (#160, #165).
- `PlyDrop`: stresses on both sides of a straight front where plies stop square, under in-plane, bending, twist and hygrothermal loads (R17, V13). Outer plies end free; any ply may stop when a filler such as resin takes its place. Each side of `PlyDropField` is a `FreeEdgeField`, with its averages and its onset check, and `long_delamination` gives the energy release rate, by mode, of a delamination that runs from the drop into the thick laminate. Example 17 shows both. It matches an independent section mesh to 1.5 %, and Hutchinson and Suo's solution exactly in total and to 0.7 percentage points in the shear share. The API snapshot records `PlyDrop` and `PlyDropField` (#161, #166).
- `DelaminationOnsetCriterion(shear_enhancement=...)`: through-thickness compression raises both interlaminar shear strengths by a measured coefficient times the compression (R9 Section 3.6), for bolted and clamped regions. It is 0 by default, and results without it are unchanged. The strength ratio is solved exactly, and is infinite when the strength rises faster than the shear. With the coefficient fitted to two measured strengths, the three between are predicted within 4 % (V4). The API snapshot records the new argument (#153, #154).

### Changed

- The public names are a list written out in the package's `__init__.py`, not computed from what it imports, and the suite's shared script checks them (guidelines decision G-0031): `tests/golden/public-api.json` records each one in full, and a pull request that removes or changes one needs the `breaking` label. The package's own snapshot script and test are gone. No public name was removed or changed (#168).
- Docs: decision 0006 puts a cohesive law for the interface between plies in scope, as a law at a point, superseding 0003 for that interface only. Delamination fatigue onset and crack growth rate belong in a separate repository, and ply stiffness degradation stays out. `SCOPE.md`, U7 and the D9 roadmap follow (#151, #152).

## [0.13.0] - 2026-12-26

### Added

- `MaximumStrainCriterion`, registered as `"max_strain"`: each strain over its allowable, strength / modulus (R9 Section 3.11), with `max_strain_exposure` and `max_strain_exposure_gradient` for arrays of stress states. `first_ply_failure(..., criterion="max_strain")` takes the elastic constants of each ply, through the new `FailureCriterion.for_material(material)`, which any criterion can override and which returns the criterion itself by default. ε33 is checked only with `through_thickness=True`. Checked against Kaw's worked example (S = 21.66 MPa). Code that registers its own `"max_strain"` now needs `overwrite=True` or another name. Example 10 registers a design strain limit instead. The API snapshot records the new names (#37, #145).
- `max_stress_mode_exposures` and `hashin_mode_exposures`: the exposure of each failure mode for an array of stress states, for a caller that reports fibre and matrix failure separately; `tsai_hill_exposure`: the array form of `TsaiHillCriterion`. `max_stress_exposure` and `hashin_exposure` return what they did. The API snapshot records the three functions (#140, #141).
- `ply_stress_strain` recovers the full in-plane strain of the zig-zag and layerwise theories (R8 Section 3.6): pass the `section` (a `SectionModel` or `GeneralizedSection`) and `grad_a`, the gradients of its enrichment amplitudes. Before, it could only give eps0 + z kappa, which for these theories is 57-69 % off the exact ply stress on Pagano's plates at a/h = 4; it is now within 15 % (RZT) and 4 % (layerwise, 4 layers per ply), and within 4 % and 1 % at a/h = 10 (V6). Missing or mismatched gradients raise `ValueError`. Calls without `section` are unchanged. The API snapshot records the two new optional arguments (#39, #137).
- `interlaminar_stress` and `interlaminar_stress_from_resultants`: transverse shear and through-thickness normal stress of any laminate from 3D equilibrium (R8 Section 3.7), from the in-plane gradients of the generalised strains or of N and M. They return an `InterlaminarStress`, continuous at every interface, whose `with_in_plane` builds the 3D stress vectors that `DelaminationOnsetCriterion` and the exposures take, and whose `integrated_top` shows how far the gradients are from plate equilibrium. From FSDT gradients at a/h = 10 they are within 10 % (shear) and 1 % (sigma_z) of Pagano's solution, and within 0.2 % and 0.01 % at a/h = 100; an angle-ply strip is checked against an exact 3D solution (V6). The API snapshot records the three new names (#38, #143).

### Documentation

- The features of 0.9.0 to 0.12.0 have how-tos, validation checks and worked examples. U3 gains recipes for per-ply profiles and cure shrinkage, layup derivatives, ply damping, the sandwich shear correction and a general 6 x 6 stiffness, and U4 their conventions, defaults and errors. The V manual gains 30 measured checks, with a new page V8 for the layup derivatives. Examples 11 to 15: moisture soaking into one face of a cured laminate, the warp caused by layup tolerances, the damping of a laminate from its plies, a foam-core sandwich plate against Pagano's solution, and a repeating block of plies smeared into one material. The bug log records EX-002, the shared plot style that no example applies (#136, #139).
- V3 and V4: published reference cases for maximum stress and Tsai–Hill (Kaw's 60° lamina), Hashin's matrix modes (the E-glass/LY556 envelope of NASA/TM-2003-212663), Puck (three 3D states of Wirawan et al. 2024) and the curvature of [0n/90n] laminates after cure (Hyer 1981), each with a test. No change to the code (#33, #34, #142).

### Changed

- CI: moves the shared test workflow to guidelines 2df95cc (decision G-0030, samhughes-fea/repository-guidelines#78), which carries the geometry kernel's CI speed-ups: one maths thread per pytest worker, better balanced workers, Python 3.11 before a merge and the other versions nightly, coverage on full runs only. (#135)
- Docs: the roadmap states the pins the consumers hold today, R1 Section 6 says which rotations of the 3 axis are provided, and the README file tree and the module graph list every module (#144, #146).

### Fixed

- The example figures are drawn in the shared plot style, which nothing applied before, and all of them are redrawn; the grid sits behind the bars (D6 EX-002, #138, #148).

### Removed

- **Breaking:** the old import name `composite_laminate_model`, deprecated since 0.2.0. Import from `laminate_constitutive_model`, and the finite elements from `shell_fem` (U6). AGENTS.md drops rule 18, and rule 19 takes its number (#48, #147).

## [0.12.0] - 2026-12-17

### Added

- `transverse_shear_derivatives(laminate, model, fixed_surface)`: the derivatives of a section model's transverse shear matrix with respect to every ply angle (per degree) and thickness (R12 Section 3.6), for `FSDTModel` with a fixed factor or the energy-consistent `"equilibrium"` factor (carried through the factor's neutral axis, bending stiffness and equilibrium shear stress) and for `CLPTModel`'s penalty. They match central differences to 1e-6 on symmetric, offset hybrid and foam-core sandwich stacks. For the layup derivatives of anisotropic-section-model's GBT modes with Mindlin walls. The API snapshot records the new function (#130, #131).

## [0.11.0] - 2026-12-15

### Added

- Material damping (R1 Section 3.10): `DampingProperties` holds a ply's loss factors, one per Voigt component in material axes, and gives the complex compliance (each modulus takes its own loss factor, coupling terms the geometric mean, so reciprocity holds), the complex stiffness and the loss stiffness `C'' = Im C*`, with its plane-stress blocks `Q''` and `Q_s''`. A uniform loss factor gives `C'' = eta C` exactly. `MaterialCard.damping` (optional, default `None` = undamped) carries it, `MaterialCard.loss_stiffness()` returns `C''`, and `TemperatureDependentMaterial` interpolates the loss factors. For section and element damping matrices downstream (anisotropic-section-model A4). The API snapshot records the new class and the optional `damping` field (#126, #127).

## [0.10.0] - 2026-12-12

### Added

- Per-ply through-thickness states (R7 Section 3.6): `ThroughThicknessProfile` gives temperature, moisture and an eigenstrain (a free 6-vector strain in material axes, such as cure shrinkage) in each ply as polynomials in the ply-local ζ ∈ [-1, 1], so a profile is unchanged when a ply thickness changes. `HygrothermalEngine.resultants` integrates it exactly, `generalized_hygrothermal` picks its Gauss order from the profile degree, and `solve_strains`, `ply_stress_strain` and `first_ply_failure` take it as they take a `HygrothermalState` (the non-mechanical part held unscaled). Both satisfy the new `ThroughThicknessState` protocol. `HygrothermalState` results are bit-for-bit unchanged. The API snapshot records the wider `state` type (`ThroughThicknessState`) of those functions and the optional `laminate` argument of `HygrothermalState.temperature_at` and `moisture_at` (#115, #119).
- `AnisotropicProperties3D`: a ply's elastic law from any symmetric positive-definite 6 x 6 stiffness, with `Q` and `Q_s` from the plane-stress blocks of its compliance (R1.23, R1.24), and the `ElasticMaterial3D` protocol that it and `ElasticProperties3D` satisfy; `MaterialCard.elastic` is typed against the protocol and checked against it. `is_monoclinic_z` and `is_orthotropic` test a stiffness. `Ply` refuses a stiffness not monoclinic about z, and `PaganoPlate` and `NavierPlate` one not orthotropic. A temperature table with a general law interpolates C. The API snapshot records the wider `MaterialCard.elastic` type; `ElasticProperties3D` works as before (#113, #118).
- Full expansion tensor: `HygrothermalProperties` takes 6-component thermal and moisture expansion in material axes, with the shear terms `alpha23`, `alpha13`, `alpha12`, `beta23`, `beta13` and `beta12` (default 0), and `HygrothermalProperties.from_vectors(alpha, beta)` builds it from two 6-vectors, so monoclinic and general materials can be described. The three-coefficient form is unchanged, and with zero shear terms every result is the same bit for bit. A `Ply` refuses non-zero 23 and 13 terms (`is_monoclinic_about_z`), so on the laminate path only `alpha12` and `beta12` are new and the free transverse shear strain stays zero (R7). The API snapshot records the new optional fields and members (#114, #117).
- Layup derivatives (L4 of the generalised section-model plan): `rotate_stiffness_3d_derivative` (any 6×6 C), `transform_reduced_stiffness_derivative`, `transform_shear_stiffness_derivative`, `rotate_strain_3d_derivative` (all six components), the Bond-matrix derivatives, `interface_derivatives`, `abd_derivatives` and `free_resultant_derivatives`, with respect to every ply angle (per degree) and thickness. A thickness derivative holds the mid-plane and `Laminate.offset` by default, or the bottom or top face (`FIXED_SURFACES`). Every derivative matches a central difference to 1e-6 and dQ̄/dθ matches the invariant closed form (R12) (#116, #120).

### Documentation

- plybook named as a consumer: AGENTS.md rules 17 and 19, SCOPE.md, RELEASING.md, D4 and the import-boundary test list it, and D1 states what each consumer takes from this package and the hand-off contract (anisotropic-section-model builds the `ThroughThicknessProfile`; plybook supplies only the layup and the cards) (#121, #123).

## [0.9.0] - 2026-12-10

### Added

- `equilibrium_shear_correction` and `FSDTModel(shear_correction="equilibrium")`: the energy-consistent transverse shear stiffness of any stack from cylindrical bending (R4.13, Whitney 1973). A homogeneous section gives 5/6 again; a sandwich gives the core's `G_c d^2 / t_c`, where 5/6 lets the stiff faces overstate it several times. The API snapshot records the wider `shear_correction` type (`float | str`); `float` values work as before (#109, #110).

### Deprecated

- `apply_operating_temperature` warns with a `DeprecationWarning` and will be removed in a later minor release. It works on shell-fem's mesh and load case, and shell-fem now has its own (`shell_fem.apply_operating_temperature`, built on `laminate_at_temperature`) (#45, #105).

### Documentation

- Bug log (D6): FC-002, the Puck gradient at a fracture-plane tie, recorded as not a defect, and EX-001, example 08's figure changing on every run, recorded as fixed (#83, #103, #107).
- Example 07: a temperature table for IM7/8552 and the first-ply failure load of a quasi-isotropic laminate from 20 to 120 °C, with the cure residual stress and 1 % moisture; at room temperature the table gives back the base card (#86, #106).
- Example follow-ups: 08 prints its timing instead of drawing it, so its committed figure is the same on every run; 04 rotates stress and strain by hand with `stress_transformation` and `reuter_matrix`; 05 pulls the unsymmetric cross-ply and reads its coupling from `laminate_compliance`; 09 manages library cards and defines a `MaterialRepository` of its own (#103, #104).
- Example 10: a maximum strain criterion and a from-scratch CLPT registered with `register_criterion` and `register_section_model` and used by name, checked against a hand calculation and the built-in CLPT (#85, #98).
- Example 09: a material card built from ply constants and registered in a library, with its 3D stiffness turned about the ply normal and onto an inclined wall (#84, #97).
- Example 08: every criterion on 40 000 stress states in one `ply_exposures` call, array against object timing, and a finite-difference check of the exposure gradients, with the mode-gap caveat at kinks (#83, #96).
- Example 01 adds the Puck criterion to both envelope planes (#82, #95).
- Example 02 reads the constants with `membrane_constants` instead of inverting A by hand, and adds Q̄ against ply angle from the stiffness invariants and the flexural modulus of each stack (#81, #94).
- Example 06: first-ply failure envelopes of a quasi-isotropic laminate in the Nx–Ny and Nx–Nxy planes for five criteria (#80, #93).
- Example 05: thermal warping of a cooled [0_4/90_4] laminate, the flat symmetric stack and the moisture uptake that cancels the warp (#49, #92).
- Example 04: strain, stress and material-axis stress in every ply of a quasi-isotropic laminate under tension and bending (#49, #91).

## [0.8.0] - 2026-12-09

### Added

- Material cards without published strengths. `MaterialCard.strength` may be `None` when the
  source publishes none, as many blade definitions do (windIO files often give stiffness and
  density only, or leave strengths at zero). Stiffness, mass and stress analysis are
  unchanged; `MaterialCard.require_strength()` and `first_ply_failure` raise naming the card,
  and `has_strength` tells the two apart. No strength is filled in. A temperature table takes
  cards that all have strengths or all lack them. The API snapshot records the widened
  annotation (a compatible change) (#99, #100).

### Changed

- The `slow`, `private_data` and `external` test markers of the shared testing standard are registered, with `--strict-markers`. `SCOPE.md` states the repository type. (#61)

### Fixed

- `HashinCriterion.evaluate` returned `strength_ratio = inf` under transverse compression below Yc, where the matrix-compression index is negative but the load factor is finite; `first_ply_failure` with Hashin missed such plies (FC-001, #87, #88).

### Documentation

- Example 03: CLPT, FSDT, RZT and layerwise against Pagano's exact solution of a thick [0/90/90/0] plate, with delamination onset at the 0/90 interfaces (#49, #90).
- An Examples section on the documentation site, linked from the home page and the U manual, includes every example README with its figure. Each example now ends with a reference check (`examples/_shared/checks.py`) that is also a V-manual row: 01 in V4, 02 in V1 (#79, #89).
- LM-001 closed as not a defect: `PaganoPlate` matches Loredo's independent exact solution to five digits at a/h = 2 to 100 (new test and V6 row), so the 0.8–0.9 % gap to the tabulated four-layer deflections lies in those values, not the code (#29, #77).

## [0.7.0] - 2026-12-09

### Added

- `MaterialStrength(strength, tsai_wu_interaction, puck)`: a material's strengths with its own Tsai-Wu interaction and Puck parameters. Every exposure function and gradient takes it in place of a `StrengthProperties3D`; a keyword that conflicts with it raises `ValueError` (#73).
- `ElasticProperties3D.from_ply_constants(E1, E2, v12, G12, G13, G23)`: 3D constants for a ply known by its in-plane and transverse shear constants (R1.22), with `G13` free of `G12` (#73).
- General 3D rotations (R1.19 to R1.21): `ply_axes_3d` (material axes of a ply in the plane of two directions), `bond_matrix_3d` (the stress transformation of any rotation) and `rotate_stiffness_to_axes` (`T C T^T`), for turning a ply into the axes of a beam section (#73).
- A public-API snapshot: `tests/golden/api.json` holds every public name and signature, `tests/test_api_snapshot.py` fails when one is removed or changed without a deprecation, and `python scripts/snapshots.py --update` rewrites it after a deliberate change (#67).
- A typing table in D3 (which module is at which mypy level, and what is next). The eight modules that already pass level 3 are now checked at level 3, so they cannot slip back (#67).

### Documentation

- `ARCHITECTURE.md` at the root holds the architecture, as the guidelines' architecture standard asks; D1 includes it, so the modules, their layers and the rules have one source (#66).

### Changed

- Shared workflows re-pinned to guidelines 795bd94: the bug-log check also takes a bug log split into a folder of area pages (#71).
- Shared standard re-pinned: AGENTS rule 14 (log a bug when you find it) and the `conventional / bug-log` check; this repository's own rules now number from 15 (#64).

## [0.6.0] - 2026-12-05

### Added

- The through-thickness theories as one hierarchy for shell elements (#46): each
  model states its place and kinematics in a `kinematics` attribute
  (`TheoryKinematics`), `SectionModel.dofs_per_node` gives the fields per node, and
  `create_section_model`, `available_section_models` and `register_section_model`
  create a theory by name and list them in hierarchy order. R11 derives the
  hierarchy and documents the `SectionModel` contract; U3 shows how to choose a
  theory and use it in an element. Decision record 0004: no higher-order
  equivalent-single-layer theory, such as Reddy's third-order, for now. (#51)
- Laminate analysis: `laminate_compliance` (abd = ABD⁻¹), `membrane_constants` and
  `bending_constants` (Ex, Ey, Gxy, νxy, νyx and Lekhnitskii's coupling
  coefficients, as `EngineeringConstants`), `solve_strains` from (N, M) and a
  hygrothermal state to (ε⁰, κ), and `first_ply_failure`, which returns the
  load factor, margin, critical ply, position, criterion and mode under any
  registered criterion, with the hygrothermal part held fixed while the loads are
  scaled. R3 and R9 derive them; V1 and V4 check them against closed forms and
  Kaw's thermally loaded [0/90/0] first-ply failure. U2 now uses them, and its
  exposures are those of the textbook Tsai–Wu default. (#53)
- `NavierPlate`: the Navier solution of a simply supported cross-ply plate under any
  section model, from its generalised section, with in-plane stress including the
  enrichment strains and transverse shear recovered from equilibrium (R10 Section
  3.6). V7 measures CLPT, FSDT, RZT and layerwise against Pagano's exact solution
  for $[0/90/90/0]$ and $[0/90/0]$ at a/h = 4 to 100, with an error envelope per
  theory, and checks the solver against the CLPT closed form and the published FSDT
  values of Reddy and Chao (1981). (#52)

### Changed

- **README badges.** The README carries the standard badge set: tests, CodeQL, docs, docs audit, release, Python, licence and Ruff. The Python and licence badges read `pyproject.toml` and `LICENSE`, so they cannot drift. (#54)
- **Link check no longer hangs.** It skips links to the maintainer's other GitHub repositories, which GitHub rate-limits until the job is cancelled; those files are checked where they live. (#54)
- Tests run on the shared test workflow: lint and type check, the test suite (a pull request runs the tests not marked slow on the oldest and newest Python; `main`, the nightly run and the `full-ci` label run everything), the wheel alone and the examples, with one required check, `tests / result`. `requirements/lint.txt` pins NumPy so mypy reads real array types (#59).
- Labels follow the shared standard's single source: the `area:` labels come from this repository's scopes in the guidelines' `repos.yml`, so `.github/labels.yml` is removed; `label-sync` also runs weekly and deletes labels made by hand; the PR check asks for exactly one type label; the gap form sets `consumer-gap` (#57).

### Documentation

- `SCOPE.md` opens with the repository's type (tool) and its layer in the suite, as the guidelines' repository-types standard asks (#62).
- `SCOPE.md`: the package holds the material card and library types and a small handbook library for examples; measured, fitted and published cards of record stay in their databases and are passed in by the caller (#60).

## [0.5.0] - 2026-12-04

### Documentation

- D manual: D1 architecture, D2 workflow, D3 testing and CI, D4 releases and
  consumers, D6 bug log (LM-001, the open Pagano deflection gap, and PK-001), D7
  feature log and D9 roadmap. Decision records 0002 and 0003 put fatigue and
  progressive damage out of scope, and `SCOPE.md` lists them. The #24 and #26 entries
  move from 0.4.0 to Unreleased, since both merged after the `v0.4.0` tag. (#30)
- V manual: V1 ply and laminate closed forms, V2 through-thickness theories, V3
  hygrothermal resultants and temperature tables, V4 failure criteria, V5 array
  exposures and gradients, and V6 Pagano's plate and ply recovery, with 49 checks
  whose errors `scripts/validation.py` measures and writes into the pages. The
  docs workflow reruns it before every build and fails if an error exceeds its
  tolerance. New tests check Pagano's solution against the published exact values
  of a four-layer plate and the bending resultants rebuilt from recovered ply
  stresses. Each R page links to the V page that checks it. (#28)
- R manual, third part: R7 hygrothermal strains and resultants and
  temperature-dependent properties, R8 ply stress and strain recovery, R9 failure
  criteria, strength ratio, exposure and exposure gradients, and R10 Pagano's exact
  solution with its thin-plate limit. New tests check the hygrothermal offset and
  free-ply cases, the temperature tables, the Pagano face tractions, interface
  continuity and CLPT limit, and delamination onset. (#27)
- R manual, second part: R4 generalised section matrices and first-order shear
  deformation (with the derivation of k = 5/6), R5 refined zig-zag theory and R6
  layerwise theory and its condensation, which is shown to equal condensed RZT. Two
  new tests check the generalised section's classical blocks and the shear
  correction energy. (#24)

### Added

- **Hashin and Puck exposure gradients**: `hashin_exposure_gradient` (closed form per
  mode, matrix compression by implicit differentiation) and `puck_exposure_gradient`
  (the envelope theorem at the fracture angle, refined by Newton steps from the 1-degree
  search so the gradient matches central differences to about 1e-8 instead of 2e-4).
  `GRADIENT_CRITERIA` now holds all four criteria; `ply_exposure_gradients` takes
  `puck=` and returns `hashin_mode_gap` and `puck_mode_gap`, the relative distance to
  the nearest mode, sign or (Puck) action-plane switch, plus `puck_angle`. (#25)

### Changed

- **Tsai–Wu default (golden change).** `TsaiWuCriterion`, `tsai_wu_exposure`,
  `ply_exposures` and the exposure gradients now default to the textbook interaction
  `"tsai-wu"`, F12 = −½ √(F11 F22), instead of `"hoffman"`, so that "Tsai–Wu" means
  the same in every repository of the suite (decision 0001). Results change wherever
  two normal stresses act together; pass `interaction="hoffman"` for the old ones.
  Example 01's σ1–σ2 envelope is regenerated. (#26)
- The Tsai-Wu strength tensors live in a private module shared by `TsaiWuCriterion`
  and the exposures, which removes the import cycle between
  `laminate_failure_criteria` and `laminate_ply_exposure` reported by CodeQL. No
  change in behaviour. (#25)

## [0.4.0] - 2026-12-03

The `v0.3.0` tag (2026-11-05) was made while `__version__` still said 0.2.0 and has no
section of its own; it contained Puck's criterion and the array exposures, listed under
**Added** below. Everything else here is new since `v0.3.0`.

### Documentation

- A documentation site on GitHub Pages, <https://samhughes-fea.github.io/laminate-constitutive-model/>,
  built with Sphinx from `docs/` and the docstrings and organised as the shared
  standard's four manuals. This adds the U manual (installation, tutorial, how-to
  guides, conventions, defaults and errors, API reference, stability, limitations),
  the index pages of R, V and D, the D8 tracker written from GitHub Issues
  (`scripts/tracker.py`), `docs.yml` (build with warnings as errors, docstring
  coverage, link check, deploy from `main`), a `docs` extra, `CITATION.cff` and
  `src/laminate_constitutive_model/README.md`. The README's conventions moved to U4. (#18)
- NumPy docstrings, with parameters, returns, errors and units, for every public
  name, and examples that run as doctests. The docs build checks every
  cross-reference (nitpicky), `docs.yml` runs the doctests, and docstring coverage
  must stay at 100 %. (#19)
- R manual, first part: R0 notation and bibliography, R1 orthotropic materials in
  3D (compliance, admissibility, rotations, plane stress), R2 ply stiffness (Q̄ with
  the Reuter matrix and the stiffness invariants) and R3 classical laminate theory
  (the ABD matrix, offsets, the CLPT shear penalty and parabolic shear stress), with
  `docs/references.bib`. A new test checks the offset parallel-axis rule of R3. (#22)

### Changed

- Follows the shared development standard 0.2.1, which lives only in the
  development guidelines: the copy in `docs/conventions/standard/`,
  `.github/repo.yml` and `.github/labels.base.yml` are gone, and `pr-title`,
  `label-sync`, `codeql` and `release` call the shared workflows. Typing levels and
  next steps move from `docs/conventions/TYPING.md` to `[tool.mypy]` in
  `pyproject.toml`. (#16)
- CI typechecks the package with a pinned mypy (2.4.1, in the `lint` job), at level 2:
  function bodies are checked even where unannotated. `StrengthProperties3D`'s optional
  strengths (`Zt`, `Zc`, `S13`, `S23`) are now typed `float`, since `__post_init__` always
  fills them; passing `None` still works. Levels and next steps:
  `docs/conventions/TYPING.md`. (#15)

- Follows the shared development standard 0.1.1: the bug form asks for the system
  libraries the package loads (GEOS) and where they came from. (#13)
- `__version__` is 0.4.0, the next release. The `v0.3.0` tag was made while the
  code still said 0.2.0. (#13)
- CI lints with a pinned ruff (`requirements/lint.txt`, syntax errors and pyflakes);
  four unused imports removed. (#13)
- Follows the shared development standard 0.1.0: synced issue forms, PR template,
  labels, `pr-title`, `label-sync`, `codeql` and `release` workflows, and the standard
  in `docs/conventions/standard/`. Releases are now tagged by `release.yml` when a
  `chore(release): prepare X.Y.Z` PR merges. The PR build and wheel smoke test moved
  from `release.yml` to the `core-install` job in `tests.yml`. Added `AGENTS.md`,
  `SCOPE.md`, `CONTRIBUTING.md` and `.github/labels.yml`. (#11)

### Added

- **Exposure stress gradients** `d f / d stress` for Tsai-Wu and maximum stress:
  `tsai_wu_exposure_gradient` (closed form, by implicit differentiation of
  `a R² + b R = 1`), `max_stress_exposure_gradient` (the governing ratio's slope) and
  `ply_exposure_gradients`, which also gives `max_stress_mode_gap`, the relative gap to
  the runner-up component, to flag a switch. Vectorised over `(..., 6)` like the
  exposures and checked against central differences and Euler's identity
  `gradient · σ = exposure`. `EXPOSURE_CRITERIA` and `GRADIENT_CRITERIA` are now
  exported from the package. (#21)

- **`ply_stress_strain(laminate, eps0, kappa)`** returns in-plane ply stress and strain
  from mid-plane strain and curvature (`eps(z) = eps0 + z kappa`), including material-axis
  components and an optional hygrothermal state. Consumers no longer assemble
  `Qbar @ (eps0 + z kappa)` by hand.

- **Puck's criterion** (`PuckCriterion`, registered as `"puck"`, with `PuckParameters`):
  fibre failure plus inter-fibre failure on the most stressed action plane, from Puck
  and Schuermann (2002) and VDI 2014.
- **Array exposures** (`laminate_ply_exposure`): `max_stress_exposure`,
  `tsai_wu_exposure`, `hashin_exposure`, `puck_exposure` and `ply_exposures` evaluate
  whole arrays of ply stresses `(..., 6)` and return exposures (`1 / strength_ratio`,
  linear in the load) with their modes. They reproduce 1d-fem's `ply_failure` to 1e-12,
  so 1d-fem and anisotropic-section-model can use them in place of their own copy.

## [0.2.0] - 2026-11-05

### Changed

- **Split.** The repository is now laminate-constitutive-model, holding only the ply
  and laminate behaviour (materials, plies, laminates and ABD, the kinematic
  theories' section stiffness, hygrothermal resultants, failure criteria and
  Pagano's solution). It depends on NumPy alone. The package is
  `laminate_constitutive_model`; `composite_laminate_model` still imports, with a
  `DeprecationWarning`, and re-exports it and its modules until the next minor
  release.
- The finite elements, solver, stress recovery, layups, progressive damage,
  meshing, kernels, blade models and their tests and examples moved, with their
  history, to [shell-fem](https://github.com/samhughes-fea/shell-fem). Examples 05
  and 13 stay here as 01 (failure envelopes) and 02 (stiffness polars).

### Removed

- The dependency on implicit-geometry-kernel, the `sparse` and `gmsh` extras and
  the `laminate-benchmarks` command (now shell-fem's).

### Changed

- The package is now `composite_laminate_model`, split out of a private predecessor repository
  with its history. The implicit geometry is its own package,
  [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
  (formerly `blade_geometry_model`), and thin-walled beam-section theory is
  [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model),
  together with former examples 27 to 32. `Airfoil`, `Station`, `SkinRegion` and
  `ShearWeb` are still importable from `composite_laminate_model`.

### Removed

- The `laminate_modelling_package` compatibility shim.

### Added

- `implicit_geometry_kernel` now holds a fork, with history, of a private structural-model repository's
  implicit section geometry: `section_geometry` (signed-distance solids with CSG,
  40 structural layouts, wall midlines and cell-wall loops) with `section_contract`,
  `coordinate_frames`, `area_2d` and `shoelace_integration`, and their 785 tests.
  `src/implicit_geometry_kernel/FORK.md` records the fork point and the files that stayed
  in that repository.
- `BladeGeometry` lofts one of those layouts between `Station`s (chord, twist, pitch
  axis, offset and airfoil interpolated linearly) and `section_at(z)` returns a
  `SectionCut`: wall midlines with thickness and region labels, cell loops and any
  dropped webs, in the `BladeBuilder` blade frame. Wall thicknesses may vary along the
  span, webs sit at chord fractions or at fixed distances from the leading edge, and
  walls thinner than the geometry's manufacturing floors are built exactly.
- `ThinWalledSection.from_geometry(cut, laminates)` builds a section from a cut, with
  laminates bound by label, region or kind and spar caps merged into the skin they are
  bonded to. On the example 20 section it matches `from_blade_mesh` to within 1% in EA,
  EI and GJ.
- `BladeBuilder.from_geometry(geometry, n_span, element, element_size, wall_elements)`
  meshes a `BladeGeometry` as shells on its walls' mid-surfaces, with spar caps merged
  into their skins and element sets named after the geometry's labels. It meshes any
  of the 40 layouts, and on the example 20 section it matches the region-based
  `BladeBuilder` model to within 1% in EA, EI and GJ.
- `SectionCut.mid_surface()`: the wall graph that `from_geometry` and the mesher share.
- Example 32: a blade from its implicit geometry.

### Fixed

- `BladeGeometry.section_at` now builds the section at the station's twist, so
  flapwise (`-F`) webs stay normal to the rotor plane on a twisted blade instead of
  turning with the chord like chord-normal (`-CN`) webs.
- Caps reaching less than their own thickness past a web onto the next skin, and bare
  skin slivers that short at a cap's end, are no longer separate walls. Whether they
  showed up depended on the sampling, so the section's walls changed along the span.

### Changed

- Python 3.11 or newer is required (the forked geometry needs it; 3.9 and 3.10 are
  past end of life). Shapely and Numba are now dependencies.
- pytest imports test modules by path (`--import-mode=importlib`) and also collects
  the geometry's tests under `src/implicit_geometry_kernel`.
- The code is split into three packages, each depending only on the ones before it:
  `implicit_geometry_kernel` (`Airfoil`, `Station`, `SkinRegion`, `ShearWeb`),
  `composite_laminate_model` (laminate mechanics, shell and solid FE, solver,
  kernels, `BladeBuilder`, `beam_section_properties`) and
  `anisotropic_section_model` (`ThinWalledSection`, `RestrainedTorsionBeam`,
  `GeneralizedBeam`, `TimoshenkoBeam`). The section modules drop their `laminate_`
  prefix (`laminate_gbt` is now `anisotropic_section_model.gbt`, and so on).
- `laminate_modelling_package` still imports and re-exports the same public names,
  and its old submodules are aliases of the new ones. It will be removed after the
  first release.
- `tests/test_package_split.py` checks every import against those boundaries.

## [0.1.0] - not yet released

First release of the predecessor repository (import name `laminate_modelling_package`).

### Added

- 3D orthotropic materials, plies and laminates, temperature-dependent properties
  and a material library.
- CLPT, FSDT, refined zig-zag and layerwise kinematics behind one generalised
  section formulation.
- Tri3, Quad4, Quad8, curved Quad8 (default) and Tri6 shells; layered Hex8 and
  Hex20 solids with shell-to-solid coupling; RBE2 and RBE3 links.
- Blade section builder (airfoils, skin regions, spar caps, shear webs, twist,
  taper), mould-line or mid-surface skins, ply books with ply drops, and beam
  section properties extracted from the shell model.
- Pressure fields, line, body and hygrothermal loads; load cases solved with one
  factorisation and load combinations.
- Through-thickness stress recovery, including interlaminar stresses from 3D
  equilibrium; Pagano's exact 3D solution as a benchmark.
- Maximum stress, Tsai-Hill, Tsai-Wu and Hashin failure criteria, a delamination
  onset check, and ply-by-ply stiffness knockdown for progressive damage.
- Native NumPy/SciPy, CalculiX and Nastran solver kernels, a benchmark runner
  (`laminate-benchmarks`), Gmsh meshing, model checks and ParaView export.
- Twenty-six worked examples, each checked against a reference.

### Packaging

- MIT licence, `pyproject.toml` packaging (setuptools), version taken from
  `laminate_modelling_package.__version__`.
- The benchmark runner moved into the package
  (`laminate_modelling_package.run_solver_benchmarks`).
- A release workflow that builds and checks the sdist and wheel; publishing to
  PyPI is manual and off by default (see `RELEASING.md`).
