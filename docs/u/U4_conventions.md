# U4 · Conventions, defaults and errors

## Conventions

| Item | Convention |
|---|---|
| Units | Any consistent set. The default material library is SI: Pa, m, kg/m³, 1/K. |
| Material axes | 1 = fibre, 2 = in-plane transverse, 3 = thickness. |
| 3D Voigt order | [11, 22, 33, 23, 13, 12], with engineering shear strains. |
| Plane order | [11, 22, 12] in material axes, [x, y, xy] in global axes. |
| Shear vectors | [γyz, γxz] in global axes and [γ23, γ13] in material axes, so Q_s = diag(G23, G13). |
| Ply angle | Degrees, counter-clockwise about the laminate normal, from the global x axis to the fibre. In shell-fem, x is the element's `material_axis` projected onto the element plane. |
| Stacking | Plies are listed bottom to top. |
| Thickness coordinate | z is measured from the reference surface, which is the mid-plane unless the laminate has an `offset`. |
| Face stresses | [σz, τyz, τxz], stress components on both faces: a pressure p on the top is σz = −p. |
| Ply coordinate | ζ from −1 at the bottom of a ply to +1 at its top, for a `ThroughThicknessProfile`. |
| Layup derivatives | Per degree of ply angle and per unit thickness, first axis the ply; the mid-plane stays fixed under a thickness change unless `fixed_surface` says otherwise. |
| Loss factors | One per modulus in material axes, in 3D Voigt order; `None` on a card means undamped. |
| Resultants | N in force per unit width, M in moment per unit width; ABD relates [N; M] to [ε⁰; κ]. |
| Strengths | Positive magnitudes, compressive ones included. |
| Edge axes | t along the edge at `edge_angle` from x, n = z × t into the laminate; stresses [tt, nn, zz, nz, tz, tn]. |
| Exposure | 1 / strength ratio: linear in the load, 1 at failure. Margin = 1 / exposure − 1. |
| Exposure gradient | d exposure / d stress, shape `(..., 6)`, in 1/Pa, Voigt order `[s1, s2, s3, t23, t13, t12]` in material axes; zero for a zero state. |

## The default material library

`create_default_library()` returns typical published values for examples and
verification. Use certified allowables for design.

| Name | Type | E1 (GPa) | E2 (GPa) | G12 (GPa) | Xt / Xc (MPa) | Source |
|---|---|---|---|---|---|---|
| `T300/5208` | carbon/epoxy | 181 | 10.3 | 7.17 | 1500 / 1500 | Tsai and Hahn |
| `AS4/3501-6` | carbon/epoxy | 147 | 10.3 | 7.0 | 2280 / 1725 | Balashov et al. |
| `IM7/8552` | carbon/epoxy | 171.4 | 9.08 | 5.29 | 2326 / 1200 | Camanho et al. |
| `E-glass/epoxy` | glass/epoxy | 38.6 | 8.27 | 4.14 | 1062 / 610 | Tsai and Hahn |
| `Al-6061-T6` | isotropic aluminium | 68.9 | 68.9 | 25.9 | 276 / 276 (yield) | Aluminum Association |

Where the values come from, as far as a public copy or reprint shows:

- **T300/5208 and E-glass/epoxy**: the moduli, ν12, the five in-plane strengths, the
  expansion coefficients and the densities are those of {cite:t}`tsai1980`, as reprinted by {cite:t}`kaw2006`.
- **AS4/3501-6**: the moduli, ν12, the five in-plane strengths and the density are those listed by
  {cite:t}`balashov2023`, who name no source for them. The moisture expansion, 0.01 along the fibre and 0.2 across
  it, is that of {cite:t}`daniel1994`, as quoted by {cite:t}`halawa2019`. The card changed after 0.14.0
  ([MT-008](../d/D6_bug_log.md#mt-008)).
- **IM7/8552**: the moduli, ν12 and the five in-plane strengths are the measured values of
  {cite:t}`camanho2007`, rounded. The thermal expansion (−0.1 and 31 × 10⁻⁶ /K) and the density are those used by
  {cite:t}`stacey2019`; Camanho et al. measured −5.5 and 25.8 × 10⁻⁶ /K.
- **Al-6061-T6**: the Aluminum Association's typical values. The shear strength is the yield stress over √3,
  159 MPa, not a measured one.

No public source was found for these, so treat them as assumed: ν23 of the composite cards, except 0.5 for
IM7/8552, and with it G23 = E2 / (2 (1 + ν23)); S23 of all four; the thermal expansion of AS4/3501-6; and the
moisture expansion of IM7/8552. G23 enters the transverse shear stiffness, and S23 the failure criteria that use
the interlaminar stresses.

## Defaults

| Where | Parameter | Default | Meaning |
|---|---|---|---|
| `Ply` | `angle` | 0.0 | degrees |
| `Laminate`, `Laminate.from_angles` | `offset` | 0.0 | reference surface at the mid-plane |
| `CLPTModel` | `penalty` | 1000 | shear penalty factor on Σ Q̄_s h |
| `FSDTModel` | `shear_correction` | 5/6 | a number in (0, 1], or `"equilibrium"` for the energy-consistent factor of the stack |
| `MaterialCard` | `damping` | `None` | undamped |
| `DampingProperties` | every loss factor | 0.0 | no loss in that component |
| `abd_derivatives`, `free_resultant_derivatives`, `transverse_shear_derivatives` | `fixed_surface` | `"mid-plane"` | the surface a thickness change leaves in place |
| `RefinedZigZagModel` | `condensed` | False | zig-zag amplitudes kept as extra DOFs |
| `LayerwiseModel` | `condensed`, `sublayers` | False, 1 | interface DOFs kept; one sub-layer per ply |
| `ply_stress_strain` | `positions` | `("bottom", "mid", "top")` | where in each ply |
| `ply_stress_strain` | `section`, `grad_a` | None | no enrichment strains: ε(z) = ε⁰ + zκ |
| `interlaminar_stress`, `interlaminar_stress_from_resultants` | `bottom`, `top` | 0, None | a free bottom face; no correction at the top |
| the same | second gradients | None | `sigma_z` is not recovered |
| the same | `points_per_ply` | 3 | bottom, middle and top, the rows of `ply_stress_strain` |
| `TsaiWuCriterion`, `tsai_wu_exposure`, `ply_exposures`, the exposure gradients | `interaction` | `"tsai-wu"` | F12 = −½ √(F11 F22), the textbook form; `"hoffman"` gives F12 = −1/(2 Xt Xc) ([decision 0001](../decisions/0001-tsai-wu-default.md)) |
| `MaximumStrainCriterion`, `max_strain_exposure` and its gradient | `through_thickness` | False | ε33 is not checked, as in the usual lamina criterion (R9 Section 3.11) |
| `HashinCriterion` | `variant` | `"3d"` | `"2d"` for the plane-stress form |
| `DelaminationOnsetCriterion` | `compression_factor` | 0.0 | through-thickness compression does not help |
| `DelaminationOnsetCriterion` | `shear_enhancement` | 0.0 | the rise in shear strength under compression must be measured |
| `PuckParameters` | `p_TL_t`, `p_TL_c`, `p_TT` | 0.30, 0.25, 0.25 | inclination parameters (glass/epoxy values; carbon/epoxy is about 0.35, 0.30, 0.25 to 0.30) |
| `TemperatureDependentMaterial` | `extrapolate` | False | raise outside the table |
| `FreeEdge` | `edge_angle`, `elements_per_ply` | 0.0, 4 | edge along x with the laminate at y > 0; elements through each ply |
| `DelaminatedEdge` | `edge_angle`, `length`, `elements_per_ply` | 0.0, None, 4 | as `FreeEdge`; a delamination long against the laminate thickness |
| `coupled_delamination_onset` | `average`, `elements_per_ply` | False, 4 | the stress at every point of the length, not its average |
| `CircularHole` | `elements_per_ply`; `angles` of `delamination` | 4; every 5° over half the hole | elements through each ply; positions checked |
| `PlyDrop` | `front_angle`, `filler`, `elements_per_ply` | 0.0, None, 4 | front along x with the thick laminate at y > 0; free ends |
| `CohesiveLaw.evaluate` | `damage` | 0.0 | a sound interface; the law itself has no defaults |
| `PaganoPlate` | `q0`, `m`, `n`, `sublayers` | 1.0, 1, 1, 8 | load amplitude, half-waves, transfer-matrix sub-layers |
| failure results | `FAILURE_TOLERANCE` | 1e-9 | an index within this of 1 counts as failure |

## Errors

Every error is raised when an object is built or a function is called, never later.

| Error | Raised by | When |
|---|---|---|
| `ValueError` | `ElasticProperties3D` | a modulus is not positive and finite, a Poisson ratio is not finite, or the compliance matrix is not positive definite (an isotropic Poisson ratio of 0.5 included) |
| `ValueError` | `AnisotropicProperties3D` | the stiffness is not 6 × 6, finite, symmetric and positive definite |
| `ValueError` | `DampingProperties` | a loss factor is negative or not finite; `from_vector` without six values; loss factors that give an indefinite loss stiffness (raised by `loss_stiffness`) |
| `ValueError` | `StrengthProperties3D` | a strength is not positive and finite |
| `ValueError` | `MaterialCard` | the name is empty or the density is negative |
| `DuplicateMaterialError` (a `ValueError`) | `MaterialLibrary.register` | the name is taken and `overwrite` is False |
| `MaterialNotFoundError` (a `KeyError`) | `MaterialLibrary.get`, `remove` | no card has that name |
| `TypeError`, `ValueError` | `Ply` | the material is not a `MaterialCard`, or the thickness is not positive |
| `ValueError` | `Ply` | a stiffness that is not monoclinic about the laminate normal, or a free expansion with 23 or 13 shear terms |
| `TypeError`, `ValueError` | `Laminate` | no plies, a ply that is not a `Ply`, or a non-finite offset |
| `ValueError` | `Laminate.ply_index_at` | z is outside the laminate, or `side` is not `"above"` or `"below"` |
| `ValueError` | `ply_stress_strain` | a position other than bottom, mid or top; `grad_a` missing, of the wrong shape or without a `section`; a section built for other ply interfaces |
| `ValueError` | `interlaminar_stress`, `interlaminar_stress_from_resultants` | a gradient of the wrong shape or not finite; only some of the three second gradients; `points_per_ply` below 2; a section built for other ply interfaces |
| `ValueError` | `InterlaminarStress.with_in_plane` | σz was not recovered, or the in-plane stress has other samples |
| `ValueError` | the model constructors | `penalty` ≤ 0, `shear_correction` neither in (0, 1] nor `"equilibrium"`, or `sublayers` < 1 |
| `ValueError` | `HygrothermalProperties` | a coefficient is not finite |
| `TypeError`, `ValueError` | `PlyProfile`, `ThroughThicknessProfile` | a coefficient that is not finite, an eigenstrain without six components, per-ply lists of different lengths, no plies, or a laminate with another number of plies |
| `ValueError` | `TemperatureDependentMaterial` | no cards, hygrothermal data or damping on some cards only, or a temperature outside the table |
| `ValueError` | the criteria | a stress with other than 3 or 6 components; an unknown `interaction` or `variant`; a numeric interaction outside (−1, 1); a negative `compression_factor`; a negative or infinite `shear_enhancement`; `MaximumStrainCriterion` evaluated without elastic constants |
| `TypeError` | `MaximumStrainCriterion`, `max_strain_exposure` and its gradient | `elastic` has no compliance matrix |
| `ValueError` | the exposures | stresses not of shape `(..., 6)`; a Puck parameter outside [0, 1); a criterion without a gradient in `ply_exposure_gradients` |
| `KeyError`, `TypeError` | `register_criterion`, `create_criterion` | a name already taken, an unknown name, or a factory that is not callable or returns something other than a `FailureCriterion` |
| `ValueError` | `PaganoPlate`, `NavierPlate` | a ply that is not at 0° or 90°, or a stiffness that is not orthotropic |
| `TypeError`, `ValueError`, `RuntimeError` | `FreeEdge` | not a `Laminate`; an odd `elements_per_ply`; stiffnesses too far apart to solve |
| `ValueError` | `FreeEdgeField` | a negative distance, or zero for an average; no strengths, or a single ply, in `delamination` |
| `TypeError`, `ValueError`, `RuntimeError` | `DelaminatedEdge` | those of `FreeEdge`; an interface that does not exist or is repeated; a length that is not positive |
| `ValueError` | `DelaminatedEdgeField` | a closure length that is not positive or longer than the delamination; a distance beyond the edge |
| `ValueError` | `InterlaminarToughness`, `benzeggagh_kenane` | a value that is not positive; a mode ratio outside 0 to 1 |
| `ValueError`, `RuntimeError` | `coupled_delamination_onset` | those of `FreeEdge` and `DelaminatedEdge`; a ply without strengths; a first length below the smallest element |
| `TypeError`, `ValueError` | `CircularHole` | not a `Laminate`; a radius that is not positive; coupled stretching and bending; a state that bends the laminate |
| `TypeError`, `ValueError`, `RuntimeError` | `PlyDrop` | those of `FreeEdge`; a dropped ply that does not exist or is repeated; no ply left; an inner drop without a filler; `long_delamination` with one |
| `TypeError`, `ValueError` | `CohesiveLaw` | a toughness of another type; a value that is not positive; a stiffness too low for the interface to soften |
| `ValueError` | `CohesiveLaw.evaluate`, `CohesiveLaw.separations` | a separation without 3 finite components; a damage or a mode ratio outside 0 to 1 |
| `ValueError` | the layup derivatives | a `fixed_surface` other than `"mid-plane"`, `"bottom"` or `"top"` |
| `NotImplementedError` | `transverse_shear_derivatives` | a model other than `FSDTModel` or `CLPTModel` |
