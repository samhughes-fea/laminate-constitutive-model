# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub Issues stays the live tracker ([D8](D8_tracker.md)). An intended
design change, such as the Tsai–Wu default ([0001](../decisions/0001-tsai-wu-default.md)),
is not a bug.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [LM-001](#lm-001) | laminate | Pagano plate: thick-plate centre deflection 0.8–0.9 % below published values | Not a defect | [#29](https://github.com/samhughes-fea/laminate-constitutive-model/issues/29) |
| [LM-002](#lm-002) | laminate | U3 calls the equilibrium shear correction safe for any stack | Fixed | [#181](https://github.com/samhughes-fea/laminate-constitutive-model/issues/181) |
| [LM-003](#lm-003) | laminate | A laminate without a name keeps the label of its first stack | Fixed | [#186](https://github.com/samhughes-fea/laminate-constitutive-model/issues/186) |
| [LM-004](#lm-004) | laminate | `Laminate.is_symmetric`: the thickness tolerance is absolute, not relative | Fixed | [#186](https://github.com/samhughes-fea/laminate-constitutive-model/issues/186) |
| [LM-005](#lm-005) | laminate | U7: one limitation inserted in the middle of another | Fixed | [#186](https://github.com/samhughes-fea/laminate-constitutive-model/issues/186) |
| [LM-006](#lm-006) | laminate | `coupled_delamination_onset`: unlike interfaces are charged the toughness of one common mode ratio | Fixed | [#190](https://github.com/samhughes-fea/laminate-constitutive-model/issues/190) |
| [LM-007](#lm-007) | laminate | `PlyDrop` with a filler ignores the transverse shear of an eigenstrain | Open | [#191](https://github.com/samhughes-fea/laminate-constitutive-model/issues/191) |
| [LM-008](#lm-008) | laminate | Accuracy of the coupled onset and of the stress inside a ply overstated | Fixed | [#192](https://github.com/samhughes-fea/laminate-constitutive-model/issues/192) |
| [LM-009](#lm-009) | laminate | `CircularHole.edge_field`: the sign of τ23 and τ13 is that of the opposite position, unstated | Fixed | [#192](https://github.com/samhughes-fea/laminate-constitutive-model/issues/192) |
| [LM-010](#lm-010) | laminate | `PaganoPlate`: wrong results when the load wavelength is short against the thickness | Fixed | [#195](https://github.com/samhughes-fea/laminate-constitutive-model/issues/195) |
| [LM-011](#lm-011) | laminate | `PaganoPlate.nondimensional`: mid-plane shear stresses taken beside the mid-plane | Fixed | [#196](https://github.com/samhughes-fea/laminate-constitutive-model/issues/196) |
| [MT-001](#mt-001) | materials | `ElasticProperties3D`: rounding decides whether a Poisson's ratio of exactly 0.5 is refused | Fixed | [#172](https://github.com/samhughes-fea/laminate-constitutive-model/issues/172) |
| [MT-002](#mt-002) | materials | `AnisotropicProperties3D.from_compliance`: a singular compliance fails in three different ways | Fixed | [#173](https://github.com/samhughes-fea/laminate-constitutive-model/issues/173) |
| [MT-003](#mt-003) | materials | `DampingProperties`: the plane-stress loss stiffness can be indefinite, unrefused | Open | [#197](https://github.com/samhughes-fea/laminate-constitutive-model/issues/197) |
| [MT-004](#mt-004) | materials | `DampingProperties.transversely_isotropic`: isotropy in the 2-3 plane overstated | Fixed | [#198](https://github.com/samhughes-fea/laminate-constitutive-model/issues/198) |
| [MT-005](#mt-005) | materials | `laminate_at_temperature`: a second evaluation keeps the first temperature when the table's name is not its key | Fixed | [#201](https://github.com/samhughes-fea/laminate-constitutive-model/issues/201) |
| [MT-006](#mt-006) | materials | `ElasticProperties3D.from_ply_constants`: the start of the fallback misstated, the growth of the 3D stiffness before it unstated | Fixed | [#202](https://github.com/samhughes-fea/laminate-constitutive-model/issues/202) |
| [MT-007](#mt-007) | materials | `ply_axes_3d`: the tolerance on the length of the directions is unstated | Fixed | [#202](https://github.com/samhughes-fea/laminate-constitutive-model/issues/202) |
| [MT-008](#mt-008) | materials | The AS4/3501-6 card mixes two published sets of values and has no longitudinal moisture expansion | Fixed | [#205](https://github.com/samhughes-fea/laminate-constitutive-model/issues/205) |
| [MT-009](#mt-009) | materials | The sources given for the default material library are incomplete or wrong | Fixed | [#206](https://github.com/samhughes-fea/laminate-constitutive-model/issues/206) |
| [FC-001](#fc-001) | failure | `HashinCriterion`: `strength_ratio` is inf under transverse compression below Yc | Fixed | [#87](https://github.com/samhughes-fea/laminate-constitutive-model/issues/87) |
| [FC-002](#fc-002) | failure | `ply_exposure_gradients`: Puck gradient differs from a central difference under transverse compression | Not a defect | [#83](https://github.com/samhughes-fea/laminate-constitutive-model/issues/83) |
| [FC-003](#fc-003) | failure | `first_ply_failure`: with Hashin and a residual stress, the first failure can be stepped over | Fixed | [#183](https://github.com/samhughes-fea/laminate-constitutive-model/issues/183) |
| [FC-004](#fc-004) | failure | The two Hashin forms divide τ13 by different shear strengths | Fixed | [#184](https://github.com/samhughes-fea/laminate-constitutive-model/issues/184) |
| [FC-005](#fc-005) | failure | `TsaiWuCriterion("hoffman")`: wrong strength ratio when the surface is open | Fixed | [#185](https://github.com/samhughes-fea/laminate-constitutive-model/issues/185) |
| [EX-001](#ex-001) | examples | Example 08's committed figure changes on every run | Fixed | [#103](https://github.com/samhughes-fea/laminate-constitutive-model/issues/103) |
| [EX-002](#ex-002) | examples | The shared plot style is never applied to the example figures | Fixed | [#138](https://github.com/samhughes-fea/laminate-constitutive-model/issues/138) |
| [PK-001](#pk-001) | packaging | The `v0.3.0` tag reports `__version__` 0.2.0 | Open | [#20](https://github.com/samhughes-fea/laminate-constitutive-model/issues/20) |

Areas: `LM` laminate and kinematics, `MT` materials, `FC` failure, `EX` examples,
`PK` packaging and releases.

## Laminate (LM)

### LM-001

**Status:** Not a defect, closed 2026-12-09. Found 2026-12-04 while writing [V6](../v/V6_pagano_recovery.md).

**Symptom.** For the square $[0/90/90/0]$ benchmark ($E_1/E_2 = 25$,
$G_{12} = G_{13} = 0.5E_2$, $G_{23} = 0.2E_2$, $\nu = 0.25$), `PaganoPlate` gives the
normalised centre deflection $\bar w$ as 1.937 at $a/h = 4$ and 0.737 at
$a/h = 10$; the published exact values are 1.954 and 0.743.

**Evidence.** At $a/h = 100$ the code gives 0.4346 against 0.4347, and it matches
every published stress to within 0.5 % (`test_four_layer_plate_matches_published_values`).
Thirty-two sub-layers instead of eight do not change $\bar w$. At $a/h = 4$, $w$ on
the bottom face, mid-plane and top face is 1.875, 1.937 and 2.060; none is 1.954. The
published values are those of {cite:t}`pagano1972` as tabulated by
{cite:t}`natarajan2013` and {cite:t}`lohani2007`, neither of which says where
through the thickness $\bar w$ is taken.

**Resolution.** The code is right; the tabulated four-layer $\bar w$ is not
consistent with the stated material. The same solver gives the rectangular
$[0/90/0]$ plate ($b = 3a$) of {cite:t}`loredo2013` as 8.1659, 2.8211, 0.91891 and
0.50766 at $a/h = 2$, 4, 10 and 100, equal to that independent exact solution
({cite:t}`loredo2014`) to all five printed digits. For the symmetric four-layer
plate the mid-plane $w$ does not depend on how the load is split between the faces,
and no change of $G_{23}$ or $\nu_{23}$ fits 1.954, 0.743 and 0.517 together.

**Verification.** `test_rectangular_three_layer_plate_matches_independent_exact_solution`
and its V6 row (relative error $1.1\times10^{-5}$). The four-layer $\bar w$ at
$a/h = 4$, 10 and 20 stays out of the V6 check, with the reason given there. The
original table of {cite:t}`pagano1972` has still not been read.

### LM-002

**Status:** Fixed, found 2026-12-30 while measuring a change of the default shear
correction ([#180](https://github.com/samhughes-fea/laminate-constitutive-model/issues/180)).
Affects the text of 0.13.0 and 0.14.0. No computed result is affected.

**Symptom.** U3 says of `FSDTModel("equilibrium")`: "For a solid section it gives 5/6
again, so it is safe for any stack." Example 14 repeats the first half.

**Evidence.** A solid T300/5208 $[0/90/90/0]$ gets factors of 0.707 and 0.680, not 5/6.
The only comparison with an exact solution has 0° faces on a foam core (V7); for angled
plies the tests check the arithmetic of (R4.13), not its assumptions ([#181](https://github.com/samhughes-fea/laminate-constitutive-model/issues/181)).

**Fix.** U3 and example 14 say when the factor is 5/6, and U3 and R4 Section 6 say what
is validated (#182). The defect is in the text, so no test covers it.

### LM-003

**Status:** Fixed, found 2026-12-31 in a review of the core results. Affects every version
to 0.14.0. No computed result is affected.

**Symptom.** `Laminate.from_angles(card, [0, 90], t).replace_ply(1, Ply(card, t, 45)).name`
is `"[0/90]"`; `with_plies` does the same.

**Evidence.** `from_angles` stored the stacking sequence as if the caller had given it as
the name ([#186](https://github.com/samhughes-fea/laminate-constitutive-model/issues/186)).

**Fix.** It stores the name only when one is given. Verified by
`test_an_unnamed_laminate_is_labelled_by_its_current_stack`, which fails before the fix (#187).

### LM-004

**Status:** Fixed, found 2026-12-31 in the same review. Affects every version to 0.14.0.

**Symptom.** `Laminate.is_symmetric` accepts two plies of 0.1 nm and 0.9 nm. For a
0.125 mm ply its tolerance is $8\times10^{-6}$ of the thickness, not the documented $10^{-9}$.

**Evidence.** The tolerance was multiplied by the larger of the thickness and 1, in metres
([#186](https://github.com/samhughes-fea/laminate-constitutive-model/issues/186)). No
stiffness or stress uses the check.

**Fix.** It is relative to the thicker of the two plies. Verified by
`test_symmetry_tolerance_on_thickness_is_relative`, which fails before the fix (#187).

### LM-005

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.13.0 and 0.14.0.

**Symptom.** In U7 the limitation on maximum strain splits the sentence of the one on plane
stress in ply recovery.

**Fix.** The two bullets are separate again (#187). The defect is in the text, so no test
covers it.

### LM-006

**Status:** Fixed, found 2026-12-31 in a review of the free-edge family. Affects 0.14.0, the
first version with this function.

**Symptom.** `coupled_delamination_onset` with two or more unlike interfaces can return a load
that is too high, which is unsafe.

**Evidence.** Every interface is charged the toughness at the mode ratio of their summed energy,
not at its own. For [45/−45/0/90] in 0.125 mm carbon/epoxy plies, $G_{\mathrm{I}c} = 150$ and
$G_{\mathrm{II}c} = 500$ J/m², interfaces 0 and 2 get a factor of 45.5; with the mode ratio of
each it is 40.7. Four laminates were 2 to 12 % too high. One interface alone, and the
mirror-image pair of a symmetric laminate, are not affected ([#190](https://github.com/samhughes-fea/laminate-constitutive-model/issues/190)).

**Fix.** Each interface is charged the toughness at its own mode ratio (R15 Section 3.2). Verified by
`test_unlike_interfaces_pay_their_own_toughness`, which fails before the fix (#194).

### LM-007

**Status:** Open, found 2026-12-31 in the same review. Affects 0.14.0, the first version with
this class.

**Symptom.** `PlyDrop` with a `filler` gives no stress for an eigenstrain that has only
transverse shear components (23 and 13).

**Evidence.** The free shear strain of the two sides differs, so their faces do not fit, and (R17.2)
leaves that out. For 0.2 % and 0.1 % in one ply of a [45/−45/30/−60] laminate an independent
section mesh gives up to 2.4 MPa at 0.8 plies from the drop. Temperature, moisture and drops
without a filler are not affected ([#191](https://github.com/samhughes-fea/laminate-constitutive-model/issues/191)).

### LM-008

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.14.0. No computed
result is affected.

**Symptom.** R15 says that the step between trial lengths adds up to 0.4 % to the onset load.
R13 does not say that a stress inside a ply stops improving with `elements_per_ply`.

**Evidence.** With steps of 6 % instead of 35 % the load at the mid-plane of [30/−30/90]s and
[25/−25/90]s falls by up to 0.8 % for plies of 0.02 to 0.2 mm, and by up to 1.3 % for thinner ones. The
two middle elements of a ply span a third of it each at any setting, and interlaminar stresses near
mid-ply stay 2 to 4 % off ([#192](https://github.com/samhughes-fea/laminate-constitutive-model/issues/192)).

**Fix.** R13 and R15 Section 6 and the docstring of `FreeEdgeField.stress` give the measured
accuracy, and how to improve it (#193). The defect is in the text, so no test covers it.

### LM-009

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.14.0.

**Symptom.** From −90° up to 90° round a hole, the $\tau_{23}$ and $\tau_{13}$ that
`CircularHole.edge_field` gives in ply axes have the opposite sign from a `FreeEdge` at that position.

**Evidence.** Opposite positions share one solution, whose edge is turned by 180° there. The
stresses in edge axes agree, and no onset check depends on the sign ([#192](https://github.com/samhughes-fea/laminate-constitutive-model/issues/192)).

**Fix.** The docstring and R16 Section 4 say so (#193). The defect is in the text, so no test covers it.

### LM-010

**Status:** Fixed, found 2026-12-31 in a review of the layup derivatives, damping and plate
solutions. Affects every version to 0.14.0.

**Symptom.** `PaganoPlate` gives wrong displacements and stresses, without a warning, for a thick
plate or a high half-wave number: a small $a/(mh)$. More `sublayers` do not help, though R10 says so.

**Evidence.** Against a solution in 900-digit arithmetic the error is at most about $10^{-8}$ for
$a/(mh) \ge 1$. For a T300/5208 $[0]$ plate it is $4\times10^{-4}$ at 0.5 and 3 % at 0.4, and at 0.3 the
values are meaningless; at 0.2 the constructor raises `LinAlgError`. The transfer matrices of the
whole thickness are multiplied together, and their growth multiplies the round-off
([#195](https://github.com/samhughes-fea/laminate-constitutive-model/issues/195)). V6, V7 and the examples stay at $a/h \ge 2$.

**Fix.** The traction-to-displacement matrix is carried up through the sub-layers instead of
the product (R10.8), and plies are split as finely as the growth needs. Results at $a/(mh) \ge 1$ move
by round-off only. Verified by `test_short_load_wavelength_meets_the_face_tractions`, which
fails before the fix (#200).

### LM-011

**Status:** Fixed, found 2026-12-31 in the same review. Affects every version to 0.14.0.

**Symptom.** `PaganoPlate.nondimensional` gives `tau_xz_mid` and `tau_yz_mid` at the nearest of 41
points per ply, which for some stacks of unequal plies is not on the mid-plane.

**Evidence.** For [0/90] with plies of 0.3 and 0.7 mm at $a/h = 10$, $\tau_{xz}$ is 0.6 % high and
$\tau_{yz}$ 1.8 % low against `state_at(mid_plane)`. Stacks of equal plies are not affected
([#196](https://github.com/samhughes-fea/laminate-constitutive-model/issues/196)).

**Fix.** Both values are evaluated on the mid-plane. Verified by
`test_nondimensional_shear_is_taken_on_the_mid_plane`, which fails before the fix (#200).

## Materials (MT)

### MT-001

**Status:** Fixed, found 2026-12-27 by a downstream analysis that ran on one machine and
stopped on another.

**Symptom.** An isotropic material with a Poisson's ratio of exactly 0.5 is refused with
`ValueError` for some moduli and processors. For others it is accepted, and
`stiffness_matrix()` then raises `LinAlgError: Singular matrix` or returns terms about
$10^{15}$ times the modulus.

**Evidence.** The smallest eigenvalue of its compliance is exactly zero, and the check
for a value at or below zero had no tolerance, so rounding decided. Of 1505 moduli,
1280 were refused, 200 gave the singular matrix and 25 a meaningless stiffness. Setting
`OPENBLAS_CORETYPE` changes which
([#172](https://github.com/samhughes-fea/laminate-constitutive-model/issues/172)).

**Fix.** The smallest eigenvalue of the compliance, scaled to a unit diagonal, must
exceed $10^{-12}$ (R1.4), so 0.5 is always refused and an isotropic ratio below
$0.5 - 5\times10^{-13}$ is accepted. Verified by
`test_rounding_does_not_decide_a_poisson_ratio_of_one_half`, which imposes rounding of
either sign and fails before the fix (#174).

### MT-002

**Status:** Fixed, found 2026-12-27 while fixing MT-001.

**Symptom.** `AnisotropicProperties3D.from_compliance` with a singular compliance raises
`LinAlgError` or `ValueError`, or returns a material with terms about $10^{15}$ times
the modulus.

**Evidence.** It inverts the compliance before anything checks it. Of 500 isotropic
compliances with a Poisson's ratio of 0.5, 442 gave `LinAlgError`, 28 `ValueError` and
30 a material
([#173](https://github.com/samhughes-fea/laminate-constitutive-model/issues/173)).

**Fix.** The compliance is checked before it is inverted, with the scaling and tolerance
of MT-001, and a singular one raises `ValueError`. Verified by
`test_from_compliance_refuses_a_singular_compliance_whatever_the_rounding`, which fails
before the fix (#175).

### MT-003

**Status:** Open, found 2026-12-31 in a review of the layup derivatives, damping and plate
solutions. Affects 0.11.0, the first version with damping, to 0.14.0.

**Symptom.** `loss_reduced_stiffness` and `loss_transverse_shear_stiffness` return an indefinite
matrix, a material that releases energy in some strain state, for loss factors that
`loss_stiffness` refuses.

**Evidence.** A carbon ply with `transversely_isotropic(0.0, 0.010, 0.015)` gives
$\mathbf{Q}''$ an eigenvalue of −2.0 MPa beside 107.6 MPa. With a fibre loss factor of
$10^{-4}$ or more it is positive definite ([#197](https://github.com/samhughes-fea/laminate-constitutive-model/issues/197)).

### MT-004

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.11.0 to 0.14.0. No
computed result is affected.

**Symptom.** `DampingProperties.transversely_isotropic` says that its loss factors are isotropic in
the 2-3 plane, also when `eta_transverse_shear` differs from `eta_transverse`.

**Evidence.** Isotropy needs $S^*_{44} = 2(S^*_{22} - S^*_{23})$, and (R1.26) gives $S^*_{23}$ the loss
factor of $E_2$. With 0.01 for $E_2$ and 0.02 for $G_{23}$, turning $\mathbf{C}''$ by 40° about the
fibre changes it by up to 49 % of $C''_{44}$ ([#198](https://github.com/samhughes-fea/laminate-constitutive-model/issues/198)).

**Fix.** The docstring and R1 Section 3.10 say when it holds (#199).
`test_default_loss_factors_are_isotropic_in_the_transverse_plane` holds both statements.

### MT-005

**Status:** Fixed, found 2026-12-31 in a review of the interlaminar stresses, the zig-zag and layerwise
sections, the temperature tables and the 3D rotations. Affects at least 0.6.0 to 0.14.0.

**Symptom.** `laminate_at_temperature` leaves a laminate that it has already evaluated at the first
temperature, without an error, when the name of the table is not its key in `tables`.

**Evidence.** The new ply takes the name of the table, and the next call looks that name up. The two
names differ when `name=` is given, and by default when the coldest card has its own name, such as
"T300 RT". With $E_2 = 10.3$ GPa at 20 °C and 6 GPa at 120 °C, a laminate evaluated at 20 and then at
120 °C keeps 10.3 GPa, which is unsafe. The first evaluation is right, and so is every one when the
names agree ([#201](https://github.com/samhughes-fea/laminate-constitutive-model/issues/201)).

**Fix.** The new card is named by the key, so the next evaluation finds the table again; with equal names
nothing changes. Verified by
`test_laminate_is_evaluated_again_when_the_table_has_another_name`, which fails before the fix (#204).

### MT-006

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.7.0 to 0.14.0. No computed
result is affected.

**Symptom.** `ElasticProperties3D.from_ply_constants` says that $\nu_{23} = 0$ is taken for a $G_{23}$
well below $E_2/4$, and nothing says how large the 3D stiffness gets before that.

**Evidence.** It is taken from $\nu_{23} = 1 - 2\nu_{13}^2E_3/E_1$ on, a $G_{23}$ just above $E_2/4$, and
$C_{33}$ has no upper limit on the way there. For $E_1 = 40$, $E_2 = 10$ GPa and $\nu_{12} = 0.3$ it is
12.6 GPa at $G_{23} = 3.57$ GPa, 95 GPa at 2.63 and 1018 GPa at 2.564, then 10.2 GPa at 2.55.
$\mathbf{Q}$ and $\mathbf{Q}_s$ do not change ([#202](https://github.com/samhughes-fea/laminate-constitutive-model/issues/202)).

**Fix.** The docstring and R1 Section 3.8 say so (#203). The defect is in the text, so
`test_ply_constants_near_the_fallback_give_a_large_3d_stiffness` holds the documented behaviour and also
passes before the fix.

### MT-007

**Status:** Fixed, found 2026-12-31 in the same review. Affects the text of 0.7.0 to 0.14.0.

**Symptom.** `ply_axes_3d` says that it refuses directions that are not orthonormal, but accepts a length
up to $5\times10^{-6}$ away from 1 and does not correct it.

**Evidence.** The check uses NumPy's default relative tolerance beside its absolute $10^{-12}$. Two such
directions change a turned stiffness by up to $4\times10^{-5}$ of its value
([#202](https://github.com/samhughes-fea/laminate-constitutive-model/issues/202)).

**Fix.** The docstring states the tolerance and its effect (#203). A stricter check would refuse directions
that callers may already pass. The defect is in the text, so no test covers it.

### MT-008

**Status:** Fixed, found 2026-12-31 in a check of the default library against its published sources. Affects
every version to 0.14.0.

**Symptom.** The `AS4/3501-6` card, given as Daniel and Ishai's, matches no single published set, and its
`beta1` is zero.

**Evidence.** $E_1 = 142$ and $G_{12} = 7.2$ GPa are the 1994 edition's, as reprinted by
{cite:t}`halawa2019`, which gives $S_{12} = 71$ MPa, $\beta_1 = 0.01$ and 1580 kg/m³. The card has 76 MPa, 0
and 1600. A second set, listed by {cite:t}`balashov2023`, has 76 MPa and $X_c = 1725$ MPa, as the card does, but with $E_1 = 147$ and
$G_{12} = 7.0$ GPa, and 1580 kg/m³. The book itself could not be opened. Against the second set with $\beta_1 = 0.01$, the
modulus of a [0/90] is 3 % low, and the moisture expansion of a [0/90] or quasi-isotropic laminate 34 % too
small (166 against 253 microstrain for 1 % moisture). Against the first, $S_{12}$ is 7 % too high, which is
unsafe. Nothing in this repository computes with the card
([#205](https://github.com/samhughes-fea/laminate-constitutive-model/issues/205)).

**Fix.** The card takes the second set, the maintainer's choice: $E_1 = 147$ GPa, $G_{12} = 7.0$ GPa and
1580 kg/m³, with $\beta_1 = 0.01$ (#208). The strengths do not change. Results computed with the card in 0.14.0 or
earlier change and need a new run. Verified by `test_library_cards_hold_their_published_values` and
`test_as4_card_expands_along_the_fibre_with_moisture`, which fail before the fix.

### MT-009

**Status:** Fixed, found 2026-12-31 in the same check. Affects the text of every version to 0.14.0. No computed
result is affected.

**Symptom.** `create_default_library` names Herakovich as a source, U4 calls IM7/8552 a handbook card, and
neither says which constants have no source.

**Evidence.** No card has Herakovich's values: his AS4/3501-6 has $E_1 = 148$ GPa and his T300/5208 132 GPa. The
IM7/8552 moduli and strengths are measured values of {cite:t}`camanho2007`. No public source was found for
$\nu_{23}$ and $S_{23}$ of most cards ([#206](https://github.com/samhughes-fea/laminate-constitutive-model/issues/206)).

**Fix.** The docstring and U4 say which values are published, by whom, and which are assumed (#207). The
defect is in the text, so `test_library_cards_hold_their_published_values`, which holds the three cards and the
alloy to those sources, also passes before the fix.

## Failure criteria (FC)

### FC-001

**Status:** Fixed, found 2026-12-09 while adding a reference check to example 01.

**Symptom.** `HashinCriterion("2d")` and `("3d")` return `strength_ratio = inf` and
mode `NONE` under pure transverse compression below $Y_c$, for example
$\sigma_2 = -1$ MPa, where the load factor to failure is $Y_c / |\sigma_2|$.

**Evidence.** Hashin's matrix-compression index has a negative linear term, so it is
below zero under light compression. `evaluate` solved for the load factor only when
the governing index was positive, and returned inf otherwise. `hashin_exposure`
gives the right exposure (0.4065 at $-100$ MPa for T300/5208), and
`first_ply_failure` with Hashin missed a ply in this state
([#87](https://github.com/samhughes-fea/laminate-constitutive-model/issues/87)).

**Fix.** `evaluate` always solves each mode's quadratic for the load factor; a zero
stress still gives inf. Verified by
`test_hashin_strength_ratio_under_transverse_compression_below_yc` (2D and 3D at
$-1$ and $-100$ MPa), which fails before the fix
([#88](https://github.com/samhughes-fea/laminate-constitutive-model/pull/88)).

### FC-002

**Status:** Not a defect, closed 2026-12-09. Found 2026-12-09 while writing example 08.

**Symptom.** At $\sigma$ = [600, −80, 0, 0, 0, 40] MPa (T300/5208), the
$\tau_{23}$ and $\tau_{13}$ components of `ply_exposure_gradients(...)["puck_gradient"]`
differ from a central finite difference at every step size, while Tsai-Wu's agree to
$10^{-11}$.

**Evidence.** Under transverse compression with no out-of-plane shear, Puck's
fracture planes at $+\theta$ and $-\theta$ give the same exposure, so the exposure
has a kink there and no unique gradient. `puck_mode_gap` at that state is
$5\times10^{-8}$. The function returns one branch's gradient, while a central
difference averages the two branches.

**Resolution.** This is how the criterion behaves, not a bug. At a smooth state,
σ = [200, 20, 0, 0, 0, 40] MPa with a mode gap of 0.62, the Puck gradient passes
the finite-difference check to $10^{-11}$ (example 08, V5). Example 08's README
explains `*_mode_gap` and the tie.

### FC-003

**Status:** Fixed, found 2026-12-31 in a review of the core results. Affects at least 0.9.0 to 0.14.0.

**Symptom.** With `state` given, `first_ply_failure` with `"hashin_2d"` or `"hashin_3d"` can
return a load factor above the first one at which a ply fails, which is unsafe.

**Evidence.** T300/5208 [45/0/-45/90], 0.25 mm plies, cooled by 100 K, under
$N = [-100, -200, 100]$ kN/m: it returns 0.851, but ply 0 has an index of 1.036 at 0.62.
The bisection assumes that the safe states along the load path form one interval. Hashin's
fibre mode counts shear for $\sigma_1 \ge 0$ only, so a ply whose $\sigma_1$ falls through
zero can fail and be safe again. In random cooled laminates this happened only in that
unsymmetric stack, in about 1 % of the loads, by up to a factor of 1.5. Without `state`,
and with the other built-in criteria, no case was found
([#183](https://github.com/samhughes-fea/laminate-constitutive-model/issues/183)).

**Fix.** The load path is split where a stress component changes sign, and the first part
that fails is bisected (R9 Section 3.10); the example gives 0.6065. A load factor that was
already the first one is unchanged to the last bit. Verified by
`test_first_ply_failure_stops_at_the_first_failure_of_a_non_convex_envelope`, which fails
before the fix (#188).

### FC-004

**Status:** Fixed, found 2026-12-31 in the same review. Affects at least 0.9.0 to 0.14.0.

**Symptom.** For $S_{13} \ne S_{12}$ and $\tau_{13} \ne 0$ the array functions
(`hashin_exposure`, `ply_exposures` and their gradients) and `HashinCriterion("3d")` differ.

**Evidence.** The array functions divide $\tau_{13}$ by $S_{13}$; the class and (R9.9)
divide it by $S_{12}$. With $S_{12} = 70$ and $S_{13} = \tau_{13} = 90$ MPa the exposures
are 1.000 and 1.286. Plane stress, and materials with the default $S_{13} = S_{12}$, are not
affected
([#184](https://github.com/samhughes-fea/laminate-constitutive-model/issues/184)).

**Fix.** The maintainer chose $S_{13}$ for $\tau_{13}$ everywhere (2026-12-31): the class
and (R9.9) now use it, and the array functions are unchanged. Verified by
`test_both_hashin_forms_divide_each_shear_stress_by_its_own_strength`, which fails before
the fix (#189).

### FC-005

**Status:** Fixed (documented), found 2026-12-31 in the same review. Affects at least 0.9.0 to 0.14.0.

**Symptom.** With `"hoffman"` and through-thickness strengths unlike the transverse ones,
the stress scaled by `strength_ratio` does not have an index of 1.

**Evidence.** When $Z_tZ_c$ differs enough from $Y_tY_c$ (10 % on each strength is enough
for T300/5208) the quadratic form is indefinite and the failure surface is open. Where
$a < 0$ the code takes $a = 0$. At $[830, 110, 20]$ MPa with $Z_t = 48$ and $Z_c = 295$ MPa
it returns 0.434, where the index is 0.764. The value was always too low in a random sample,
by up to a factor of 2, so it is conservative. The default interaction, and Hoffman with the
default $Z_t$ and $Z_c$, are not affected
([#185](https://github.com/samhughes-fea/laminate-constitutive-model/issues/185)).

**Fix.** The maintainer chose to keep the value and document it (2026-12-31), because the
exact root would be less safe: R9 Sections 3.4 and 6 and the class docstring state it. No
result changes. `test_hoffman_strength_ratio_is_conservative_on_an_open_surface` holds the
documented behaviour (#187).

## Examples (EX)

### EX-001

**Status:** Fixed, found 2026-12-09 in a review of the worked examples.

**Symptom.** `python examples/run_all.py` rewrote
`examples/08_exposures_at_scale/figures/exposures_at_scale.png` on every run. That
broke shared rule 11, which says to commit a regenerated figure only when the
example's subject changes.

**Evidence.** The middle panel plotted measured wall-clock times per state, and its
title printed their ratio, so every machine and run drew a different figure.

**Fix.** The timing is printed, not drawn, and the figure keeps the exposure field
and the gradient check. Verified by running the script twice: the two PNGs are
byte-identical ([#104](https://github.com/samhughes-fea/laminate-constitutive-model/pull/104)).

### EX-002

**Status:** Fixed, found 2026-12-26 while adding examples 11 to 15.

**Symptom.** The example figures have matplotlib's default grid, spines, title and
legend style, not the shared one defined in `examples/_shared/plotting.py`.

**Evidence.** `apply_style()` sets that style, and nothing calls it:
`grep -rn apply_style examples` finds only its definition
([#138](https://github.com/samhughes-fea/laminate-constitutive-model/issues/138)).
The data and the colours of the figures were not affected.

**Fix.** Importing `_shared.plotting`, which every example does, applies the style, and
all the committed figures were redrawn. The style also keeps the grid behind the bars.
Verified by `test_importing_the_shared_plotting_module_applies_its_style`, which fails
before the fix (#148).

## Packaging (PK)

### PK-001

**Status:** Open.

**Symptom.** The `v0.3.0` tag (2026-11-05) was made while `__version__` still said
0.2.0, so an install from that tag reports 0.2.0.

**Evidence.** [#20](https://github.com/samhughes-fea/laminate-constitutive-model/issues/20).

**Fix in hand.** `__version__` was moved to 0.4.0 and the 0.4.0 changelog section
lists what 0.3.0 contained (#13); the tag itself is not moved, by the releasing
rules. The issue stays open until the maintainer closes it.
