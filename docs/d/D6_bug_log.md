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
| [MT-001](#mt-001) | materials | `ElasticProperties3D`: rounding decides whether a Poisson's ratio of exactly 0.5 is refused | Fixed | [#172](https://github.com/samhughes-fea/laminate-constitutive-model/issues/172) |
| [MT-002](#mt-002) | materials | `AnisotropicProperties3D.from_compliance`: a singular compliance fails in three different ways | Fixed | [#173](https://github.com/samhughes-fea/laminate-constitutive-model/issues/173) |
| [FC-001](#fc-001) | failure | `HashinCriterion`: `strength_ratio` is inf under transverse compression below Yc | Fixed | [#87](https://github.com/samhughes-fea/laminate-constitutive-model/issues/87) |
| [FC-002](#fc-002) | failure | `ply_exposure_gradients`: Puck gradient differs from a central difference under transverse compression | Not a defect | [#83](https://github.com/samhughes-fea/laminate-constitutive-model/issues/83) |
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
