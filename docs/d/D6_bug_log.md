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
| [FC-001](#fc-001) | failure | `HashinCriterion`: `strength_ratio` is inf under transverse compression below Yc | Fixed | [#87](https://github.com/samhughes-fea/laminate-constitutive-model/issues/87) |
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
$-1$ and $-100$ MPa), which fails before the fix.

## Packaging (PK)

### PK-001

**Status:** Open.

**Symptom.** The `v0.3.0` tag (2026-11-05) was made while `__version__` still said
0.2.0, so an install from that tag reports 0.2.0.

**Evidence.** [#20](https://github.com/samhughes-fea/laminate-constitutive-model/issues/20).

**Fix in hand.** `__version__` was moved to 0.4.0 and the 0.4.0 changelog section
lists what 0.3.0 contained (#13); the tag itself is not moved, by the releasing
rules. The issue stays open until the maintainer closes it.
