# V7 · Plate theories against Pagano's exact solution

## Scope

Measures how well each through-thickness theory, CLPT ([R3](../r/R3_clpt_abd.md)),
FSDT ([R4](../r/R4_generalised_fsdt.md)), refined zig-zag
([R5](../r/R5_refined_zigzag.md)) and layerwise ([R6](../r/R6_layerwise.md)),
predicts the deflection and stresses of a thick cross-ply plate, against the exact
3D solution of [R10](../r/R10_pagano.md). It also checks the Navier solution that
puts each theory on that plate (R10 Section 3.6).

## Method

- **Plate.** Pagano's square plate under a doubly sinusoidal load, simply
  supported, with $E_1/E_2 = 25$, $G_{12} = G_{13} = 0.5E_2$, $G_{23} = 0.2E_2$ and
  $\nu = 0.25$, as in [V6](V6_pagano_recovery.md). Two stacks of equal plies,
  $[0/90/90/0]$ and $[0/90/0]$, at $a/h = 4$, 10, 20, 50 and 100.
- **Theories.** CLPT; FSDT with $k = 5/6$; RZT condensed to 6 degrees of freedom and
  full; layerwise with each ply split into 4 layers. Condensed layerwise equals
  condensed RZT (R6.10) and is not listed separately. Full layerwise with one layer
  per ply gives the same plate solution as full RZT on both stacks (checked below),
  so it is listed only with 4 layers per ply.
- **Quantities.** The normalised values of (R10.10): $\bar w$ at the centre,
  $\bar\sigma_x$ at the centre of the top face, $\bar\tau_{xz}$ at $(0, b/2)$ and
  $\bar\tau_{yz}$ at $(a/2, 0)$ on the mid-plane. Each theory's shear stress is
  recovered from equilibrium (R10.14), as the exact solution's is continuous; the
  error is $\bar f_{\mathrm{theory}}/\bar f_{\mathrm{Pagano}} - 1$, with
  `PaganoPlate` as computed (V6).
- **The solver itself.** CLPT against the closed form (R10.11); FSDT against a
  hand-assembled $3\times3$ Navier system and against the published FSDT values of
  {cite:t}`reddy1981`, as tabulated by {cite:t}`natarajan2013` (Table 2), with
  $\bar\tau_{xz}$ from the ply law as they give it; the recovered shear stress must
  vanish on the top face.
- **Envelopes.** Each theory's largest error over the four quantities and both
  stacks is asserted, separately at $a/h = 4$ and over $a/h = 10$ to 100, with a
  little margin. These are not accuracy targets: they record what the theory gives,
  so that a change in the code that makes a theory worse fails CI.
- **Sandwich plate.** For 1 mm 0° T300/5208 faces on a 20 mm foam core, the centre
  deflection of FSDT with the equilibrium shear correction (R4.13) is compared with
  Pagano's solution at $a/h$ = 10, 20, 50 and 100.
  [Example 14](../examples/14_sandwich_shear.md) plots it beside CLPT, FSDT with
  $k = 5/6$ and RZT.

## Results

```{include} measured/V7.md
```

The full grid of signed errors, in percent, written by the same script:

```{include} measured/V7_grid.md
```

## Reading the results

- **Deflection.** At $a/h = 4$ CLPT misses 78 % of $\bar w$ and FSDT and condensed
  RZT about 11 %; full RZT is within 2 % and layerwise with 4 layers per ply within
  1.5 %. Layerwise slightly overshoots, because every theory here keeps $w$ constant
  through the thickness and the plies in plane stress (R4 assumption A1), while the
  exact solution has a transverse normal strain.
- **In-plane stress.** $\bar\sigma_x$ on the top face is the hardest quantity for
  the 6-DOF theories: FSDT is 44 % low at $a/h = 4$ and 11 % at $a/h = 10$, because a
  linear in-plane displacement cannot carry the face plies' warping. Full RZT
  reduces this to 11 % and 2 %, layerwise to 3 % and 0.2 %.
- **Shear stress.** Recovered from equilibrium, $\bar\tau_{xz}$ at $a/h = 4$ is
  within 1.2 % for full RZT and layerwise but 22–32 % high for FSDT; $\bar\tau_{yz}$
  is harder for full RZT (5 % on $[0/90/90/0]$). FSDT's constitutive value is much
  lower still (0.167 against 0.301 at $a/h = 10$).
- **Thin limit.** Every theory is within 1 % of every quantity at $a/h = 100$, and
  each error falls about fourfold from $a/h = 50$ to 100, as $(h/a)^2$.

The reference is the code's `PaganoPlate`, which matches an independent exact
solution to five digits ([V6](V6_pagano_recovery.md)). Its $\bar w$ of the
four-layer plate is 0.8–0.9 % below the values usually tabulated at $a/h = 4$ and
10; V6 explains why those values are not used. Every theory and the exact
solution here are on the same plate with the same normalisation.

## Limits

Cross-ply plates under one sinusoidal load only (R10 limit 1). The ply recovery of
`ply_stress_strain` does not yet include the enrichment strains
([#39](https://github.com/samhughes-fea/laminate-constitutive-model/issues/39));
`NavierPlate.in_plane_stress` does. Finite-element checks of complete plates are in
[shell-fem](https://github.com/samhughes-fea/shell-fem).

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
