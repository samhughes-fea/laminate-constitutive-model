# V2 · Through-thickness theories

## Scope

Checks the transverse shear of CLPT ([R3](../r/R3_clpt_abd.md)), the generalised
section and first-order shear deformation ([R4](../r/R4_generalised_fsdt.md)), the
refined zig-zag theory ([R5](../r/R5_refined_zigzag.md)) and layerwise theory and
its condensation ([R6](../r/R6_layerwise.md)).

## Method

The laminate is the unsymmetric $[0/30/{-60}/90]$ T300/5208 stack, 1 mm thick, so
that every coupling block is non-zero.

- **Numerical integration.** The parabolic CLPT shear stress (R3.12) is integrated
  through the thickness by the trapezoidal rule on 2001 points and compared with
  $\mathbf{A}_s\boldsymbol\gamma^0$; the energy of that profile in one ply is
  compared with the energy of FSDT's uniform strain with $k = 5/6$, which (R4.10)
  says are equal.
- **Closed forms.** The zig-zag function vanishes on both faces; its slope jumps
  are $(\mathbf{S}_k - \mathbf{S}_{k-1})\mathbf{G}$ (R5.3); the RZT shear stress is
  $\mathbf{G}\boldsymbol\gamma^0$ on both sides of every interface (R5.9).
- **Independent computations.** The classical blocks of the generalised section
  matrices against `integrate_abd` and $\sum\bar{\mathbf{Q}}_s h$, for RZT and for
  layerwise theory with and without sub-layers; the layerwise membrane projection
  against the CLPT ABD; and condensed layerwise against condensed RZT, which (R6.10)
  shows are the same matrix.

## Results

```{include} measured/V2.md
```

The two numerical integrations carry the trapezoidal rule's error. For the
parabolic profile on 2001 points it is $O(n^{-2})$, a few times $10^{-7}$. The
energy integrand $(1 - 4\zeta^2/h^2)^2$ has zero slope at both faces, so the
rule's leading error term vanishes and the error falls as $O(n^{-4})$: $10^{-4}$
on 11 points, $4\times10^{-7}$ on 41 and round-off on 4001. Everything else
agrees to round-off.

## Limits

These checks confirm that the section matrices are those the theories define.
Whether a theory is accurate for a given plate is a different question, answered
against the exact solution in [V7](V7_theories_vs_pagano.md) and, for complete
structures, by the finite-element checks in
[shell-fem](https://github.com/samhughes-fea/shell-fem).
