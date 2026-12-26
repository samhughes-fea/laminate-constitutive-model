# V2 · Through-thickness theories

## Scope

Checks the transverse shear of CLPT ([R3](../r/R3_clpt_abd.md)), the generalised
section, first-order shear deformation and its energy-consistent shear correction ([R4](../r/R4_generalised_fsdt.md)), the
refined zig-zag theory ([R5](../r/R5_refined_zigzag.md)) and layerwise theory and
its condensation ([R6](../r/R6_layerwise.md)).

## Method

Unless stated, the laminate is the unsymmetric $[0/30/{-60}/90]$ T300/5208 stack, 1 mm
thick, so that every coupling block is non-zero.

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
- **Energy-consistent shear correction (R4.13).** One 30° ply must give $5/6$ in both
  directions. A mixed carbon and aluminium stack is compared with the same energy on a
  fine grid (midpoint rule, 4000 points per ply), and a foam-core sandwich with
  the closed form of a symmetric three-layer section
  ([example 14](../examples/14_sandwich_shear.md)) and with the classical
  $G_cd^2/t_c$.

## Results

```{include} measured/V2.md
```

The two numerical integrations carry the trapezoidal rule's error. For the
parabolic profile on 2001 points it is $O(n^{-2})$, a few times $10^{-7}$. The
energy integrand $(1 - 4\zeta^2/h^2)^2$ has zero slope at both faces, so the
rule's leading error term vanishes and the error falls as $O(n^{-4})$: $10^{-4}$
on 11 points, $4\times10^{-7}$ on 41 and round-off on 4001. The midpoint rule leaves
a few times $10^{-9}$ in the mixed stack. $G_cd^2/t_c$ neglects the bending
stiffness of the core and the shear of the faces, so its 0.4 % is the approximation of
the classical formula, not an error of the code. Everything else agrees to round-off.

## Limits

These checks confirm that the section matrices are those the theories define.
Whether a theory is accurate for a given plate is a different question, answered
against the exact solution in [V7](V7_theories_vs_pagano.md) and, for complete
structures, by the finite-element checks in
[shell-fem](https://github.com/samhughes-fea/shell-fem).
