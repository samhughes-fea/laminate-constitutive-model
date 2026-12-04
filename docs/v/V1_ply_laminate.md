# V1 · Ply and laminate closed forms

## Scope

Checks the material stiffness and rotations of [R1](../r/R1_materials.md), the ply
stiffness of [R2](../r/R2_ply_stiffness.md), and the ABD matrix, its compliance,
the laminate engineering constants and the load-to-strain solve of
[R3](../r/R3_clpt_abd.md) against closed forms, independent routes to the same
matrix and a published example.

## Method

The material is T300/5208 from the default library. Every check compares two ways
of computing the same matrix:

- **Closed forms.** $\mathbf{Q}$ from the engineering constants (R1.17); the ABD
  of one ply, $\mathbf{A} = \mathbf{Q}h$, $\mathbf{B} = \mathbf{0}$,
  $\mathbf{D} = \mathbf{Q}h^3/12$; the coupling of a $[0/90]$ pair,
  $B_{11} = (Q_{22} - Q_{11})h_k^2/2$; and the parallel-axis rule for an offset,
  which the code does not use (it integrates about the reference surface).
- **Engineering constants (R3.16).** One 0° ply must return its own $E_1$, $E_2$,
  $G_{12}$ and $\nu_{12}$, in membrane and in bending; one 30° ply the off-axis
  moduli of {cite:t}`jones1999`; and a $[0/45/-45/90]_s$ stack the quasi-isotropic
  constants $E = (U_1^2 - U_4^2)/U_1$, $\nu = U_4/U_1$, $G = U_5$ of
  {cite:t}`tsai1968`.
- **Published example (R3.15).** {cite:t}`kaw2006` cools a $[0/90/0]$ laminate of
  T300/5208 (his graphite/epoxy; the same card) with 5 mm plies by 75 K and
  prints the mid-plane strains to ten figures.
- **Independent routes.** $\mathbf{Q}$ as the inverse of the plane stress block of
  the 3D compliance; $\bar{\mathbf{Q}}$ by the Reuter matrix (R2.5) against the
  invariant form (R2.10) at 37 angles from −90° to 90°, and against the plane
  stress condensation of the rotated 3D stiffness (R1.14); the 3D rotations
  against the identity $\mathbf{T}_\varepsilon^{-1} = \mathbf{T}_\sigma^\mathsf{T}$.

## Results

```{include} measured/V1.md
```

Errors are relative, max|computed − reference| / max|reference|. Every
closed-form check agrees to round-off: these are algebraic identities, so the
tolerances only guard against a regression. The published strains agree to the ten
figures Kaw prints.

## Limits

The checks are exact identities; they do not test the material data in the
default library, which comes from the sources its cards cite.
