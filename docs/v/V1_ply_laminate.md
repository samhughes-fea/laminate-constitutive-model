# V1 · Ply and laminate closed forms

## Scope

Checks the material stiffness and rotations of [R1](../r/R1_materials.md), the ply
stiffness of [R2](../r/R2_ply_stiffness.md) and the ABD matrix of
[R3](../r/R3_clpt_abd.md) against closed forms and against independent routes to
the same matrix.

## Method

The material is T300/5208 from the default library. Every check compares two ways
of computing the same matrix:

- **Closed forms.** $\mathbf{Q}$ from the engineering constants (R1.17); the ABD
  of one ply, $\mathbf{A} = \mathbf{Q}h$, $\mathbf{B} = \mathbf{0}$,
  $\mathbf{D} = \mathbf{Q}h^3/12$; the coupling of a $[0/90]$ pair,
  $B_{11} = (Q_{22} - Q_{11})h_k^2/2$; and the parallel-axis rule for an offset,
  which the code does not use (it integrates about the reference surface).
- **Independent routes.** $\mathbf{Q}$ as the inverse of the plane stress block of
  the 3D compliance; $\bar{\mathbf{Q}}$ by the Reuter matrix (R2.5) against the
  invariant form (R2.10) at 37 angles from −90° to 90°, and against the plane
  stress condensation of the rotated 3D stiffness (R1.14); the 3D rotations
  against the identity $\mathbf{T}_\varepsilon^{-1} = \mathbf{T}_\sigma^\mathsf{T}$.

## Results

```{include} measured/V1.md
```

Errors are relative, max|computed − reference| / max|reference|. Every check
agrees to round-off: these are algebraic identities, so the tolerances only guard
against a regression.

## Limits

The checks are exact identities; they do not test the material data in the
default library, which comes from the sources its cards cite.
