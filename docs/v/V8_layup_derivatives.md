# V8 · Layup derivatives

## Scope

Checks the derivatives with respect to ply angle and ply thickness of
[R12](../r/R12_layup_derivatives.md): the rotated ply stiffness, the ABD matrix, the
free resultants and the transverse shear stiffness.

## Method

- **Closed form.** $\mathrm{d}\bar{\mathbf{Q}}/\mathrm{d}\theta$ at seven angles from
  −75° to 130° against the derivative of the invariant form (R12.7), which the code
  does not use.
- **Central differences.** Each laminate quantity is evaluated again with one ply
  changed, by $\pm 10^{-2}$° in angle or $\pm 10^{-4}t_k$ in thickness, for every ply
  in turn. Thickness derivatives are checked with the mid-plane, the bottom face and the
  top face held fixed. The stacks are a symmetric $[0/45/{-45}/90]_s$, an offset
  carbon and glass hybrid, an offset $[0/90/45]$ skin, a stack with plies of a
  monoclinic $\mathbf{C}$ and, for the transverse shear, a foam-core sandwich. The free
  resultants are checked for linear temperature and moisture fields and, on the hybrid,
  for a per-ply profile of degree up to 3 with an eigenstrain.
- **Scaling law.** Making every ply thicker by the same factor divides the free
  curvature of a laminate by it, so by Euler's theorem
  $\sum_k t_k\,\partial\boldsymbol\kappa/\partial t_k = -\boldsymbol\kappa$ exactly.
  [Example 12](../examples/12_layup_tolerances.md) checks it for an unsymmetric laminate
  with four different thicknesses, through the derivatives of both ABD and the free
  resultants.

## Results

```{include} measured/V8.md
```

Errors are relative to the largest entry of the block (A, B, D, **N**, **M** or
$\mathbf{A}_s$) over every ply, because single entries can be exactly zero. The errors
of $10^{-8}$ to $10^{-7}$ in the angle rows and below in the thickness rows are those of
the central differences, whose truncation error is second order in the step. The two
exact checks agree to round-off.

## Limits

A central difference confirms that a derivative belongs to the function in this package,
not that the function is right; [V1](V1_ply_laminate.md) to [V3](V3_hygrothermal.md) check
the functions. The zig-zag and layerwise section matrices have no layup derivatives.
