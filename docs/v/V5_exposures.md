# V5 · Array exposures and their gradients

## Scope

Checks the array exposures, the envelope and the exposure gradients of
[R9](../r/R9_failure.md) (Sections 3.1, 3.8 and 3.9).

## Method

Eight general 3D stress states, with every component non-zero and different modes
governing, are evaluated with the strengths of V4's Puck checks.

- **Regression.** The four exposures, the modes and the Puck fracture angles
  against values stored from the 1d-fem ply failure module (main branch,
  2026-11-05), from which this module came. This guards against a change in
  behaviour; it is not an independent check of correctness.
- **Independent computations.** Each array function against the single-state
  criterion of V4: Tsai–Wu exposure against the inverse strength ratio for three
  interactions, maximum stress and maximum strain against their indices, and Hashin's tension modes
  against the square root of their indices.
- **Homogeneity.** Every exposure, scaled by 3 with the load (R9.1), and Euler's
  identity $\partial f/\partial\boldsymbol\sigma'\cdot\boldsymbol\sigma' = f$ (R9.14)
  for all four gradients, and for maximum strain.
- **Finite differences.** The Tsai–Wu, maximum strain and Puck gradients against central
  differences of the exposure with a relative step of $10^{-6}$; for Puck, only the
  states at least 0.1 % from a mode switch.

## Results

```{include} measured/V5.md
```

The finite-difference errors are those of the differences themselves, about
$h^2$ in truncation plus $\epsilon/h$ in round-off. The Puck gradient is evaluated
at an angle refined by Newton steps; without them its error would be about
$2\times10^{-4}$.

## Limits

The gradients are not checked across a switch of mode, sign or fracture plane,
where they are not defined (R9 Section 6, item 6).
