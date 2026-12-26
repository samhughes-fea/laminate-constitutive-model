# V12 · Stresses round a circular hole

## Scope

Checks the in-plane solution and the interlaminar stresses at the edge of a circular hole, as derived in
[R16](../r/R16_hole.md). The free edge itself is checked in [V9](V9_free_edge.md).

## Method

- **Published case.** {cite:t}`raju1982` analysed [0/90]s and [90/0]s laminates with a hole of radius 20 plies, 5
  laminate thicknesses, under tension along $x$. They give the interlaminar stresses 0.002 plies from the
  hole from two methods: three-dimensional finite elements, and finite elements of a straight edge under the hoop
  strain at each angle. The second is the approximation of R16, by another method. Both were read off their plots
  (Figs 12 and 13), to about 0.01 in $\sigma_z$ and 0.03 in $\tau_{z\theta}$, over the gross stress.
- **Kirsch.** A quasi-isotropic laminate must give the resultants of an isotropic plate.

## Results

```{include} measured/V12.md
```

## Reading the results

- **Against the straight-edge estimates** the agreement is that of reading the plots.
- **Against three dimensions** the difference is that of the straight-edge approximation. The largest shear, at 75°, is 1.81
  here and 1.62 in three dimensions.
- **At 90° in [0/90]s** $\sigma_z$ is 0.21 here and 0.065 in three dimensions. This point is left out of the
  table and is a limit of the method (R16, Section 6). In [90/0]s it is 0.10 in both.
- **Away from the edge**, their Figs 8 to 10 agree with $\tau_{z\theta}$ at 45° but not with $\sigma_z$ and $\tau_{zr}$ at
  90°, which have the opposite sign from a quarter of a ply inwards.

## Limits

One radius, one material and two cross-ply laminates are compared. No measured onset load is.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
