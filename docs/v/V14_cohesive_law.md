# V14 · Cohesive law of a ply interface

## Scope

Checks the traction, damage and tangent of the cohesive law derived in
[R18](../r/R18_cohesive_law.md).

## Method

- **Energy.** Separate the interface at eleven fixed mode ratios and integrate the traction. The work
  must equal the Benzeggagh–Kenane toughness (R14.10). Three sets of toughness are used, with exponents of
  0.8, 1.12 and 2.1.
- **Pure modes.** {cite:t}`harper2015` give the strengths, 45 and 75 MPa, and the toughnesses, 212.5 and
  1150 J/m², of a carbon/epoxy interface (their Table 1). The law must peak at those strengths and separate at $2G_c/\sigma$.
- **Onset.** The traction at onset must give an index of 1 in the package's own delamination criterion.
- **Tangent.** Central differences of the traction, with a step of 10⁻¹² m, at 2000 random separations, half of them with
  damage from before.
- **Change of mode.** Open the interface to a given damage, close it, then slide it apart. The work
  must be the mean of the two toughnesses weighted by the share spent in each mode (R18.9).

## Results

```{include} measured/V14.md
```

## Reading the results

- **Round-off everywhere but the tangent,** whose error is that of the finite differences. The
  traction is piecewise linear at a fixed mode ratio, so the trapezoidal rule integrates it exactly.
- **What this shows.** The law returns the constants it is given, at every mode ratio. It does not show that
  the constants, or a bilinear shape, suit a material.

## Limits

All checks are at one point. No measured load of a delaminating specimen is predicted, since that needs cohesive elements.
After a change through a mixed ratio the energy departs from the weighted mean, by up to 27 % with these
constants: see [R18](../r/R18_cohesive_law.md) Section 6.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
