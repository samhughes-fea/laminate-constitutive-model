# 11 · Moisture through the thickness, and cure shrinkage

A `HygrothermalState` varies linearly through the laminate. Moisture soaking in from
one face does not, and cure shrinkage is not a temperature or a moisture change at
all. This example describes both with a `ThroughThicknessProfile`: a polynomial in
each ply, plus an eigenstrain. A symmetric cross-ply, wetted on one face, warps
while the moisture is uneven and goes flat again once it is soaked through.

![Moisture profiles, curvature against time, and residual transverse stress of a cross-ply wetted on one face](figures/through_thickness_profiles.png)

## The model

| Item | Value |
|---|---|
| Laminate | T300/5208 $[0/90]_{2s}$, 8 plies of 0.25 mm |
| Cool-down | $\Delta T = -150$ K, uniform |
| Cure shrinkage | 0.1 % across the fibres and through the thickness, none along them (illustrative) |
| Moisture | top face held at 1 % by mass, bottom face sealed; Fick's law with $D = 10^{-13}$ m²/s (illustrative) |
| Theory | CLPT, linear elastic, no relaxation |

```bash
python examples/11_through_thickness_profiles/through_thickness_profiles.py
```

## Walkthrough

`ThroughThicknessProfile.per_ply` takes one entry per ply, bottom to top. A number is
uniform in the ply; a sequence holds coefficients of powers of $\zeta$, which runs
from −1 at the bottom of the ply to +1 at its top. The eigenstrain is a 6-vector in
material axes. Profiles add, and go wherever a `HygrothermalState` goes:

```python
cool = ThroughThicknessProfile.per_ply(temperature=[-150.0] * 8)
cure = ThroughThicknessProfile.per_ply(eigenstrain=[[0, -0.001, -0.001, 0, 0, 0]] * 8)
wet = ThroughThicknessProfile.per_ply(moisture=fits)      # [c0, c1, c2] in each ply
eps0, kappa = solve_strains(laminate, state=cool + cure + wet)
```

There is no callable form, so `fit_plies` turns Fick's series into a quadratic in each
ply. It projects onto Legendre polynomials rather than fitting points. The projection
keeps $\int c\,\mathrm{d}z$ and $\int c\,z\,\mathrm{d}z$ of every ply, which is all
that $\mathbf{N}^{ht}$ and $\mathbf{M}^{ht}$ use, so the resultants and the curvature
are those of the exact field at any degree from 1 up. The degree only matters for the
stress at a point.

## Reading the figure

- **The warp comes and goes (middle).** The largest curvatures are
  $\kappa_y$ = 0.36 1/m after 36 days and $\kappa_x$ = 0.11 1/m after about 40. The
  outer plies are at 0°, so the plate is more flexible in bending about x, and
  $\kappa_y$ is the larger. Uniform moisture in a symmetric laminate has no moment,
  so both fall to zero as it soaks through. The cool-down and the cure shrinkage are
  symmetric and add no curvature.
- **Cure shrinkage adds to the cool-down (right).** The transverse stress goes from
  32 MPa to 41 MPa, just over the ply's $Y_t$ of 40 MPa. This is a linear elastic
  estimate: a real matrix relaxes some of it.
- **Moisture relieves it, unevenly.** After 40 days the wet face is at −15 MPa, while
  the plies near the dry face still carry up to 39 MPa.

**Reference check.** $\mathbf{N}^{ht}$ and $\mathbf{M}^{ht}$ of the per-ply profile
match Fick's series integrated term by term, at 10, 40 and 150 days, to round-off.

The derivation is in [R7](../../docs/r/R7_hygrothermal.md), Section 3.6.
