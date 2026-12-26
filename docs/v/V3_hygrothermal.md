# V3 · Hygrothermal resultants and temperature tables

## Scope

Checks the free strains, resultants, per-ply profiles and temperature interpolation of
[R7](../r/R7_hygrothermal.md).

## Method

- **Closed forms.** The rotated expansion coefficients at 30° against (R7.3); a
  free single ply under a uniform change, whose solved response must be
  $\boldsymbol\varepsilon^0 = \boldsymbol\alpha\Delta T$ with no curvature (R7.8);
  a symmetric $[0/90]_s$ laminate under a uniform change, which has no moment; and
  a two-card temperature table, whose interpolated constants at a quarter of the
  interval must follow (R7.10).
- **Full expansion tensor.** An orthotropic expansion rotated by 35° into a full
  6-vector, with its $\alpha_{12}$ and $\beta_{12}$, laid at −20° must give the
  3D free strain of the orthotropic ply at 15° (R7.2); and with an isotropic
  stiffness, so that $\bar{\mathbf{Q}}$ does not depend on the angle, a
  $[0/45/{-60}/90]$ laminate of the rotated tensor must give the
  $\mathbf{N}^{ht}$ and $\mathbf{M}^{ht}$ of the orthotropic plies turned by 30°
  (R7.3).
- **Per-ply profiles (R7.13).** On a $[0/45/90/{-30}]$ laminate with an offset of
  0.8 mm: a linear state written as a profile against the state itself, a quadratic
  $\Delta T$ in each ply against its integrals by hand, and an eigenstrain
  $\boldsymbol\alpha\Delta T$ against the temperature change $\Delta T$. In
  [example 11](../examples/11_through_thickness_profiles.md) moisture enters a cross-ply
  from one face; the resultants of a quadratic fitted in each ply are compared with
  Fick's series integrated term by term at 10, 40 and 150 days. The fit is a Legendre
  projection, which keeps the two integrals the resultants need, so it adds no error.
- **Numerical integration.** $\mathbf{N}^{ht}$ and $\mathbf{M}^{ht}$ of a
  $[0/45/90/{-30}]$ laminate with temperature and moisture gradients, from the
  closed-form sums (R7.7), against the trapezoidal rule on 401 points per ply of
  $\int\bar{\mathbf{Q}}\boldsymbol\varepsilon^{ht}\,\mathrm{d}z$ and
  $\int\bar{\mathbf{Q}}\boldsymbol\varepsilon^{ht}z\,\mathrm{d}z$, without and with
  an offset of 0.8 mm.

## Results

```{include} measured/V3.md
```

The integrand of $\mathbf{N}^{ht}$ is linear in $z$, so the trapezoidal rule is
exact and the error is round-off. That of $\mathbf{M}^{ht}$ is quadratic, so the
rule's own error, a few times $10^{-7}$ on 401 points, is what the check measures; the
closed form has no truncation error.

## Limits

The checks cover fields that are polynomial in each ply, the only ones R7 takes. How well
a polynomial represents some other field at a point is up to the caller's fit; example 11
checks its resultants, not its pointwise values. There is no comparison with a published
result for a profile.
