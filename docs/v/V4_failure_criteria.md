# V4 · Failure criteria

## Scope

Checks the single-state failure criteria of [R9](../r/R9_failure.md): maximum
stress, Tsai–Hill, Tsai–Wu with both closures, Hashin in plane stress and 3D,
delamination onset and Puck; and the first-ply failure load factor of a laminate
(R9.17).

## Method

The strengths are $X_t = 1500$, $X_c = 1200$, $Y_t = 40$, $Y_c = 200$,
$S_{12} = 70$, $Z_t = 45$, $Z_c = 210$, $S_{13} = 75$ and $S_{23} = 50$ MPa, all
different so that a swapped strength shows. The Puck checks use $Y_t = 50$ MPa and
$S_{23} = 80$ MPa, Puck's $R_{\perp\perp}^A$ for the default parameters.

- **Definitions.** Every criterion must give an index and a strength ratio of 1
  under each uniaxial strength, and an index of 1 at $R\boldsymbol\sigma'$ for a
  combined state (R9.1).
- **Closed forms.** The Hoffman and textbook interaction terms (R9.7), (R9.8);
  Tsai–Hill against its plane stress form; Hashin's matrix compression mode
  (R9.9); delamination onset with and without the compression weight (R9.10); and
  Puck in plane stress, where his paper gives closed forms: mode B under shear and
  small compression, and mode C under pure transverse compression, which fails at
  $\sigma_2 = -Y_c$ on the plane $\theta = \arccos\sqrt{R_{\perp\perp}^A/Y_c}$.
- **Measured shear strength under compression.** {cite:t}`lideng2020` test pultruded
  carbon/vinyl ester double-notch specimens under a clamping stress and give the normal
  and shear stress at failure, with the clamp's friction taken out by a finite element
  model (their Table 4). Five of the seven states are in compression, from 0.9 to
  26.4 MPa. $S_{13} = 34.98$ MPa and $\eta = 0.55$ come from the first and last, and
  (R9.20) then predicts the three between.
- **First-ply failure.** {cite:t}`kaw2006` finds the Tsai–Wu first-ply failure of
  a T300/5208 $[0/90/0]$ laminate with 5 mm plies, cooled by 75 K and then loaded
  by $N_x$: the 90° ply fails at $N_x = 4.278762324$ MN/m and the 0° plies would at
  10.99660719 MN/m, each the positive root of a quadratic in $N_x$. A second check
  compares the bisection of (R9.17) with that quadratic root at every ply of an
  unsymmetric laminate under a combined load and a temperature and moisture change.

## Results

```{include} measured/V4.md
```

The Puck mode C exposure and angle carry the error of the 1° search and its
parabolic refinement (R9.13), and Kaw's first-ply failure loads the ten figures he
prints. The measured shear strengths are predicted 2 to 4 % high, which is the
departure of the tests from a straight line. Every other check agrees to round-off.

## Limits

These checks fix each criterion to its definition. They cannot say which
criterion predicts failure best for a given material; that is a matter of test
data, such as the World-Wide Failure Exercise, which this package does not
reproduce.
