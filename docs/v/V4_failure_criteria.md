# V4 · Failure criteria

## Scope

Checks the single-state failure criteria of [R9](../r/R9_failure.md): maximum
stress, Tsai–Hill, Tsai–Wu with both closures, Hashin in plane stress and 3D,
delamination onset and Puck.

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

## Results

```{include} measured/V4.md
```

The Puck mode C exposure and angle carry the error of the 1° search and its
parabolic refinement (R9.13); every other check agrees to round-off.

## Limits

These checks fix each criterion to its definition. They cannot say which
criterion predicts failure best for a given material; that is a matter of test
data, such as the World-Wide Failure Exercise, which this package does not
reproduce.
