# V4 · Failure criteria

## Scope

Checks the single-state failure criteria of [R9](../r/R9_failure.md): maximum
stress, maximum strain, Tsai–Hill, Tsai–Wu with both closures, Hashin in plane stress and 3D,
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

- **Maximum strain.** A stress that causes one strain alone, equal to one of the nine
  allowables of (R9.18), must give an index of 1 (with $\varepsilon_3$ checked). The
  elastic constants are $E_1, E_2, E_3 = 140, 10, 9$ GPa, $\nu_{12}, \nu_{23}, \nu_{13} =
  0.3, 0.4, 0.28$ and $G_{12}, G_{23}, G_{13} = 5, 3.4, 4.5$ GPa, all different. The
  published case is {cite:t}`kaw2006`, Section 2.8, in the worked example of his
  [course notes](https://kaw.eng.usf.edu/compositesOCW/WorkedOutExamples/Section%202.8%20Strength%20Failure%20Theories%20of%20Angle%20Lamina/Section2_8_worked_out_example_max_strain_PPT/Section2_8_max_strain_PPT.pdf):
  a 30° glass/epoxy lamina under $\sigma_x = 2S$, $\sigma_y = -3S$, $\tau_{xy} = 4S$
  fails at $S = 21.66$ MPa, in transverse compression. Without the Poisson strain it
  would be 22.63 MPa, so the case tells maximum strain from maximum stress.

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
parabolic refinement (R9.13), and Kaw's values the figures he prints (four for the
lamina, ten for the first-ply failure loads); every other check agrees to round-off.

## Limits

These checks fix each criterion to its definition. They cannot say which
criterion predicts failure best for a given material; that is a matter of test
data, such as the World-Wide Failure Exercise, which this package does not
reproduce.
