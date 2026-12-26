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
- **Published lamina.** {cite:t}`kaw2006` loads a 60° T300/5208 lamina by
  $\sigma_x = 2S$, $\sigma_y = -3S$, $\tau_{xy} = 4S$ and prints the largest $S$: 16.33 MPa
  for maximum stress, 10.94 MPa for Tsai–Hill with the tensile strengths throughout and
  16.06 MPa with the strengths chosen by the sign of the stress, the form of (R9.5).
  He also gives the lamina's shear strengths by maximum stress, 136.0 MPa for positive
  and 46.19 MPa for negative shear.
- **Published Hashin envelope.** {cite:t}`davila2003` draw the envelope of Hashin's 1980
  matrix modes for E-glass/LY556 in the $\sigma_2$–$\tau_{12}$ plane (their Figure 11),
  with $Y_c = 138$, $S_{12} = 61$ and $S_{23} = 0.378\,Y_c$ MPa. The matrix mode exposure
  must be 1 at eight points read from the curve.
- **Published Puck states.** {cite:t}`wirawan2024` tabulate the exposure and the fracture
  plane of three 3D stress states of IM7/8552, one with two nearly equal maxima over
  $\theta$ and one with its plane close to 90°. The check uses
  $p_{\perp\parallel}^+ = 0.35$ and $p_{\perp\parallel}^- = p_{\perp\perp} = 0.30$.
- **Measured shear strength under compression.** {cite:t}`lideng2020` test pultruded
  carbon/vinyl ester double-notch specimens under a clamping stress and give the normal
  and shear stress at failure, with the clamp's friction taken out by a finite element
  model (their Table 4). Five of the seven states are in compression, from 0.9 to
  26.4 MPa. $S_{13} = 34.98$ MPa and $\eta = 0.55$ come from the first and last, and
  (R9.21) then predicts the three between.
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
prints. The other published values agree to the figures printed, or for Hashin to the
reading of the plot. The measured shear strengths are predicted 2 to 4 % high, which is
the departure of the tests from a straight line. The remaining checks agree to round-off.

Three points about the published cases:

- The Hashin envelope is drawn to $Y_t = 40$ MPa, while the table beside it says 36 MPa.
  The check uses 40 MPa, the value the curve shows; with 36 MPa the tension points
  would not lie on it.
- The published Hashin curve is of the matrix modes alone. The full criterion also has
  the fibre tension mode, which at $\sigma_1 = 0$ fails at $\tau_{12} = S_{12}$ and so cuts
  off the part of the curve above 61 MPa.
- Wirawan et al. allow a different $p_{\perp\perp}$ in tension and compression; this package
  has one. The exposure of their one state governed by tension on the plane does not
  change in the three figures they print for $p_{\perp\parallel}^+$ from 0.25 to 0.35 or
  $p_{\perp\perp}$ from 0.25 to 0.35.

## Limits

These checks fix each criterion to its definition and to other authors' evaluations of it. They cannot say which
criterion predicts failure best for a given material; that is a matter of test
data, such as the World-Wide Failure Exercise, which this package does not
reproduce.
