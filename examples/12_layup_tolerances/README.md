# 12 · Layup tolerances from the derivatives

A symmetric laminate comes out of the oven flat only if its layup is exactly
symmetric. Real plies are laid within a degree or so, and their thickness varies.
This example uses the layup derivatives to say how much warp each error causes, and
checks the spread they predict against a Monte Carlo of random layups.

![Curvature per degree of misalignment of each ply, and the spread of the twist for random misalignment](figures/layup_tolerances.png)

## The model

| Item | Value |
|---|---|
| Laminate | T300/5208 $[0/45/{-45}/90]_s$, 8 plies of 0.125 mm |
| Cool-down | $\Delta T = -150$ K, uniform |
| Tolerances | every ply independent: angle 1° and thickness 2 %, one standard deviation (illustrative) |
| Monte Carlo | 4000 random layups, angle errors only |

```bash
python examples/12_layup_tolerances/layup_tolerances.py
```

## Walkthrough

The free shape $\mathbf{x} = [\boldsymbol\varepsilon^0; \boldsymbol\kappa]$ solves
$\mathbf{ABD}\,\mathbf{x} = \mathbf{R}$, with $\mathbf{R}$ the free resultants.
Differentiating with respect to any layup parameter $p$ gives

$$\frac{\mathrm{d}\mathbf{x}}{\mathrm{d}p} = \mathbf{ABD}^{-1}\left(\frac{\mathrm{d}\mathbf{R}}{\mathrm{d}p} - \frac{\mathrm{d}\mathbf{ABD}}{\mathrm{d}p}\,\mathbf{x}\right).$$

The package gives both derivatives for every ply in one call each:

```python
d_abd_angle, d_abd_thickness = abd_derivatives(laminate)                    # (n, 6, 6)
d_R_angle, d_R_thickness = free_resultant_derivatives(laminate, state)      # (n, 6)
d_x_angle = np.linalg.solve(abd, (d_R_angle - d_abd_angle @ x).T).T         # per degree
```

Angle derivatives are **per degree**. A thickness derivative holds the mid-plane fixed
unless `fixed_surface` says `"bottom"` or `"top"`; the free curvature does not depend
on that choice, but $\boldsymbol\varepsilon^0$, $\mathbf{B}$ and $\mathbf{D}$ do.

## Reading the figure

- **The outer 0° plies set the twist (left).** One of them laid 1° off twists the
  plate by 0.035 1/m. A pair of plies turned the same way cancels, which is why the
  bars of mirrored plies are equal and opposite: turning both keeps the symmetry.
- **The middle plies hardly matter.** They have almost no lever arm.
- **First order is enough here (right).** With every ply laid to 1°, the derivatives
  give a standard deviation of 0.050 1/m in twist, and 4000 rebuilt laminates give
  0.049. The derivatives need one evaluation, not 4000.
- **Thickness matters too.** A 2 % scatter gives 0.027 1/m in twist and
  0.032 1/m in $\kappa_y$ (printed by the script).

**Reference check.** Making every ply thicker by the same factor divides the free
curvature by that factor, so $\sum_k t_k\,\partial\boldsymbol\kappa/\partial t_k =
-\boldsymbol\kappa$ exactly. The derivatives of an unsymmetric laminate with four
different thicknesses satisfy it to round-off.

The derivation is in [R12](../../docs/r/R12_layup_derivatives.md).
