# 05 · Thermal warping of an unsymmetric laminate

An unsymmetric laminate cured flat does not stay flat when it cools. This example
cools a $[0_4/90_4]$ cross-ply from its cure temperature and shows the saddle it
takes. It compares that with a symmetric stack of the same plies, which stays
flat, and then adds absorbed moisture, which swells the matrix and works against
the thermal shrinkage.

![Saddle shape of the cooled [0₄/90₄] plate, and its curvature against moisture uptake](figures/thermal_warping.png)

## The model

| Item | Value |
|---|---|
| Laminates | T300/5208 $[0_4/90_4]$ and $[0_2/90_2]_s$, 8 plies of 0.125 mm |
| Environment | $\Delta T = -150$ K (cure to room temperature), then 0 to 0.8 % moisture by mass |
| Expansion | $\alpha_1 = 0.02\times10^{-6}$, $\alpha_2 = 22.5\times10^{-6}$ 1/K, $\beta_2 = 0.6$ per unit moisture (the library card) |
| Theory | CLPT, linear: the free-edge saddle, not the large-deflection cylinder |

```bash
python examples/05_thermal_warping/thermal_warping.py
```

## Walkthrough

A `HygrothermalState` describes the change in temperature and moisture.
`solve_strains` with no applied load returns the free mid-plane strain and
curvature: the shape the laminate takes when nothing holds it.

```python
state = HygrothermalState(delta_temperature=-150.0, delta_moisture=0.005)
eps0, kappa = solve_strains(laminate, state=state)
```

Internally the `HygrothermalEngine` builds the equivalent thermal resultants
$N_T$ and $M_T$ ([R7](../../docs/r/R7_hygrothermal.md)), and the ABD matrix is
solved against them. A symmetric laminate has $M_T = 0$ and $B = 0$, so it
shrinks in plane without bending.

## Reading the figure

| Case | κx [1/m] | κy [1/m] |
|---|---|---|
| $[0_4/90_4]$, dry | −2.55 | +2.55 |
| $[0_4/90_4]$, 0.5 % moisture | −0.28 | +0.28 |
| $[0_2/90_2]_s$, dry | 0 | 0 |

- **A saddle, with equal and opposite curvatures.** The 0° half shrinks across
  the fibres along y, and the 90° half shrinks along x. Each bends the plate its
  own way, so $\kappa_x = -\kappa_y$, with a radius of 392 mm. On a 150 mm plate
  the edge midpoints move 7.2 mm up and down.
- **The symmetric stack is flat** to round-off, with the same plies and the same
  cool-down.
- **Moisture cancels the warp at 0.56 %.** Swelling across the fibres
  ($\beta_2\,\Delta m$) offsets the thermal shrinkage ($\alpha_2\,\Delta T$).
  This is why unsymmetric parts measured straight from the autoclave and after
  conditioning can differ.

Real thin unsymmetric plates snap to one of two nearly cylindrical shapes
instead of a saddle. That is a large-deflection effect, outside linear CLPT and
this package.

**The same coupling under load.** The script also pulls both laminates with
$N_x$ = 100 N/mm at room temperature, through the compliance
`laminate_compliance(lam)` $= [ABD]^{-1} = [[a, b], [b^T, d]]$. The symmetric stack
has $b = 0$ and stretches 1040 µε. The unsymmetric one bends as well,
$\kappa_x$ = 6.9 1/m, and stretches 2590 µε: when it is free to curl, its tensile
compliance $a_{11}$ is 2.5 times $1/A_{11}$, because $a = (A - B D^{-1} B)^{-1}$,
not $A^{-1}$. A coupon of an unsymmetric laminate held flat by its grips behaves
closer to $A$ alone, so it reads a stiffer modulus than the free plate has. The script checks the $a$ block
against that formula.

**Reference check.** $\kappa_x$ and $-\kappa_y$ of $[0_4/90_4]$ match the closed
form of a two-layer cross-ply, from $Q$ (R1.17) and the free strains, to round-off.
