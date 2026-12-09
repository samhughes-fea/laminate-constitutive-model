# 02 · Directional stiffness: polar plots

A laminate's in-plane stiffness depends on the loading direction, and the
stacking sequence controls how. This example plots Ex, Gxy and νxy against
direction for four stacks. It then shows where the shapes come from, the ply
stiffness against angle written with the stiffness invariants, and what the
membrane constants miss: the bending stiffness, which depends on where each ply
sits.

![Polar plots of Ex, Gxy and νxy for four stacks; Q̄ against ply angle; membrane and flexural Ex](figures/stiffness_polars.png)

## The model

| Item | Value |
|---|---|
| Stacks | [0]8, [0/90]2s, [0/45/-45/90]s, [±45]2s; T300/5208, 0.125 mm plies |
| Directions | 0° to 360° in 2.5° steps |

```bash
python examples/02_stiffness_polars/stiffness_polars.py
```

## Walkthrough

Loading at angle φ is the same as rotating every ply by -φ, so the script
rebuilds the laminate for each direction and reads the effective constants with
`membrane_constants`, which inverts the A matrix:

```python
c = membrane_constants(Laminate.from_angles(card, [a - phi for a in angles], ply_t))
c.Ex, c.Gxy, c.nu_xy     # 1 / (h a11), 1 / (h a66), -a12 / a11 with a = A^-1
```

`bending_constants` does the same with the bending compliance, giving the
flexural modulus $E_x^f = 12 / (h^3 d_{11})$.

The ply stiffness in laminate axes, $\bar Q(\theta)$, can be written as five
invariants plus $\cos 2\theta$ and $\cos 4\theta$ terms:

```python
U1, U2, U3, U4, U5 = stiffness_invariants(Q)
Qbar = q_bar_from_invariants(Q, theta)   # equal to transform_reduced_stiffness(Q, theta)
```

`Ply` builds $\bar Q$ with the Reuter-matrix rotation, and `integrate_abd` sums
the plies. No mesh is needed: this is the laminate-level part of the package
that every element uses.

## Reading the figure

| Stack | Ex at 0° [GPa] | Ex at 45° [GPa] | Gxy at 0° [GPa] | νxy at 0° | Flexural Ex [GPa] |
|---|---|---|---|---|---|
| [0]8 | 181.0 | 16.7 | 7.2 | 0.28 | 181.0 |
| [0/90]2s | 96.0 | 25.1 | 7.2 | 0.03 | 128.1 |
| [0/45/-45/90]s | 69.7 | 69.7 | 26.9 | 0.30 | 116.6 |
| [±45]2s | 25.1 | 96.0 | 46.6 | 0.75 | 24.7 |

- **The quasi-isotropic stack is a circle** in all three plots: its in-plane
  stiffness is the same in every direction.
- **Cross-ply and ±45 are the same laminate rotated by 45°.** [0/90]2s has
  Ex = 96 GPa along the fibres and 25 GPa at 45°. [±45]2s is the reverse, which
  is why it is used in shear webs and torsion skins.
- **[±45]2s has νxy = 0.75**, well above the isotropic limit of 0.5. This is
  allowed for orthotropic materials and is a well-known ±45 result.
- **$\bar Q_{11}$ swings about $U_1$ = 76 GPa.** $U_1$ is its mean over all angles,
  and also the A11/h of any quasi-isotropic stack, which is why that stack is a
  circle. $\bar Q_{16}$ is zero only at 0° and 90°: off-axis plies couple
  extension and shear, and balanced ±θ pairs cancel it.
- **Bending is not membrane.** $[0/90]_{2s}$ and the quasi-isotropic stack both
  have 0° plies on the outside, so their flexural $E_x$ (128 and 117 GPa) is well
  above their membrane $E_x$ (96 and 70 GPa). Moving the 0° plies to the middle
  would do the opposite.

**Reference check.** The quasi-isotropic $E_x$ is the same at every angle to
round-off, and $\bar Q$ from the invariants equals $\bar Q$ from the rotation at
every angle.
