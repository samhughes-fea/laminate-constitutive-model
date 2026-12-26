# 15 · A material given by its 6 × 6 stiffness

Nine engineering constants describe an orthotropic ply. A homogenised block of plies,
a fabric with skewed tows or a measured stiffness can have more independent terms.
`AnisotropicProperties3D` takes the 6 × 6 matrix itself. This example smears a
repeating $[0/30]$ block into one such material and compares it with the plies.

![Shear coupling of the block against its angle, and the bending error of the smeared material against the number of repeats](figures/general_stiffness.png)

## The model

| Item | Value |
|---|---|
| Block | T300/5208 $[0/30]$, plies of 0.125 mm |
| Smearing | every ply shares the in-plane strains and the out-of-plane stresses |
| Comparison | the plies one by one, and an orthotropic card with the block's own moduli |

```bash
python examples/15_general_stiffness/general_stiffness.py
```

## Walkthrough

Build the law from the matrix and put it on a card like any other:

```python
law = AnisotropicProperties3D(C)                        # 6 x 6, order [11, 22, 33, 23, 13, 12]
block = MaterialCard("smeared [0/30]", law, None)       # no strengths, see below
laminate = Laminate([Ply(block, 3.0e-3, angle=15.0)])
```

`is_orthotropic(C)` is false here and `is_monoclinic_z(C)` true: $C_{16}$, $C_{26}$,
$C_{36}$ and $C_{45}$ are not zero, but nothing couples in-plane and transverse shear.
A `Ply` needs that, because plate theory treats the two separately. The script tilts
the block out of the laminate plane to show the `ValueError` a `Ply` raises otherwise.
The full matrix can still be used directly.

The card has no strengths on purpose. A criterion reads strengths in the axes of `C`,
and those of a block are not the ply's. For failure, model the plies; for a turned
orthotropic ply, turn the `Ply`, not its `C`.

## Reading the figure

- **The coupling is real (left).** Pulled along x, the block shears by 1.04 times its
  extension at 0°. The smeared material gives the same at every angle. The
  orthotropic card has the block's $E_x$, $E_y$, $G_{xy}$ and $\nu_{xy}$ and gives no
  shear at 0°.
- **Bending needs repeats (right).** The smeared material does not know which ply is
  outside. Its bending stiffness is 69 % off for a single block, 2.6 % for four and
  0.6 % for eight, and the error falls with the square of the number of repeats.

**Reference check.** The membrane stiffness $\mathbf{A}$ of the smeared material equals
that of the plies to round-off, whatever the number of repeats.

The plane-stress reduction of a general stiffness is in
[R1](../../docs/r/R1_materials.md), Section 3.9.
