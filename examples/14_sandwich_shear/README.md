# 14 · Transverse shear of a sandwich plate

First-order shear theory needs a shear correction factor, and the usual 5/6 is for a
homogeneous section. In a sandwich the stiff faces carry almost none of the shear force but
make up most of $\sum\bar{\mathbf{Q}}_s h$, so 5/6 makes the plate far too stiff. This
example compares it with the factor from equilibrium, against Pagano's exact solution.

![Shear stiffness against core thickness, and centre deflection against span ratio relative to the exact solution](figures/sandwich_shear.png)

## The model

| Item | Value |
|---|---|
| Faces | T300/5208 at 0°, 1 mm each |
| Core | isotropic foam, $E$ = 105 MPa, $\nu$ = 0.31 (illustrative), 1 to 60 mm; 20 mm in the plate |
| Plate | square, simply supported, sinusoidal pressure, $a/h$ = 4 to 100 |
| Exact solution | `PaganoPlate`; the theories through `NavierPlate` |

```bash
python examples/14_sandwich_shear/sandwich_shear.py
```

## Walkthrough

A core is a ply like any other. The library has no core cards, so define one:

```python
foam = MaterialCard("foam core", ElasticProperties3D.isotropic(105e6, 0.31), None)
sandwich = Laminate([Ply(face, 1e-3), Ply(foam, 20e-3), Ply(face, 1e-3)])
A_s = FSDTModel("equilibrium").transverse_shear_matrix(sandwich)
```

`"equilibrium"` works out the shear stress that balances the bending stress, and picks
the stiffness that stores the same energy ([R4](../../docs/r/R4_generalised_fsdt.md),
R4.13). It gives a separate factor in each direction, which
`equilibrium_shear_correction` returns as $(k_{yz}, k_{xz})$. For one material at one
angle both are 5/6 again.

## Reading the figure

- **Shear stiffness (left).** With 5/6 the stiffness barely changes with the core,
  because it is the faces' own. The equilibrium value follows the classical
  $G_c d^2/t_c$ closely once the core is thicker than a few millimetres.
- **At 20 mm** $A_{xz}$ is 0.885 MN/m; 5/6 gives 12.6, which is 14 times too much. The
  factors are $k_{xz}$ = 0.058 and $k_{yz}$ = 0.108.
- **Deflection (right).** The table gives deflection over the exact value.

| $a/h$ | CLPT | FSDT, 5/6 | FSDT, equilibrium | RZT |
|---|---|---|---|---|
| 4 | 0.03 | 0.12 | 1.04 | 1.02 |
| 10 | 0.12 | 0.20 | 1.01 | 1.00 |
| 20 | 0.33 | 0.38 | 1.00 | 1.00 |
| 50 | 0.74 | 0.76 | 1.00 | 1.00 |
| 100 | 0.92 | 0.92 | 1.00 | 1.00 |

Even at a span of 50 thicknesses, 5/6 underestimates the deflection by a quarter. The
refined zig-zag theory needs no factor, but it adds two fields per node; the
equilibrium factor gives nearly the same deflection with the usual six.

The factor corrects the stiffness, not the stress: the shear stress FSDT recovers is
still constant in each ply.

**Reference checks.** The shear stiffness matches the energy of the shear stress in a
three-layer section integrated by hand, to round-off. The deflection is within 1 % of
Pagano's for $a/h \ge 10$.
