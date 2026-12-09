# 09 · Building a material card and rotating it in 3D

The other examples use the handbook cards of `create_default_library()`. A real
analysis brings its own material, usually known by its ply constants and
strengths. This example builds a card from those, registers it in a library, and
turns its full 3D stiffness into other axes: about the ply normal, and onto a
wall inclined in space, as a beam section with flanges and webs needs.

![The 3D stiffness of a ply against ply angle, and against the inclination of the wall it lies in](figures/material_card_3d.png)

## The model

| Item | Value |
|---|---|
| Card | Illustrative glass/epoxy: $E_1$ = 42, $E_2$ = 11, $G_{12} = G_{13}$ = 4.2, $G_{23}$ = 3.8 GPa, $\nu_{12}$ = 0.28; strengths and expansion coefficients |
| Out-of-plane constants | From `ElasticProperties3D.from_ply_constants`: $E_3 = E_2$, $\nu_{13} = \nu_{12}$, $\nu_{23} = E_2/(2G_{23}) - 1 = 0.447$ |
| Rotations | About the ply normal, −90° to 90°; a +45° ply in a wall turned about x from 0° (flange) to 90° (web) |

```bash
python examples/09_material_card_3d/material_card_3d.py
```

## Walkthrough

A card holds the elastic constants, strengths and expansion coefficients of one
ply material. When only the ply constants are known, `from_ply_constants` fills in
the out-of-plane ones for a transversely isotropic ply:

```python
card = MaterialCard(
    name="Example glass/epoxy",
    elastic=ElasticProperties3D.from_ply_constants(E1=42e9, E2=11e9, v12=0.28, G12=4.2e9, G13=4.2e9, G23=3.8e9),
    strength=StrengthProperties3D(Xt=1000e6, Xc=650e6, Yt=40e6, Yc=140e6, S12=60e6),
    hygrothermal=HygrothermalProperties(alpha1=6e-6, alpha2=30e-6),
)
library = create_default_library()
library.register(card)                     # DuplicateMaterialError if the name is taken
```

The 6 × 6 stiffness turns about the ply normal with `rotate_stiffness_3d`. For a
ply in a wall that is not the x–y plane, `ply_axes_3d` gives the ply's material
axes from its angle and the wall's two in-plane directions, and
`rotate_stiffness_to_axes` applies the Bond matrix ($T C T^T$) of that rotation:

```python
d2 = [0, cos(beta), sin(beta)]             # the wall's 90° direction
R = ply_axes_3d(45.0, [1, 0, 0], d2)       # material axes as columns, in beam axes
C_beam = rotate_stiffness_to_axes(C, R)
```

### Managing cards

A `MaterialLibrary` is looked up by name. `"name" in library` tests for a card,
`names()` lists them in registration order, and `remove(name)` deletes one. The
two mistakes that matter both raise. Registering a name that is taken raises
`DuplicateMaterialError` unless you pass `overwrite=True`, so an updated card never
replaces an old one by accident. Getting a name that is not there raises
`MaterialNotFoundError`, whose message lists the names that are, which catches a
misspelt grade:

```python
library.register(updated_card, overwrite=True)   # replace on purpose
library.get("Example glass/epxoy")              # MaterialNotFoundError: ... Available: T300/5208, ...
```

Code that only reads cards can take any `MaterialRepository` rather than a
`MaterialLibrary`. The script defines `TestedCards`, a read-only repository standing
in for a lab's materials database: it implements `register`, `get`, `remove` and
`names`, and gets `contains` and `in` from the base class.

Measured or published cards of record live outside this package, in a materials
database, and are converted to `MaterialCard` by the caller ([SCOPE](../../SCOPE.md)).

## Reading the figure

- **About the normal (left).** $C_{11}$, $C_{22}$ and $C_{66}$ swing with ply
  angle as $\bar Q$ does in example 02. $C_{44}$ and $C_{55}$, the transverse
  shear stiffnesses that FSDT and the shell elements use, trade places as well,
  but only between $G_{13}$ and $G_{23}$, which are close here.
- **In a turning wall (right).** In a flange the +45° ply's shear stiffness is
  in the x–y pair ($C_{66}$ = 12 GPa). As the wall turns into a web, the same
  stiffness hands over to the x–z pair ($C_{55}$), and $C_{11}$ along the beam
  does not change. A section model needs exactly this to place each wall's
  plies in the section's axes.

**Reference check.** The rotated 3D stiffness, condensed to plane stress, equals
$\bar Q$ from the 2D rotation at every angle. The general rotation with a flat wall
($d_2 = y$) equals the rotation about the normal. Both agree to round-off.

The rotations are derived in [R1](../../docs/r/R1_materials.md).
