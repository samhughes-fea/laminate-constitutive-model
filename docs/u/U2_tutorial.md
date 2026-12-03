# U2 · Tutorial: from a material card to ply failure

This tutorial takes a quasi-isotropic carbon/epoxy laminate under an in-plane load
of 200 kN/m and finds the stress in each ply and how close each ply is to failure.
It uses SI units throughout. The theory behind each step is cited by key.

## 1. Pick a material

```python
import numpy as np
from laminate_constitutive_model import (
    Laminate, create_default_library, integrate_abd, ply_exposures, ply_stress_strain,
)

card = create_default_library().get("T300/5208")
```

`create_default_library` returns five handbook materials (U4 lists them). A
`MaterialCard` holds the 3D elastic constants, the strengths and the thermal and
moisture expansion coefficients of one unidirectional ply [R1].

## 2. Build the laminate

```python
laminate = Laminate.from_angles(card, [0, 45, -45, 90, 90, -45, 45, 0], ply_thickness=0.25e-3)
```

Plies are listed from bottom to top, angles in degrees, thickness in metres, so this
is a symmetric, balanced 2 mm laminate. Each ply computes its rotated stiffness Q̄
[R2].

## 3. Laminate stiffness

```python
ABD = integrate_abd(laminate)
```

`ABD` is the 6 × 6 matrix relating the force and moment resultants [N; M] to the
mid-plane strain and curvature [ε⁰; κ] [R3]. Its A block, in MN/m, is

```text
[[152.7  45.2   0. ]
 [ 45.2 152.7   0. ]
 [  0.    0.   53.8]]
```

A11 = A22 and A16 = A26 = 0, as expected of a quasi-isotropic stack, and the B block
is zero to round-off because the stack is symmetric.

## 4. Strain under load

```python
N = np.array([200e3, 0.0, 0.0])        # Nx = 200 kN/m
eps0 = np.linalg.solve(ABD[:3, :3], N)  # no coupling, so no curvature
```

With B = 0 the membrane and bending problems separate, and the A block alone gives
the mid-plane strain. For an unsymmetric laminate, solve the full 6 × 6 system.

## 5. Ply stress and strain

```python
plies = ply_stress_strain(laminate, eps0, np.zeros(3), positions=("mid",))
plies.stress_material / 1e6   # MPa, [σ11, σ22, τ12] per ply
```

```text
[[259.7  -0.2   0. ]    0°
 [ 93.3   6.7 -13.3]    45°
 [ 93.3   6.7  13.3]   -45°
 [-73.1  13.6  -0. ]    90°
 ...                    mirror image
```

`ply_stress_strain` evaluates ε(z) = ε⁰ + zκ at the bottom, middle and/or top of
each ply and returns stress and strain in global and material axes [R8]. The 0°
plies carry the fibre load; the 90° plies see transverse tension.

## 6. Failure

```python
stress = np.zeros((len(plies.z), 6))       # 3D Voigt [11, 22, 33, 23, 13, 12]
stress[:, [0, 1, 5]] = plies.stress_material
out = ply_exposures(stress, card.strength)
out["exposure"]      # [0.17, 0.30, 0.30, 0.35, 0.35, 0.30, 0.30, 0.17]
out["hashin_mode"]   # ['FT', 'MT', 'MT', 'MT', 'MT', 'MT', 'MT', 'FT']
```

The exposure is the largest of four criteria (maximum stress, Tsai–Wu, Hashin and
Puck), defined so that it is linear in the load: 1 means failure [R9]. The 90° plies
are the most exposed, at 0.35 under matrix tension, so first-ply failure is at about
200 / 0.35 ≈ 575 kN/m. `out["margin"]` gives 1/exposure − 1 directly.

## Next

- [U3](U3_how_to.md) for temperature, moisture, the other theories and your own
  criteria.
- The [examples](../../examples)
  for failure envelopes and stiffness polars, with figures.
