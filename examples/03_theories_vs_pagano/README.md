# 03 · Plate theories against Pagano's exact solution

Through-thickness theories trade accuracy for cost. This example puts CLPT, FSDT,
refined zig-zag (RZT) and layerwise on the same thick cross-ply plate as Pagano's
exact 3D elasticity solution, so the difference you see is each theory's error
alone.

![Centre deflection against a/h, and σx and τxz through the thickness at a/h = 4](figures/theories_vs_pagano.png)

## The model

| Item | Value |
|---|---|
| Plate | Square, simply supported (diaphragms), $[0/90/90/0]$ with equal plies |
| Load | $q = q_0 \sin(\pi x/a)\sin(\pi y/a)$ on the top face |
| Material | $E_1/E_2 = 25$, $G_{12} = G_{13} = 0.5E_2$, $G_{23} = 0.2E_2$, $\nu = 0.25$ (Pagano's), with T300/5208 strengths for the delamination check |
| Theories | `create_section_model("clpt")`, `"fsdt"` ($k = 5/6$), `"rzt"`, `"layerwise"` with 4 layers per ply |
| Spans | $a/h$ from 4 to 100 |

```bash
python examples/03_theories_vs_pagano/theories_vs_pagano.py
```

## Walkthrough

`PaganoPlate` solves the plate in 3D elasticity, with no assumption through the
thickness. `NavierPlate` solves the same plate, with the same load, edges and
normalisation, under one theory:

```python
exact = PaganoPlate(laminate, a, a).nondimensional()          # w̄, σ̄x, τ̄xz, ...
fsdt = NavierPlate(create_section_model("fsdt"), laminate, a, a).nondimensional()
error = fsdt["w"] / exact["w"] - 1
```

For the stress profiles, `PaganoPlate.profile` samples the exact amplitudes through
the thickness. Each theory gives `in_plane_stress(z)` from its ply law and
`equilibrium_shear_stress(z)` by integrating 3D equilibrium up from the bottom face.
The equilibrium shear is far better than the ply-law shear of FSDT, which is
constant in each ply.

Finally, the script takes the exact transverse shear at the edge centre, $(0, b/2)$,
on each 0/90 interface and passes it to `DelaminationOnsetCriterion`. There
$\sigma_z$ and $\tau_{yz}$ vanish, so the index is $(\tau_{xz}/S_{13})^2$ and
`strength_ratio` gives the load amplitude at onset.

## Reading the figure

| a/h | Exact | CLPT | FSDT | RZT | Layerwise |
|---|---|---|---|---|---|
| 4 | 1.937 | 0.431 | 1.710 | 1.906 | 1.964 |
| 10 | 0.737 | 0.431 | 0.663 | 0.730 | 0.739 |
| 20 | 0.513 | 0.431 | 0.491 | 0.511 | 0.513 |
| 100 | 0.4346 | 0.4312 | 0.4337 | 0.4345 | 0.4346 |

- **CLPT has no shear deformation**, so its $\bar w$ is the same at every span: 78 %
  low at $a/h = 4$ and still 0.8 % low at $a/h = 100$.
- **FSDT recovers most of the shear deflection** but is 12 % low at $a/h = 4$. Its
  strain stays linear through the whole thickness, so $\sigma_x$ misses the
  steeper gradient in the outer 0° plies.
- **RZT and layerwise follow the exact zig-zag.** Both put the kink in $\sigma_x$
  at the interfaces and the bulge in $\tau_{xz}$ in the outer plies. RZT is within
  1.6 % and layerwise within 1.4 % at $a/h = 4$.
- **Delamination onset.** At $a/h = 4$ the 0/90 interfaces reach onset at
  $q_0 \approx 78$ MPa, the lower interface first. This checks the shear at the edge only;
  the full field needs $\sigma_z$ too, which the exact solution provides.

The exact $\bar w$ here (1.937 at $a/h = 4$) is below the 1.954 often tabulated for
this plate. [V6](../../docs/v/V6_pagano_recovery.md) shows that the code matches an
independent exact solution to five digits, and LM-001 in the bug log records why
the tabulated value is not used.

**Reference check.** The exact $\bar w$ at $a/h = 100$ is 0.4346, against the
published 0.4347 (Pagano and Hatfield 1972), within 0.1 %.

More theories and both stacks, with every error tabulated, are in
[V7](../../docs/v/V7_theories_vs_pagano.md). Plates solved by finite elements
are in the [shell-fem examples](https://github.com/samhughes-fea/shell-fem/tree/main/examples).
