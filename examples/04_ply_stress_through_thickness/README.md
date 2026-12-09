# 04 · Ply stress through the thickness

Strain in a laminate is continuous through the thickness, but stress is not. Each
ply has its own stiffness, so the stress jumps at every interface. This example
loads a quasi-isotropic laminate in tension and bending together, then recovers the
stress in every ply, in laminate axes and in the ply's own axes.

![εx, σx and the material-axis stresses through the thickness](figures/ply_stress_through_thickness.png)

## The model

| Item | Value |
|---|---|
| Laminate | T300/5208 $[0/45/{-45}/90]_s$, 8 plies of 0.125 mm |
| Load | $N_x = 100$ N/mm and $M_x = 10$ N·mm/mm together |
| Samples | Bottom and top of every ply |

```bash
python examples/04_ply_stress_through_thickness/ply_stress_through_thickness.py
```

## Walkthrough

`solve_strains` inverts the ABD matrix to turn the resultants into mid-plane
strain and curvature. `ply_stress_strain` then evaluates
$\varepsilon(z) = \varepsilon^0 + z\kappa$ at the requested points in each ply and
applies that ply's $\bar Q$:

```python
eps0, kappa = solve_strains(laminate, N, M)
rec = ply_stress_strain(laminate, eps0, kappa, positions=("bottom", "top"))
rec.stress_global      # [σx, σy, τxy] per sample, laminate axes
rec.stress_material    # [σ1, σ2, τ12] per sample, ply axes
```

The result is what every failure criterion in the package works on. The same call
takes a `HygrothermalState`, which subtracts the free thermal and moisture
expansion before applying $\bar Q$.

### Rotating stress and strain by hand

`stress_material` is the laminate-axis stress turned into ply axes. The rotation is
public, so you can apply it to stresses from elsewhere, such as a shell model's
output. `stress_transformation(θ)` gives $T$, with
$\{\sigma_1, \sigma_2, \tau_{12}\} = T\,\{\sigma_x, \sigma_y, \tau_{xy}\}$. Strain
uses the engineering shear $\gamma = 2\varepsilon$, so it turns with
$R\,T\,R^{-1}$, where `reuter_matrix()` gives $R = \mathrm{diag}(1, 1, 2)$;
`strain_transformation(θ)` is that product:

```python
T, R = stress_transformation(45.0), reuter_matrix()
T @ rec.stress_global[3]                               # equals rec.stress_material[3]
R @ T @ np.linalg.inv(R) @ rec.strain_global[3]        # equals rec.strain_material[3]
```

The script prints both for the top of the +45° ply and checks them against
`ply_stress_strain`. Using $T$ on the engineering strain, without $R$, gets
$\varepsilon_1$ and $\varepsilon_2$ wrong whenever $\gamma_{xy} \neq 0$.

## Reading the figure

| Ply | z at top [mm] | σx [MPa] | σ1 [MPa] | σ2 [MPa] | τ12 [MPa] |
|---|---|---|---|---|---|
| 0° (top) | 0.500 | 352.5 | 352.5 | −1.7 | −0.6 |
| +45° | 0.375 | 73.6 | 103.8 | 8.0 | −17.6 |
| 90° | 0.125 | 14.7 | −85.7 | 14.7 | 0.1 |
| 0° (bottom) | −0.375 | 190.1 | 190.1 | 0.9 | 0.4 |

- **Strain is one straight line**, from 920 µε at the bottom to 1950 µε at the
  top. The moment adds curvature to the uniform stretch.
- **The 0° plies carry most of the force.** Their $\sigma_x$ is about five times
  that of the ±45° plies at the same height, and more than 20 times that of the 90° plies.
- **The 90° plies are in fibre compression.** The laminate contracts sideways
  ($\varepsilon_y \approx -425$ µε), and in a 90° ply that direction is the fibre.
  The resulting $\sigma_1$ of about −80 MPa is invisible in laminate axes.
- **The ±45° plies carry the shear in ply axes.** $\tau_{12}$ reaches 18 MPa
  although the laminate has no applied shear.

**Reference check.** The recovered stresses, integrated exactly through the
thickness (they are linear in each ply), give back the applied $N_x$ and $M_x$ to
machine precision.

The theory is in [R8](../../docs/r/R8_ply_recovery.md); the first-ply failure load
of a laminate is example 06.
