# 13 · Damping of a laminate from its plies

A carbon/epoxy ply damps little along the fibres and several times more across them
and in shear, so the damping of a laminate depends on its layup. This example puts
loss factors on a material card, integrates the loss stiffness through the thickness,
and shows what a stack gains in damping for the stiffness it gives up.

![Flexural loss factor against ply angle, and against flexural modulus for seven stacks](figures/ply_damping.png)

## The model

| Item | Value |
|---|---|
| Laminates | T300/5208, 8 plies of 0.125 mm, symmetric |
| Loss factors | 0.15 % for $E_1$, 1.0 % for $E_2$, $E_3$ and $G_{23}$, 1.4 % for $G_{12}$ and $G_{13}$ (illustrative) |
| Load | bending moment $M_x$, harmonic; hysteretic damping, the same at every frequency |

```bash
python examples/13_ply_damping/ply_damping.py
```

## Walkthrough

The loss factors go on the card, one for each modulus:

```python
damping = DampingProperties.transversely_isotropic(eta_fibre=0.0015, eta_transverse=0.010, eta_shear=0.014)
card = dataclasses.replace(library.get("T300/5208"), damping=damping)
```

`loss_reduced_stiffness` gives the plane-stress loss stiffness $\mathbf{Q}''$ of the
ply. It turns with the ply angle as $\mathbf{Q}$ does, and
$\mathbf{D}'' = \sum_k \bar{\mathbf{Q}}''_k (z_k^3 - z_{k-1}^3)/3$ is the loss part of
the bending stiffness. For a curvature $\boldsymbol\kappa$ the loss factor of the
laminate is the energy lost per cycle over $2\pi$ times the energy stored:

$$\eta = \frac{\boldsymbol\kappa^\mathsf{T}\mathbf{D}''\boldsymbol\kappa}{\boldsymbol\kappa^\mathsf{T}\mathbf{D}\boldsymbol\kappa}.$$

The package gives $\mathbf{C}''$, $\mathbf{Q}''$ and $\mathbf{Q}_s''$ of the ply. The
sum over the plies is the caller's, in the example's `loss_bending_stiffness`.

## Reading the figure

- **Damping peaks off axis (left).** A single off-axis ply damps most at 35°
  (1.24 %), where in-plane shear stores much of the energy, and not at 90°.
- **An angle-ply holds the fibres in play for longer.** The $\pm\theta$ plies
  restrain each other's shear, so at 20° the laminate damps much less than the ply.
- **Order matters in bending (right).** $[45/{-45}/0/90]_s$ has the same plies as
  $[0/45/{-45}/90]_s$. With the 45° plies outside it damps 0.68 % against 0.24 %, and
  its flexural modulus falls from 117 to 43 GPa.

Using the elastic curvature in the energy ratio is correct to first order in the
loss factors. For the off-axis ply the script compares it with the exact ratio
$\operatorname{Im}E_x^*/\operatorname{Re}E_x^*$; they differ by less than $10^{-6}$.

**Reference check.** The loss part of the complex off-axis modulus, from the rotated
$\mathbf{Q}^*$, matches the off-axis formula written with complex moduli
$E(1 + i\eta)$, from 0° to 90°, to round-off.

The derivation is in [R1](../../docs/r/R1_materials.md), Section 3.10.
