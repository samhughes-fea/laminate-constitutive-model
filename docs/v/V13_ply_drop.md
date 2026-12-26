# V13 · Stresses at a square ply drop

## Scope

Checks the stresses on both sides of a square ply drop and the energy release rate of a delamination that has run
from it, as derived in [R17](../r/R17_ply_drop.md). The free edge and the delamination front it builds on are checked in
[V9](V9_free_edge.md) and [V10](V10_edge_delamination.md).

## Method

- **Section mesh.** A strip 80 mm wide and 4 mm thick, [45/−45/30/−60] in the carbon/epoxy of V9, whose top ply stops at
  mid-width, or whose third ply becomes resin there. An independent two-dimensional finite-element model of its
  cross-section, for loads that do not change along the strip, gives the stresses under a uniform axial strain,
  a curvature, a twist, and cooling by 100 K. Its results are in `tests/data/ply_drop_section_mesh.json`.
- **Cracked layer.** {cite:t}`hutchinson1992` give the energy release rate and the stress intensity factors of a long
  crack under a layer of the same isotropic material, under any force and moment. Four thickness ratios
  and three loads are compared.
- **Corner.** Next to a 270° corner of an isotropic body the stress is a sum of $r^{-0.4555}$ and $r^{-0.0915}$
  {cite:p}`williams1952`.

## Results

```{include} measured/V13.md
```

## Reading the results

- **Against the section mesh** the two methods share no code and no mesh. The largest differences are at 0.2 plies from the
  end of the dropped ply, where the mesh is still converging.
- **Cracked layer.** The total is exact. The published phase angle is itself a fit, $52.1° - 3°\,h/H$, and at equal
  thicknesses, where it is most accurate, the shear share agrees to 0.0002.

## Limits

The section mesh covers loads along the front and cooling. A force and a moment across the front rest on the cracked
layer and on equilibrium. No measured delamination load is compared.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
