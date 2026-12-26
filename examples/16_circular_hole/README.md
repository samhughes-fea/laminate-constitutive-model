# 16 · Delamination round a circular hole

A hole edge is a free edge whose direction against the plies, and whose strain, change from point
to point. This example finds the interlaminar stresses round a hole, compares them with published
three-dimensional finite elements, and finds where a quasi-isotropic laminate delaminates first.

![Interlaminar shear and peel round a hole in a cross-ply laminate, and the load at delamination onset round a hole in a quasi-isotropic one](figures/circular_hole.png)

## The model

| Item | Left | Right |
|---|---|---|
| Laminate | [0/90]s, 1 mm plies | [45/0/−45/90]s, 0.125 mm plies |
| Ply | carbon/epoxy of the report | T300/5208 |
| Hole radius | 20 plies, 5 laminate thicknesses | 10 mm, 10 laminate thicknesses |
| Load | tension along 0° | tension along 0° |
| Stress | 0.002 plies from the hole | averaged over one ply |

```bash
python examples/16_circular_hole/circular_hole.py
```

## Walkthrough

`CircularHole` takes the load far from the hole. At each angle it finds the strain along the hole
edge from the exact solution of a thin plate, and solves a straight free edge under it
([R16](../../docs/r/R16_hole.md)):

```python
hole = CircularHole(lam, radius=10e-3)
onset = hole.delamination([Nx, 0, 0], averaging_distance=h)
angle, interface = onset.critical
```

The averaging distance is a property of the material that has to be fitted to tests. One ply is
assumed here to show the pattern, so the loads on the right are not predictions.

## Reading the figure

- **Shear (left)** is largest at 75° from the load, not beside the hole at 90°, where symmetry makes it zero. The
  straight-edge approximation gives 1.81 times the applied stress there, and the three-dimensional
  solution 1.62.
- **Peel (left)** follows the three-dimensional solution up to 75°. At 90° it is 0.21 against 0.065: the
  approximation fails there, because the stress it finds is small and the curvature of the hole is not.
- **Onset (right).** Different interfaces are critical at different angles. The 0/−45 interface goes first, at 75° and
  65 kN/m. A plain straight edge of the same laminate lasts to 279 kN/m, more than four times as much.

**How large must the hole be?** At a radius of 5 thicknesses the largest shear is 12 % high, and small peel
stresses beside the hole are unreliable. The error goes with the thickness over the radius, so treat 5 thicknesses as
the least, and use solid finite elements below it. Many bolt holes in thick laminates are below it.
