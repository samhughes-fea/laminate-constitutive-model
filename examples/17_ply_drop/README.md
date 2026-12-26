# 17 · A square ply drop

Where a ply stops, its load passes to the plies next to it through the interface, by shear and
peel. This example shows how far that takes, and what it costs to stop several plies at one
station.

![Interlaminar shear and peel on both sides of a ply drop, and the load at which a delamination grows against the number of plies dropped together](figures/ply_drop.png)

## The model

| Item | Value |
|---|---|
| Laminate | E-glass/epoxy at 0°, 20 plies of 0.9 mm |
| Drop | 1 to 5 plies from each face, square ends, front across the fibres |
| Load | tension $N_x$, no strain along the front |
| Toughness | 300 J/m² in mode I, 1500 in shear, $\eta$ = 1.8 (illustrative) |

```bash
python examples/17_ply_drop/ply_drop.py
```

## Walkthrough

`PlyDrop` takes the thick laminate and the plies that stop. The front runs along y, at 90°:

```python
drop = PlyDrop(thick, [0, 19], front_angle=90.0)
field = drop.solve(strain)                       # strain of the thick laminate
field.thick.interface_stress(distance).traction  # [sigma_z, tau_nz, tau_tz] at every interface
field.long_delamination().energy_release_rate(closure_length=0.25 * PLY_T)
```

Each side of `field` is the same kind of object that `FreeEdge` gives, so its averages and its
onset check work the same way ([R17](../../docs/r/R17_ply_drop.md)).

## Reading the figure

- **Stresses (left).** On the thick side the shear that loads the ply is singular at its end, falls to 0.2 of
  the applied stress after one ply and is still 0.04 after six. The peel is tensile only over the first ply. On the thin side
  the interface one ply below sees less than 0.1 of either.
- **Blocks (right).** A delamination that has started from one dropped ply per face grows at 4.5 MN/m, and from
  five at 1.5 MN/m. The energy each crack releases is

  $$G = \frac{N_x^2}{4}\left(\frac{1}{A_\mathrm{thin}} - \frac{1}{A_\mathrm{thick}}\right),$$

  which grows a little faster than the number of plies dropped, because the plies that are left also have to carry
  more. The load therefore falls faster than $n^{-1/2}$.
- **Modes.** The shear share is 0.62 for every block here, so the toughness is the same for all.

The loads are illustrative: the toughness is not measured. The ends are square. Chamfered or
tapered ends start delaminations later, and need solid finite elements.
